"""원본 GenBank 배치와 체크포인트를 검사하고 적격 서열을 추출한다."""

from collections import Counter
import gzip
from hashlib import sha256
import io
import json
import re
from pathlib import Path

from Bio import SeqIO

from week12_collect import validate_cds, write_csv
from week14_ncbi import FIELDS, audit, genbank_records, save_json
from week14_screen import rows, source_quality


def partial_fragment(record):
    for kind in ("CDS", "gene"):
        matching = [f for f in record.features if f.type == kind and f.location and
                    any(g.casefold() == "rbcl" for g in f.qualifiers.get("gene", ())) and
                    all(not part.ref and not part.ref_db for part in f.location.parts)]
        if len(matching) == 1:
            fragment = str(matching[0].extract(record.seq)).upper()
            if fragment and set(fragment) <= set("ACGTRYSWKMBDHVN"):
                return fragment, f"{kind}:{matching[0].location}"
    title = record.description.casefold()
    if len(record) <= 2500 and re.search(r"\brbcl\b", title) and "partial" in title:
        fragment = str(record.seq).upper()
        if fragment and set(fragment) <= set("ACGTRYSWKMBDHVN"):
            return fragment, "standalone record title; raw sequence may include flanks"
    return "", ""



def large_source_quality(accession, organelle):
    # 전체 plastome 완전성 표기가 없어도 색소체의 완전한 CDS는 CDS 순위에서 비교한다.
    if organelle in {"plastid:chloroplast", "chloroplast", "plastid", "plastid:chromoplast"}:
        return 2 if accession.startswith("NC_") else 3
    return 4


def review_large(root, output):
    selected = {r["nucleotide_accession"] for filename in ("cache_records.csv", "supplemental_cache_records.csv",
                "targeted_cache_records.csv") if (output / filename).exists()
                for r in rows(output / filename) if r["source_quality"] == "4"}
    audit = []
    for folder in (root, root.parent / "expanded_ncbi", root.parent / "expanded_targeted"):
        if not selected:
            break
        for path in sorted((folder / "genbank").glob("*.gb.gz")):
            raw = gzip.decompress(path.read_bytes())
            for entry in re.split(rb"^//\r?\n", raw, flags=re.M):
                version = re.search(rb"(?m)^VERSION +([^\s]+)", entry[:2000])
                if not version or version[1].decode() not in selected:
                    continue
                record = SeqIO.read(io.StringIO((entry + b"//\n").decode()), "genbank")
                source = next(f for f in record.features if f.type == "source")
                organelle = "|".join(source.qualifiers.get("organelle", ())).casefold()
                quality = large_source_quality(record.id, organelle)
                audit.append({"nucleotide_accession": record.id, "title": record.description,
                              "organelle": organelle, "topology": record.annotations.get("topology", ""),
                              "length": len(record), "previous_source_quality": 4, "new_source_quality": quality,
                              "reason": "plastid source and complete verified CDS" if quality < 4
                              else "no approved plastid source for large record"})
                selected.remove(record.id)
            if not selected:
                break
    if selected:
        raise ValueError(f"{len(selected)} large records were not found in the checked cache")
    write_csv(output / "large_record_source_review.csv",
              ("nucleotide_accession", "title", "organelle", "topology", "length",
               "previous_source_quality", "new_source_quality", "reason"), audit)


def scan(root, output, extra=None, label="supplemental", previous=None):
    snapshot = json.loads((root / "snapshot.json").read_bytes())
    ids = list(dict.fromkeys(acc for entry in snapshot["results"].values() for acc in entry["idlist"]))
    baseline = {row["nucleotide_accession"]: row for row in rows(root / "cds_audit.csv")}
    if set(baseline) != set(ids) or len(ids) != len(rows(root / "cds_audit.csv")):
        raise ValueError("CDS audit does not match accession snapshot")
    batches = [(root / "genbank" / f"{offset:07d}.gb.gz", ids[offset:offset + 50])
               for offset in range(0, len(ids), 50)]
    if set((root / "genbank").glob("*.gb.gz")) != {path for path, _ in batches}:
        raise ValueError("GenBank batch filenames differ from checkpoint")
    if extra:
        config = json.loads((extra / "snapshot.json").read_bytes())
        extra_ids = config["new_accessions"]
        if previous:
            ids += json.loads((previous / "snapshot.json").read_bytes())["new_accessions"]
        if set(extra_ids) & set(ids) or len(set(extra_ids)) != len(extra_ids):
            raise ValueError("Duplicate accession across snapshots")
        batches = [(path, extra_ids[offset:offset + 50])
                       for offset in range(0, len(extra_ids), 50)
                       if (path := extra / "genbank" / f"{offset:07d}.gb.gz").exists()]
    manifest, seen, result = [], set(), []
    for path, expected in batches:
        compressed = path.read_bytes()
        records = list(genbank_records(gzip.decompress(compressed)))
        if Counter(record.id for record, _ in records) != Counter(expected) or seen.intersection(expected):
            raise ValueError(f"Batch accessions differ from checkpoint: {path.name}")
        seen.update(expected)
        manifest.append({"batch": str(path.relative_to(root.parent)), "records": len(records),
                         "compressed_bytes": len(compressed), "sha256": sha256(compressed).hexdigest()})
        for record, size in records:
            checked, = audit([(record, size)])
            old = baseline.get(record.id)
            if old and any(str(checked.get(field, "")) != old[field] for field in FIELDS):
                raise ValueError(f"Revalidation differs from prior audit for {record.id}")
            checked["subfamily"] = next((part for part in record.annotations.get("taxonomy", [])
                                         if part.endswith("oideae")), "")
            feature_partial = any(
                any(g.casefold() == "rbcl" for g in f.qualifiers.get("gene", ()))
                for f in record.features if f.type in {"gene", "CDS"}
            )
            checked["partial_evidence"] = (checked.get("reason") == "CDS has a partial or invalid location"
                                           or (checked["status"] == "excluded" and "partial" in record.description.casefold()
                                               and ("rbcl" in record.description.casefold() or feature_partial)))
            if checked["partial_evidence"]:
                checked["partial_fragment"], checked["partial_basis"] = partial_fragment(record)
            if checked["status"] == "validated":
                cds, protein, _ = validate_cds(record, allow_standalone_annotation=len(record) < 50000)
                checked.update(cds=str(cds), protein=str(protein), source_quality=source_quality(record))
            result.append(checked)
        if len(manifest) % 50 == 0:
            print(f"Verified {len(manifest)} batches", flush=True)
    destination = output / (f"{label}_cache_records.csv" if extra else "cache_records.csv")
    if extra:
        result = [row for row in result if row["nucleotide_accession"] not in baseline]
    fields = (*FIELDS, "subfamily", "partial_evidence", "partial_fragment", "partial_basis", "cds", "protein", "source_quality")
    write_csv(destination, fields, result)
    write_csv(output / (f"{label}_batch_integrity.csv" if extra else "cache_batch_integrity.csv"),
              ("batch", "records", "compressed_bytes", "sha256"), manifest)
    save_json(output / (f"{label}_cache_summary.json" if extra else "cache_summary.json"),
              {"batches": len(manifest), "compressed_bytes": sum(x["compressed_bytes"] for x in manifest),
               "accessions": len(seen), "status": dict(Counter(row["status"] for row in result))})


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--extra", type=Path)
    parser.add_argument("--label", default="supplemental")
    parser.add_argument("--previous", type=Path)
    parser.add_argument("--review-large", action="store_true")
    args = parser.parse_args()
    if args.review_large:
        review_large(args.cache, args.output)
    else:
        scan(args.cache, args.output, args.extra, args.label, args.previous)

