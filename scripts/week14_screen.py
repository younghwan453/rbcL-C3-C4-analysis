"""검증된 벼과 rbcL CDS의 종별 대표 및 역사적 분류 교집합을 만든다."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from week12_collect import validate_cds, write_csv
from week14_match import key, wcvp_index
from week14_ncbi import audit, genbank_records, save_json
from week12_gc import nucleotide_metrics
from scripts.week13_composition import sequence_composition


PACMAD = {"Aristidoideae", "Arundinoideae", "Chloridoideae", "Danthonioideae",
          "Micrairoideae", "Panicoideae"}
METRICS = ("gc_pct", "gc1_pct", "gc2_pct", "gc3_pct", "molecular_weight_da", "isoelectric_point", "gravy")
METADATA = ("wcvp_id", "accepted_name", "photosynthesis_type", "evidence_level", "subfamily",
            "record_organism", "record_taxonomy_id", "nucleotide_accession", "protein_accession",
            "translation_table", "cds_length", "protein_length", "source_quality",
            "eligible_records", "distinct_cds")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def source_quality(record):
    """GenBank의 소기관과 완전성 표기를 확인하여 출처 우선순위를 지정한다."""
    source = next(feature for feature in record.features if feature.type == "source")
    organelle = {item.casefold() for item in source.qualifiers.get("organelle", ())}
    title = record.description.casefold()
    complete = "complete genome" in title or "complete sequence" in title
    plastome = bool(organelle & {"plastid:chloroplast", "chloroplast", "plastid"}) and complete
    refseq = record.id.startswith("NC_")
    if plastome:
        return 0 if refseq else 1
    if len(record) < 50000:
        return 2 if refseq else 3
    return 4


def source_identity(name, aliases):
    """NCBI source 이름을 온전한 이명법 문자열로 대조한다."""
    candidates = aliases.get(key(name), set())
    if not candidates:
        return "", "unmatched_source_name"
    if len(candidates) != 1:
        return "", "ambiguous_source_name"
    return next(iter(candidates)), "source_name_matched"


def collect_candidates(input_paths, aliases, archive, required_accessions):
    """GenBank 원본을 검증하고 분류·학명이 확인된 후보를 종별로 묶는다."""
    report = Counter()
    candidates = defaultdict(list)
    seen = set()
    for path in input_paths:
        raw = gzip.decompress(path.read_bytes())
        for record, size in genbank_records(raw):
            if record.id in seen:
                raise ValueError(f"Duplicate accession: {record.id}")
            seen.add(record.id)
            checked, = audit([(record, size)])
            report[checked["status"]] += 1
            if checked["status"] != "validated":
                continue
            identity, status = source_identity(checked["record_organism"], aliases)
            report[status] += 1
            if not identity:
                continue
            evidence = archive.get(identity)
            if evidence is None or evidence["status"] != "eligible_provisional":
                report["no_eligible_archive_classification"] += 1
                continue
            quality = source_quality(record)
            if quality == 4:
                report["unverified_large_record"] += 1
                continue
            subfamilies = {name for name in record.annotations["taxonomy"] if name.endswith("oideae")}
            if len(subfamilies) != 1:
                report["subfamily_not_resolved"] += 1
            subfamily = next(iter(subfamilies)) if len(subfamilies) == 1 else ""
            cds, protein, _ = validate_cds(record, allow_standalone_annotation=len(record) < 50000)
            metadata = {name: checked[name] for name in (
                "record_organism", "record_taxonomy_id", "nucleotide_accession", "protein_accession",
                "translation_table", "cds_length", "protein_length")}
            metadata.update({field: evidence[field] for field in (
                "wcvp_id", "accepted_name", "photosynthesis_type", "evidence_level")})
            metadata.update({"subfamily": subfamily, "source_quality": quality})
            candidates[identity].append((metadata, cds, protein))
            report["eligible_records"] += 1
    if required_accessions is not None and seen != required_accessions:
        raise ValueError(f"Incomplete archive: {len(required_accessions - seen)} missing, "
                         f"{len(seen - required_accessions)} unexpected")
    return candidates, report, seen


def summarize(records):
    """전체 벼과, PACMAD 및 Panicoideae에서 종별 값의 평균·차이를 계산한다."""
    for scope in ("Poaceae", "PACMAD", "Panicoideae"):
        for evidence in ("all_archived", "reviewed_species_evidence"):
            groups = {"C3": [], "C4": []}
            for row in records:
                if (scope == "PACMAD" and row["subfamily"] not in PACMAD
                        or scope == "Panicoideae" and row["subfamily"] != scope):
                    continue
                if evidence != "all_archived" and row["evidence_level"] != evidence:
                    continue
                groups[row["photosynthesis_type"]].append(row)
            c3, c4 = groups["C3"], groups["C4"]
            for field in METRICS:
                mean3 = sum(row[field] for row in c3) / len(c3) if c3 else None
                mean4 = sum(row[field] for row in c4) / len(c4) if c4 else None
                yield {"scope": scope, "evidence_filter": evidence, "metric": field,
                       "n_c3": len(c3), "n_c4": len(c4), "mean_c3": mean3, "mean_c4": mean4,
                       "difference_c4_minus_c3": mean4 - mean3 if c3 and c4 else None}


def write_results(output, candidates):
    """대표 CDS·단백질, 종별 조성 및 근거별 기술통계를 저장한다."""
    records, sequences, peptides, alternatives = [], [], [], []
    amino_acids, codons = [], []
    for ident, entries in sorted(candidates.items(), key=lambda item: item[1][0][0]["accepted_name"]):
        entries.sort(key=lambda pair: (pair[0]["source_quality"], pair[0]["nucleotide_accession"]))
        metadata, cds, protein = entries[0]
        for entry, dna, _ in entries:
            alternatives.append({**entry, "selected": entry is metadata,
                                 "cds_matches_selected": dna == cds})
        metadata = {**metadata, "eligible_records": len(entries),
                    "distinct_cds": len({dna for _, dna, _ in entries})}
        bases, protein_seq = Seq(cds), Seq(protein)
        aa_rows, props, codon_rows = sequence_composition(bases, protein, metadata["translation_table"])
        gc = nucleotide_metrics(bases, metadata["translation_table"])
        measures = {**gc, **props}
        records.append({**metadata, **{name: measures[name] for name in METRICS}})
        amino_acids.extend({"wcvp_id": ident, **row} for row in aa_rows)
        codons.extend({"wcvp_id": ident, **row} for row in codon_rows)
        sequences.append(SeqRecord(bases, id=ident, description=metadata["accepted_name"]))
        peptides.append(SeqRecord(protein_seq, id=ident, description=metadata["accepted_name"]))

    write_csv(output / "provisional_species_metrics.csv", (*METADATA, *METRICS), records)
    write_csv(output / "provisional_codon_composition.csv",
              ("wcvp_id", "codon", "amino_acid", "count", "frequency_pct", "synonymous_family_size",
               "synonymous_family_count", "rscu"), codons)
    write_csv(output / "provisional_amino_acid_composition.csv",
              ("wcvp_id", "amino_acid", "count", "percent"), amino_acids)
    write_csv(output / "provisional_candidate_accessions.csv",
              (*METADATA[:-2], "selected", "cds_matches_selected"), alternatives)
    write_csv(output / "provisional_group_metrics.csv",
              ("scope", "evidence_filter", "metric", "n_c3", "n_c4", "mean_c3", "mean_c4",
               "difference_c4_minus_c3"), summarize(records))
    SeqIO.write(sequences, output / "provisional_cds.fasta", "fasta")
    SeqIO.write(peptides, output / "provisional_proteins.fasta", "fasta")
    return records



def plot_gc_metrics(records, destination):
    """? ?? ??? ?? GC ??? ?? ?? ??? ???."""
    from week12_gc import COLORS, plt

    scopes = {"Poaceae": records,
              "PACMAD": [row for row in records if row["subfamily"] in PACMAD],
              "Panicoideae": [row for row in records if row["subfamily"] == "Panicoideae"]}
    figure, axes = plt.subplots(1, 3, figsize=(10, 4), sharey=True)
    for axis, (scope, selected) in zip(axes, scopes.items()):
        for position, label in enumerate(("C3", "C4"), 1):
            values = [row["gc_pct"] for row in selected if row["photosynthesis_type"] == label]
            if values:
                axis.boxplot([values], positions=[position], widths=0.46, patch_artist=True,
                             manage_ticks=False, boxprops={"facecolor": COLORS[label], "alpha": 0.55},
                             medianprops={"color": "#202020"},
                             flierprops={"markersize": 2, "alpha": 0.42})
            axis.text(position, 0.97, f"n={len(values)}", ha="center", va="top",
                      transform=axis.get_xaxis_transform())
        axis.set(xlim=(0.5, 2.5), xticks=[1, 2], xticklabels=["C3", "C4"], title=scope)
        axis.grid(axis="y", alpha=0.24)
    figure.suptitle("rbcL GC content in the provisional cohort")
    axes[0].set_ylabel("CDS GC content (%)")
    figure.tight_layout()
    figure.savefig(destination, dpi=300)
    plt.close(figure)

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--wcvp", type=Path, required=True)
    cli.add_argument("--archive-types", type=Path, required=True)
    cli.add_argument("--collection", type=Path, required=True)
    cli.add_argument("--crosscheck", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    _, aliases, _ = wcvp_index(args.wcvp)
    classification = {row["wcvp_id"]: row for row in rows(args.archive_types)}
    conflicting_ids = {row["wcvp_id"] for row in rows(args.crosscheck)
                       if row["comparison"] == "disagree"}
    for ident in conflicting_ids:
        classification[ident]["status"] = "conflicting_secondary_evidence"
    snapshot = json.loads((args.collection / "snapshot.json").read_text(encoding="utf-8"))
    accessions = {accession for result in snapshot["results"].values() for accession in result["idlist"]}
    if not accessions:
        raise ValueError("Snapshot has no requested accessions")
    paths = sorted((args.collection / "genbank").glob("*.gb.gz"))
    candidates, report, seen = collect_candidates(paths, aliases, classification, accessions)
    args.output.mkdir(parents=True, exist_ok=True)
    records = write_results(args.output, candidates)
    plot_gc_metrics(records, args.output / "provisional_gc.png")
    summary = {"collection_mode": snapshot["mode"], "snapshot_utc": snapshot["utc"],
               "processed_accessions": len(seen), "record_status": dict(report),
               "provisional_species": dict(Counter(row["photosynthesis_type"] for row in records)),
               "provisional_subfamilies": dict(Counter(row["subfamily"] for row in records))}
    save_json(args.output / "provisional_summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
