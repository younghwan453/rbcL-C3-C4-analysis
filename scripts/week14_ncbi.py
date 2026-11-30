"""벼과 Entrez 검색 건수 확인, 배치 수집 및 rbcL CDS 검증."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import io
import json
import os
from pathlib import Path
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import zlib

from Bio import SeqIO

from week12_collect import ROOT, ACCESSION, RecordExcluded, validate_cds, write_csv


BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
FAMILY = "txid4479[Organism:exp]"
TITLE = '(rbcL[Title] OR (ribulose[Title] AND carboxylase[Title] AND "large subunit"[Title]))'
GENE = f"(rbcL[Gene] OR {TITLE})"
PLASTOME = ('(chloroplast[Filter] OR chloroplast[Title] OR plastid[Title] OR plastome[Title]) '
            'AND ("complete genome"[Title] OR "complete sequence"[Title]) '
            'AND 50000:2147483647[SLEN]')
QUERIES = {
    "rbcl_gene": f"{FAMILY} AND rbcL[Gene]",
    "rbcl_title": f"{FAMILY} AND {TITLE}",
    "rbcl_other": f"{FAMILY} AND {GENE} NOT ({PLASTOME})",
    "plastome": f"{FAMILY} AND ({PLASTOME})",
    "union": f"{FAMILY} AND ({GENE} OR ({PLASTOME}))",
}
COMPLETE_CDS_SAMPLE = (f'{QUERIES["rbcl_other"]} AND "complete cds"[Title] '
                       'AND 1400:2500[SLEN]')
FIELDS = ("nucleotide_accession", "record_organism", "record_taxonomy_id", "record_length",
          "record_bytes", "record_kind", "status", "reason", "protein_accession",
          "cds_identity_evidence", "cds_location", "strand", "translation_table",
          "translation_table_source", "cds_length", "protein_length", "stop_codon",
          "annotation_translation_match")


def atomic_write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def save_json(path, value):
    atomic_write(path, (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode())


class EntrezClient:
    def __init__(self):
        email = os.environ.get("NCBI_EMAIL")
        if not email:
            raise RuntimeError("NCBI_EMAIL is required")
        self.identity = {"email": email, "tool": "rbcl_poaceae_week14"}
        if key := os.environ.get("NCBI_API_KEY"):
            self.identity["api_key"] = key
        self.last_start = 0.0

    def request(self, operation, parser, **parameters):
        payload = urlencode({"db": "nuccore", **parameters, **self.identity}).encode()
        req = Request(f"{BASE}/{operation}.fcgi", data=payload)
        for attempt in range(4):
            time.sleep(max(0, 0.37 - (time.monotonic() - self.last_start)))
            self.last_start = time.monotonic()
            retry_after = 0
            try:
                with urlopen(req, timeout=30) as response:
                    return parser(response.read())
            except HTTPError as error:
                failure = f"HTTP {error.code}"
                if error.code != 429 and error.code < 500:
                    break
                header = error.headers.get("Retry-After", "")
                retry_after = int(header) if header.isdecimal() else 0
            except (OSError, ValueError, KeyError) as error:
                failure = type(error).__name__
                if getattr(getattr(error, "reason", None), "winerror", None) == 10013:
                    failure = "URLError (WinError 10013)"
                    break
            if attempt < 3:
                time.sleep(max(retry_after, 2 ** attempt))
        raise RuntimeError(f"NCBI {operation} failed ({failure})")

    def search(self, query, limit=0, history=False):
        def parse(raw):
            result = json.loads(raw)["esearchresult"]
            if result.get("errorlist") or "count" not in result:
                raise ValueError("ESearch query error")
            return result
        return self.request("esearch", parse, term=query, retmode="json", idtype="acc",
                            retmax=limit, usehistory="y" if history else "n")

    def accessions(self, history, first, size):
        def parse(raw):
            ids = raw.decode().split()
            if len(ids) != size or len(set(ids)) != size or not all(map(ACCESSION.fullmatch, ids)):
                raise ValueError("incomplete accession page")
            return ids
        return self.request("efetch", parse, rettype="acc", retmode="text", retstart=first,
                            retmax=size, query_key=history["querykey"], WebEnv=history["webenv"])

    def genbank(self, ids):
        def parse(raw):
            entries = genbank_records(raw)
            if Counter(record.id for record, _ in entries) != Counter(ids):
                raise ValueError("incomplete GenBank batch")
            return raw
        return self.request("efetch", parse, id=",".join(ids), rettype="gbwithparts", retmode="text")


def genbank_records(raw):
    pending = []
    for line in raw.splitlines(keepends=True):
        if not pending and not line.strip():
            continue
        pending.append(line)
        if line.strip() == b"//":
            entry = b"".join(pending)
            record = SeqIO.read(io.StringIO(entry.decode("utf-8")), "genbank")
            yield record, len(entry)
            pending.clear()
    if pending:
        raise ValueError("truncated or invalid GenBank response")


def audit(records):
    for record, size in records:
        source = [feature.qualifiers for feature in record.features if feature.type == "source"]
        tax_ids = [x[6:] for x in source[0].get("db_xref", []) if x.startswith("taxon:")] if len(source) == 1 else []
        organism = record.annotations.get("organism", "")
        row = {"nucleotide_accession": record.id, "record_organism": organism,
               "record_taxonomy_id": tax_ids[0] if len(tax_ids) == 1 else "",
               "record_length": len(record), "record_bytes": size,
               "record_kind": "plastome" if len(record) >= 50000 else "other"}
        try:
            if "Poaceae" not in record.annotations.get("taxonomy", ()):
                raise RecordExcluded("source lineage lacks Poaceae")
            if (not ACCESSION.fullmatch(record.id) or len(tax_ids) != 1 or not organism
                    or source[0].get("organism") != [organism]):
                raise RecordExcluded("missing or inconsistent source identity")
            _, _, details = validate_cds(record, allow_standalone_annotation=len(record) < 50000)
            row.update(details, status="validated")
        except RecordExcluded as error:
            row.update(status="excluded", reason=str(error))
        yield row


def run_collection(mode, output, limit, sample_complete_cds=False):
    client = EntrezClient()
    queries = QUERIES
    fetch_labels = {"rbcl_other", "plastome"}
    if sample_complete_cds:
        queries = {**queries, "rbcl_complete_cds_sample": COMPLETE_CDS_SAMPLE}
        fetch_labels.add("rbcl_complete_cds_sample")
    manifest = output / "snapshot.json"
    if manifest.exists():
        snapshot = json.loads(manifest.read_bytes())
        if (snapshot["mode"], snapshot["limit"], snapshot["queries"]) != (mode, limit, queries):
            raise RuntimeError("use a new output directory for a different search configuration")
    else:
        snapshot = {"utc": datetime.now(timezone.utc).isoformat(), "mode": mode,
                    "limit": limit, "queries": queries, "results": {}}
    for label, query in queries.items():
        if label in snapshot["results"]:
            continue
        fetch = label in fetch_labels
        result = client.search(query, limit if mode == "pilot" and fetch else 0,
                               history=mode == "bulk" and fetch)
        entry = {key: result[key] for key in ("count", "querytranslation", "idlist")}
        entry["warninglist"] = result.get("warninglist", {})
        if mode == "bulk" and fetch:
            total = int(entry["count"])
            # 현재 History에서 accession.version 목록을 고정해야 재시작 시 페이지가 이동하지 않는다.
            entry["idlist"] = [acc for first in range(0, total, 5000)
                               for acc in client.accessions(result, first, min(5000, total - first))]
            if len(set(entry["idlist"])) != total:
                raise RuntimeError("accession snapshot contains duplicates")
        snapshot["results"][label] = entry
        print(f'{label}: {entry["count"]}', flush=True)
        save_json(manifest, snapshot)
    ids = list(dict.fromkeys(acc for entry in snapshot["results"].values() for acc in entry["idlist"]))
    if mode in {"pilot", "bulk"} and not ids:
        raise RuntimeError("no fetchable accessions returned")
    if ids:
        def records():
            for offset in range(0, len(ids), 50):
                batch = ids[offset:offset + 50]
                path = output / "genbank" / f"{offset:07d}.gb.gz"
                # 검증이 끝난 배치만 원자적으로 저장한다.
                try:
                    cached = path.exists()
                    raw = gzip.decompress(path.read_bytes()) if cached else client.genbank(batch)
                    parsed = list(genbank_records(raw))
                    if Counter(record.id for record, _ in parsed) != Counter(batch):
                        raise ValueError("cached accessions differ from snapshot")
                except (OSError, EOFError, ValueError, zlib.error):
                    raw = client.genbank(batch)
                    parsed = list(genbank_records(raw))
                    cached = False
                if not cached:
                    atomic_write(path, gzip.compress(raw))
                yield from parsed
        path = output / "cds_audit.csv"
        tmp = path.with_suffix(".tmp")
        write_csv(tmp, FIELDS, audit(records()))
        tmp.replace(path)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("counts", "pilot", "offline", "bulk"))
    cli.add_argument("--output", type=Path)
    cli.add_argument("--limit", type=int, default=12, help="pilot records per disjoint search")
    cli.add_argument("--sample-complete-cds", action="store_true",
                     help="also test short records with complete CDS in the title during the pilot")
    cli.add_argument("--genbank", type=Path, nargs="+")
    args = cli.parse_args()
    if args.sample_complete_cds and args.mode != "pilot":
        cli.error("--sample-complete-cds requires pilot mode")
    try:
        if args.mode == "offline":
            if not args.genbank or not args.output:
                cli.error("offline requires --genbank and --output")
            rows = list(audit(entry for path in args.genbank for entry in genbank_records(path.read_bytes())))
            args.output.parent.mkdir(parents=True, exist_ok=True)
            write_csv(args.output, FIELDS, rows)
            print(dict(Counter(row["status"] for row in rows)))
        else:
            if not 1 <= args.limit <= 100:
                cli.error("--limit must be between 1 and 100 for pilot sampling")
            output = args.output or ROOT / "week14" / "cache" / args.mode
            run_collection(args.mode, output, args.limit if args.mode == "pilot" else 0,
                           args.sample_complete_cds)
    except RuntimeError as error:
        cli.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
