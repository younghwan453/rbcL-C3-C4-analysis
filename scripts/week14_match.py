"""WCVP의 Poaceae 학명을 정리하고 검토된 광합성 근거를 우선순위에 따라 결합한다."""

import argparse
from collections import defaultdict
from contextlib import contextmanager
import csv
import io
from pathlib import Path
from zipfile import ZipFile

from week12_collect import ROOT, write_csv


WCVP_FIELDS = {"plant_name_id", "accepted_plant_name_id", "taxon_rank", "taxon_status",
               "family", "genus", "species", "genus_hybrid", "species_hybrid"}
TYPES = {"C3", "C4", "intermediate", "unknown", "variable"}
FIELDS = ("wcvp_id", "accepted_name", "photosynthesis_type", "evidence_level",
          "evidence_sources", "evidence_names", "other_genera", "reason")


def key(value):
    return " ".join(value.casefold().split())


@contextmanager
def names_file(path):
    if path.suffix.casefold() == ".zip":
        with ZipFile(path) as archive:
            members = [name for name in archive.namelist() if Path(name).name.casefold() == "wcvp_names.csv"]
            if len(members) != 1:
                raise ValueError("expected one wcvp_names.csv in archive")
            with archive.open(members[0]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig") as stream:
                yield stream
    else:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            yield stream


def read_rows(stream, fields, delimiters):
    header = stream.readline()
    delimiter = max(delimiters, key=lambda value: header.count(value))
    reader = csv.DictReader(stream, fieldnames=[key(name) for name in next(csv.reader([header], delimiter=delimiter))],
                            delimiter=delimiter)
    if missing := fields - set(reader.fieldnames):
        raise ValueError(f"missing columns: {', '.join(sorted(missing))}")
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"malformed table row {reader.line_num + 1}")
        yield {name: value.strip() for name, value in row.items()}


def wcvp_index(path):
    with names_file(path) as stream:
        rows = [row for row in read_rows(stream, WCVP_FIELDS, "|,\t")
                if key(row["family"]) == "poaceae" and key(row["taxon_rank"]) == "species"
                and not row["genus_hybrid"] and not row["species_hybrid"]
                and row["genus"] and row["species"]]
    if not rows:
        raise ValueError("no non-hybrid Poaceae species rows")
    def name(row):
        return row["genus"] + " " + row["species"]
    accepted = {row["plant_name_id"]: name(row) for row in rows
                if key(row["taxon_status"]) == "accepted" and row["plant_name_id"]}
    if not accepted:
        raise ValueError("no accepted Poaceae species")
    aliases = defaultdict(set)
    genera = defaultdict(set)
    for row in rows:
        status = key(row["taxon_status"])
        ident = row["plant_name_id"] if status == "accepted" else row["accepted_plant_name_id"]
        if status not in {"accepted", "synonym"} or ident not in accepted:
            continue
        aliases[key(name(row))].add(ident)
        genera[ident].add(key(row["genus"]))
    return accepted, aliases, genera


def evidence_index(paths, aliases):
    species, genus, unresolved = defaultdict(list), defaultdict(list), []
    for path in paths:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in read_rows(stream, {"name", "level", "type", "source"}, ",\t"):
                name = key(row["name"])
                level = row["level"]
                if not name or not row["source"] or row["type"] not in TYPES:
                    raise ValueError(f"invalid evidence row in {path.name}: {row}")
                if level == "genus" and len(name.split()) == 1:
                    genus[name].append(row)
                elif level == "species" and len(name.split()) == 2:
                    matches = aliases.get(name, set())
                    if len(matches) != 1:
                        unresolved.append({**row, "candidate_wcvp_ids": "|".join(sorted(matches))})
                    # 모호한 근거가 있는 후보는 속 추론으로 승격하지 않는다.
                    for ident in matches:
                        species[ident].append(row if len(matches) == 1 else {**row, "type": "unknown"})
                else:
                    raise ValueError(f"invalid evidence rank in {path.name}: {row}")
    return species, genus, unresolved


def resolve(accepted, genera, species, genus, allow_genus):
    for ident, name in sorted(accepted.items(), key=lambda item: (item[1], item[0])):
        current = key(name.split()[0])
        old = genera[ident] - {current}
        rows = species.get(ident, [])
        level = "species" if rows else ""
        reason = ""
        if not rows:
            if not allow_genus:
                reason = "pending exception and genus source review"
            elif old:
                reason = "cross-genus synonym requires review"
            else:
                rows = genus.get(current, [])
                level = "genus_inferred" if rows else ""
                reason = "" if rows else "no source evidence"
        types = {row["type"] for row in rows}
        if "variable" in types:
            trait = "variable"
        elif len(types) == 1:
            trait = next(iter(types))
        else:
            trait = "unknown"
            if types:
                reason = "conflicting evidence"
        yield {"wcvp_id": ident, "accepted_name": name, "photosynthesis_type": trait,
               "evidence_level": level, "evidence_sources": "|".join(sorted({row["source"] for row in rows})),
               "evidence_names": "|".join(sorted({row["name"] for row in rows})),
               "other_genera": "|".join(sorted(old)), "reason": reason}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("wcvp", type=Path)
    cli.add_argument("--evidence", nargs="*", type=Path, default=[])
    cli.add_argument("--reviewed-genus", action="store_true",
                     help="enable genus rules after checking available exceptions against their original sources")
    cli.add_argument("--output", type=Path, default=ROOT / "week14" / "cache" / "matches")
    args = cli.parse_args()
    accepted, aliases, genera = wcvp_index(args.wcvp)
    sources = ROOT / "week14"
    species, genus, unresolved = evidence_index([
        sources / "osborne_table1_evidence.csv", sources / "neurachne_review_evidence.csv", *args.evidence,
    ], aliases)
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "photosynthesis.csv", FIELDS,
              resolve(accepted, genera, species, genus, args.reviewed_genus))
    write_csv(args.output / "unresolved_evidence.csv",
              ("name", "level", "type", "source", "candidate_wcvp_ids"), unresolved)


if __name__ == "__main__":
    main()
