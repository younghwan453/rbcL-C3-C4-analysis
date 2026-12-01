"""GPWG III 핵 계통수에 연결되는 잠정 rbcL 표본을 확인한다."""

import argparse
from collections import Counter, defaultdict
import csv
from io import StringIO
import json
from pathlib import Path
from zipfile import ZipFile

from Bio import Phylo

from week12_collect import write_csv
from week14_match import key, wcvp_index
from week14_screen import rows, source_identity


FIELDS = ("wcvp_id", "accepted_name", "photosynthesis_type", "genbank_subfamily",
          "gpwg_subfamily", "gpwg_major_clade", "tree_tips", "selected_tree_tip", "status")


def load_tree(archive):
    suffix = "_dataset1_main_gtrcat.astralpro"
    with ZipFile(archive) as zipped:
        member, = [name for name in zipped.namelist() if name.endswith(suffix)]
        return Phylo.read(StringIO(zipped.read(member).decode("utf-8")), "newick")


def tips_by_wcvp(tip_names, path, aliases):
    by_id, seen = defaultdict(list), set()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tip = row["analysis_ID"]
            if tip not in tip_names:
                continue
            if tip in seen:
                raise ValueError(f"Duplicate GPWG nuclear tip in metadata: {tip}")
            seen.add(tip)
            name = row["acc_species"]
            ident, _ = source_identity(name, aliases)
            if ident:
                by_id[ident].append(row)
    if seen != tip_names:
        raise ValueError(f"Missing metadata for {len(tip_names - seen)} nuclear tree tips")
    return by_id


def choose_tip(candidates, species):
    if not candidates:
        return "", "no_matched_nuclear_tip"
    subfamilies = {key(row["subfamily"]) for row in candidates}
    clades = {key(row["major.clade"]) for row in candidates}
    if len(subfamilies) != 1 or len(clades) != 1:
        return "", "conflicting_nuclear_metadata"
    if species["subfamily"] and key(species["subfamily"]) not in subfamilies:
        return "", "subfamily_disagreement"
    if len(candidates) == 1:
        return candidates[0]["analysis_ID"], "matched_unique_tip"
    shared_accession = [row["analysis_ID"] for row in candidates
                        if row["plastome_accession"].split(".")[0] ==
                        species["nucleotide_accession"].split(".")[0]]
    if len(shared_accession) == 1:
        return shared_accession[0], "matched_plastome_accession"
    return "", "multiple_nuclear_tips"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--wcvp", type=Path, required=True)
    cli.add_argument("--tree-archive", type=Path, required=True)
    cli.add_argument("--tree-metadata", type=Path, required=True)
    cli.add_argument("--screen", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    _, aliases, _ = wcvp_index(args.wcvp)
    tree = load_tree(args.tree_archive)
    tips = tree.get_terminals()
    names = {tip.name for tip in tips}
    if len(names) != len(tips):
        raise ValueError("Duplicate nuclear tree tip names")
    by_id = tips_by_wcvp(names, args.tree_metadata, aliases)

    audit, chosen, counts = [], {}, Counter()
    for species in rows(args.screen / "provisional_species_metrics.csv"):
        ident = species["wcvp_id"]
        candidates = by_id.get(ident, [])
        tip, status = choose_tip(candidates, species)
        if tip:
            if tip in chosen:
                raise ValueError(f"One tree tip matched two WCVP IDs: {tip}")
            chosen[tip] = ident
            counts[species["photosynthesis_type"]] += 1
        audit.append({"wcvp_id": ident, "accepted_name": species["accepted_name"],
                      "photosynthesis_type": species["photosynthesis_type"],
                      "genbank_subfamily": species["subfamily"],
                      "gpwg_subfamily": "|".join(sorted({row["subfamily"] for row in candidates})),
                      "gpwg_major_clade": "|".join(sorted({row["major.clade"] for row in candidates})),
                      "tree_tips": "|".join(sorted(row["analysis_ID"] for row in candidates)),
                      "selected_tree_tip": tip, "status": status})
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "provisional_nuclear_tree_coverage.csv", FIELDS, audit)
    if len(chosen) >= 2:
        for tip in tips:
            if tip.name not in chosen:
                tree.prune(tip)
        for tip in tree.get_terminals():
            tip.name = chosen[tip.name]
        if {tip.name for tip in tree.get_terminals()} != set(chosen.values()):
            raise ValueError("Pruned tree did not retain the selected WCVP IDs")
        Phylo.write(tree, args.output / "provisional_nuclear_species_tree.nwk", "newick")
    summary = {"published_tree_tips": len(tips), "provisional_species": len(audit),
               "tree_match_status": dict(Counter(row["status"] for row in audit)),
               "selected_group_counts": dict(counts)}
    text = json.dumps(summary, indent=2) + "\n"
    (args.output / "provisional_nuclear_summary.json").write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
