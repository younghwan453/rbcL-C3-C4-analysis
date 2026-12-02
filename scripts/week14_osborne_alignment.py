"""MUSCLE 단백질 정렬, CDS 역매핑, 좌표 대응 및 핵 계통수 민감도 분석."""

import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import mean
import subprocess

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from week14_align import project_codons, residue_profile
from week14_match import wcvp_index
from week14_ncbi import save_json
from week14_osborne_sources import emit
from week14_reference_sites import alignment_positions, structure_residues
from week14_screen import PACMAD, rows
from week14_tree_coverage import choose_tip, load_tree, tips_by_wcvp


def alignment(output, source, provisional, muscle, threads):
    metadata = {r["wcvp_id"]: r for r in rows(output / "species_metrics.csv")}
    dna = SeqIO.to_dict(SeqIO.parse(output / "rbcL_nucleotide.fasta", "fasta"))
    proteins = SeqIO.to_dict(SeqIO.parse(output / "rbcL_protein.fasta", "fasta"))
    if set(metadata) != set(dna) or set(metadata) != set(proteins):
        raise ValueError("Mismatch between CDS, protein and metadata IDs")
    anchor_row, = [r for r in rows(provisional / "provisional_species_metrics.csv")
                   if r["protein_accession"] == "NP_043033.1"]
    anchor = SeqIO.to_dict(SeqIO.parse(provisional / "provisional_proteins.fasta", "fasta"))[
        anchor_row["wcvp_id"]]
    spinach = SeqIO.read(source / "NP_054944.1.fasta", "fasta")
    if spinach.id != "NP_054944.1":
        raise ValueError("Unexpected spinach reference")
    comparison = {i: str(p.seq) for i, p in proteins.items()}
    comparison["NP_043033.1"] = str(anchor.seq)
    unique = {seq: f"u{index:05d}" for index, seq in enumerate(dict.fromkeys(comparison.values()), 1)}
    cache = source.parent / "expanded_alignment"
    cache.mkdir(parents=True, exist_ok=True)
    inp, out = cache / "unique_proteins.fasta", cache / "unique_aligned.fasta"
    SeqIO.write([SeqRecord(Seq(seq), id=ident, description="") for seq, ident in unique.items()], inp, "fasta")
    cmd = [str(muscle.resolve()), "-super5", str(inp), "-output", str(out), "-threads", str(threads)]
    version = subprocess.check_output([str(muscle.resolve()), "-version"], text=True, stderr=subprocess.STDOUT)
    with (output / "execution_log.txt").open("w", encoding="utf-8") as log:
        log.write(version + "\n" + subprocess.list2cmdline(cmd) + "\n")
        log.flush()
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    aligned_unique = {p.id: str(p.seq).upper() for p in SeqIO.parse(out, "fasta")}
    if set(aligned_unique) != set(unique.values()) or len({len(p) for p in aligned_unique.values()}) != 1:
        raise ValueError("Incomplete or inconsistent protein alignment")
    if any(aligned_unique[i].replace("-", "") != seq for seq, i in unique.items()):
        raise ValueError("Alignment changed inputs")
    aligned = {i: aligned_unique[unique[seq]] for i, seq in comparison.items()}
    aligned_maize = aligned.pop("NP_043033.1")
    protein_msa, cds_msa = [], []
    for ident, seq in aligned.items():
        name = metadata[ident]["accepted_name"]
        projected = project_codons(seq, str(dna[ident].seq), int(metadata[ident]["translation_table"]))
        if len(projected) != 3 * len(seq) or projected.replace("-", "") != str(dna[ident].seq)[:-3]:
            raise ValueError(f"CDS projection changed {ident}")
        protein_msa.append(SeqRecord(Seq(seq), id=ident, description=name))
        cds_msa.append(SeqRecord(Seq(projected), id=ident, description=name))
    SeqIO.write(protein_msa, output / "aligned_protein.fasta", "fasta")
    SeqIO.write(cds_msa, output / "aligned_cds.fasta", "fasta")
    positions = alignment_positions(str(spinach.seq), aligned_maize)
    spin_ref = structure_residues(source / "1RCX.cif", str(spinach.seq))
    mapping = [{"spinach_accession": spinach.id, "spinach_position": p, "spinach_residue": spin_ref[p],
                "maize_accession": "NP_043033.1", "maize_position": maize,
                "maize_residue": aligned_maize[col - 1], "alignment_column": col}
               for p, (maize, col) in positions.items()]
    emit(output, "reference_position_map", mapping)
    target_columns = {m["alignment_column"]: m["spinach_position"] for m in mapping}
    grouped = Counter((r["photosynthesis_type"] for r in metadata.values()))
    profile, frequency, selected = [], [], []
    for record in residue_profile(aligned, metadata, aligned_maize):
        col = record["alignment_column"]
        record.update(gap_frequency=1 - record["coverage"] / len(aligned),
                      alignment_coverage=record["coverage"] / len(aligned),
                      conserved=record["observed_residues"] == 1 and record["coverage"] == len(aligned))
        profile.append(record)
        by_group = {}
        for trait in ("C3", "C4"):
            label = trait.lower()
            by_group[trait] = {a: int(c) for cell in record[label + "_residue_counts"].split("|") if cell
                               for a, c in [cell.split(":")]}
            by_group[trait]["-"] = record[label + "_gaps"]
        requested = {149: {"A", "D"}, 309: {"I", "M"}}.get(target_columns.get(col), set())
        for amino in sorted(set(by_group["C3"]) | set(by_group["C4"]) | requested):
            c3, c4 = (by_group[t].get(amino, 0) for t in ("C3", "C4"))
            effect = c4 / grouped["C4"] - c3 / grouped["C3"]
            row = {"alignment_column": col, "maize_position": record["reference_position"],
                   "spinach_position": target_columns.get(col, ""), "residue": amino,
                   "c3_count": c3, "c3_n": grouped["C3"], "c3_fraction": c3 / grouped["C3"],
                   "c4_count": c4, "c4_n": grouped["C4"], "c4_fraction": c4 / grouped["C4"],
                   "delta_c4_minus_c3": effect, "alignment_coverage": record["alignment_coverage"]}
            frequency.append(row)
            if col in target_columns or (amino != "-" and abs(effect) >= 0.10 and row["alignment_coverage"] >= 0.95):
                selected.append(row)
    emit(output, "residue_profile", profile)
    emit(output, "residue_frequencies", frequency)
    emit(output, "candidate_residues", selected)
    baseline_sites = rows(provisional / "provisional_species_candidate_residues.csv")
    sites = {"baseline": {f"{p}_{t}_{aa}": sum(r["spinach_position"] == str(p)
             and r["photosynthesis_type"] == t and r["residue"] == aa for r in baseline_sites)
             for p, aa in ((149, "A"), (309, "I")) for t in ("C3", "C4")},
             "expanded": [r for r in selected if (r["spinach_position"], r["residue"]) in {(149, "A"), (309, "I")}]}
    return {"species": len(aligned), "unique_proteins_with_maize_reference": len(unique),
            "protein_columns": len(profile), "cds_columns": len(profile) * 3,
            "conserved_full_coverage_columns": sum(r["conserved"] for r in profile),
            "variable_columns": sum(r["observed_residues"] > 1 for r in profile),
            "reference_sites": sites}


def nuclear_tree(metadata, source, output):
    _, aliases, _ = wcvp_index(source / "wcvp_v16.zip")
    tree = load_tree(source / "astralpro_trees.zip")
    tips = tree.get_terminals()
    by_id = tips_by_wcvp({t.name for t in tips}, source / "gpwgIII_samples_metadata_taxonomy.tsv", aliases)
    audit, selected = [], {}
    for row in metadata:
        options = by_id.get(row["wcvp_id"], [])
        tip, status = choose_tip(options, row)
        if tip:
            if tip in selected:
                raise ValueError("GPWG III tip shared by multiple species")
            selected[tip] = row
        audit.append({k: row[k] for k in ("wcvp_id", "accepted_name", "photosynthesis_type", "subfamily")} |
                     {"selected_tree_tip": tip, "tree_tips": "|".join(sorted(r["analysis_ID"] for r in options)),
                      "status": status})
    emit(output, "nuclear_tree_coverage", audit)
    pairs = []
    # 연결된 표본만 유지한 핵 계통수에서 서로 겹치지 않는 자매 말단 쌍을 비교한다.
    for tip in tips:
        if tip.name not in selected:
            tree.prune(tip)
    for node in tree.get_nonterminals():
        if len(node.clades) != 2 or any(not tip.is_terminal() or tip.name not in selected for tip in node.clades):
            continue
        a, b = (selected[t.name] for t in node.clades)
        if a["photosynthesis_type"] == b["photosynthesis_type"]:
            continue
        c3, c4 = (a, b) if a["photosynthesis_type"] == "C3" else (b, a)
        pairs.append({"c3_wcvp_id": c3["wcvp_id"], "c4_wcvp_id": c4["wcvp_id"],
                      "c3_subfamily": c3["subfamily"], "c4_subfamily": c4["subfamily"],
                      "gc_c4_minus_c3": float(c4["gc_pct"]) - float(c3["gc_pct"])})
    emit(output, "nuclear_sister_pairs", pairs, ("c3_wcvp_id", "c4_wcvp_id"))
    contrast = []
    for label, group in (("Poaceae", pairs),
                         ("PACMAD", [r for r in pairs if {r["c3_subfamily"], r["c4_subfamily"]} <= PACMAD]),
                         ("Panicoideae", [r for r in pairs if r["c3_subfamily"] == r["c4_subfamily"] == "Panicoideae"])):
        contrast.append({"scope": label, "n_independent_tip_pairs": len(group),
                         "mean_paired_c4_minus_c3_gc_pp": mean(r["gc_c4_minus_c3"] for r in group) if group else None})
    emit(output, "nuclear_sister_pair_summary", contrast)
    return {"published_tree_tips": len(tips), "matched_species": len(selected),
            "matched_counts": dict(Counter(r["photosynthesis_type"] for r in selected.values())),
            "pair_summary": contrast}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for label in ("output", "source", "provisional", "muscle"):
        parser.add_argument(label, type=Path)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    aligned = alignment(args.output, args.source, args.provisional, args.muscle, args.threads)
    tree = nuclear_tree(rows(args.output / "species_metrics.csv"), args.source, args.output)
    summary = {"alignment": aligned, "nuclear_tree": tree}
    save_json(args.output / "alignment_summary.json", summary)
    print(json.dumps(summary, indent=2))

