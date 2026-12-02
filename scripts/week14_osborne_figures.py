"""확장 분석 CSV에서 300 dpi 그림과 산출물 검증 기록을 만든다."""

import argparse
from collections import Counter
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import pandas as pd
from PIL import Image
import seaborn as sns

from week14_ncbi import save_json
from week14_screen import rows


COLORS = {"C3": "#287c91", "C4": "#bd6500"}


def figures(root):
    folder = root / "figures"
    folder.mkdir(exist_ok=True)
    sns.set_theme(style="whitegrid")
    data = pd.read_csv(root / "species_metrics.csv")
    sizes = data["photosynthesis_type"].value_counts()
    n = f"C3 n={sizes['C3']:,}, C4 n={sizes['C4']:,}"
    baseline = pd.read_csv(root / "baseline_vs_expanded.csv")
    coverage = pd.read_csv(root / "species_coverage.csv")
    group = pd.read_csv(root / "group_metrics.csv")
    aligned = pd.read_csv(root / "candidate_residues.csv")
    images = []

    def start(width=8, height=5):
        return plt.subplots(figsize=(width, height), layout="constrained")

    def save(fig, name):
        path = folder / (name + ".png")
        fig.savefig(path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        with Image.open(path) as img:
            if any(abs(dpi - 300) > 0.1 for dpi in img.info["dpi"]):
                raise ValueError(f"Incorrect PNG resolution: {path.name}")
        images.append(name + ".png")

    def number_bars(fig, ax, series, title, xlabel, name, horizontal=False):
        bars = (ax.barh(series.index, series.values, color="#287c91") if horizontal else
                ax.bar(series.index, series.values, color=[COLORS.get(s, "#287c91") for s in series.index]))
        ax.bar_label(bars, labels=[f"{v:,}" for v in series.values], padding=3)
        ax.margins(x=0.16, y=0.14)
        ax.set(title=title, xlabel=xlabel if horizontal else "", ylabel="" if horizontal else xlabel)
        save(fig, name)

    fig, ax = start()
    ax.axis("off")
    linked = coverage["wcvp_id"].nunique(dropna=True)
    gathered = coverage.loc[coverage["sequence_status"].eq("complete_cds_available"), "wcvp_id"].nunique()
    flow = [f"Published population  ·  11,087 species", f"Recovered archive  ·  {len(coverage):,} historical names",
            f"WCVP linkage  ·  {linked:,} distinct current species", f"Verified complete CDS  ·  {gathered:,} linked species",
            f"Dataset B  ·  {len(data):,} classified species ({n})"]
    for i, label in enumerate(flow):
        ax.text(.5, .92 - i * .20, label, ha="center", va="center", transform=ax.transAxes,
                bbox={"boxstyle": "round,pad=0.5", "facecolor": "#e2f1f5", "edgecolor": "#287c91"})
        if i < len(flow) - 1:
            ax.annotate("", xy=(.5, .77 - i * .20), xytext=(.5, .86 - i * .20),
                        xycoords="axes fraction", arrowprops={"arrowstyle": "->"})
    save(fig, "01_selection_flow")

    fig, ax = start()
    number_bars(fig, ax, sizes.reindex(["C3", "C4"]), "Dataset B species counts", "Species", "02_type_counts")
    fig, ax = start(9, 6)
    sub = data.fillna({"subfamily": "Unresolved"}).groupby(["subfamily", "photosynthesis_type"]).size().unstack(fill_value=0)
    sub.reindex(columns=["C3", "C4"]).plot.barh(stacked=True, ax=ax, color=list(COLORS.values()))
    ax.set(title=f"Subfamily composition ({n})", xlabel="Species", ylabel="Subfamily")
    save(fig, "03_subfamily_distribution")

    fig, ax = start()
    compare = pd.DataFrame({"C3": [606, sizes["C3"]], "C4": [397, sizes["C4"]]},
                           index=["Baseline (n=1,003)", f"Expanded (n={len(data):,})"])
    compare.plot.bar(ax=ax, rot=0, color=list(COLORS.values()))
    for container in ax.containers:
        ax.bar_label(container, padding=2)
    ax.set(title="Baseline and expanded study size", ylabel="Species")
    save(fig, "04_baseline_sample_sizes")

    fig, ax = start()
    sns.histplot(data=data, hue="photosynthesis_type", x="gc_pct", ax=ax, common_norm=False,
                 bins=28, element="step", stat="percent", palette=COLORS)
    ax.set(title=f"rbcL GC distribution ({n})", xlabel="GC (%)", ylabel="Species within pathway (%)")
    save(fig, "05_gc_distribution")

    fig, ax = start()
    gc = data.melt(id_vars="photosynthesis_type", value_vars=["gc1_pct", "gc2_pct", "gc3_pct"],
                   var_name="Position", value_name="GC (%)")
    gc["Position"] = gc["Position"].map({"gc1_pct": "GC1", "gc2_pct": "GC2", "gc3_pct": "GC3"})
    sns.boxplot(data=gc, x="Position", y="GC (%)", hue="photosynthesis_type", ax=ax, palette=COLORS)
    ax.set(title=f"GC by codon position ({n})")
    save(fig, "06_gc_by_codon_position")

    fig, ax = start()
    sns.violinplot(data=data, x="photosynthesis_type", y="gc_pct", hue="photosynthesis_type",
                   ax=ax, palette=COLORS, cut=0, legend=False)
    ax.set(title=f"rbcL GC among species ({n})", xlabel="Pathway", ylabel="GC (%)")
    save(fig, "07_gc_violin")

    for name, filename, feature, value, label, size in (
            ("08_amino_acid_heatmap", "amino_acid_composition.csv", "amino_acid", "percent", "Amino acids (%)", (10, 3)),
            ("09_rscu_heatmap", "codon_composition.csv", "codon", "rscu", "Mean species RSCU (unitless)", (17, 3))):
        fig, ax = start(*size)
        frame = pd.read_csv(root / filename)
        order = frame.sort_values(["amino_acid", "codon"])[feature].unique() if feature == "codon" else sorted(frame[feature].unique())
        matrix = frame.groupby(["photosynthesis_type", feature])[value].mean().unstack().reindex(columns=order)
        sns.heatmap(matrix, cmap="vlag" if feature == "codon" else "viridis",
                    center=1 if feature == "codon" else None, cbar_kws={"label": label}, ax=ax)
        ax.set(title=f"{label} ({n})", xlabel=feature.replace("_", " ").title(), ylabel="Pathway")
        save(fig, name)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5), layout="constrained")
    for p, ax in zip((149, 309), axes):
        subset = aligned.loc[aligned["spinach_position"].eq(p) & aligned["residue"].ne("-")].set_index("residue")
        frequencies = subset[["c3_fraction", "c4_fraction"]].mul(100).rename(columns={"c3_fraction":"C3", "c4_fraction":"C4"})
        frequencies.plot.bar(ax=ax, color=list(COLORS.values()), rot=0)
        ax.set(title=f"Spinach position {p} ({n})", xlabel="Amino acid", ylabel="Species within pathway (%)")
    save(fig, "10_reference_residue_frequencies")

    fig, ax = start()
    effects = baseline.loc[baseline["metric"].eq("gc_pct") &
                           baseline["evidence_filter"].isin(["baseline", "expanded"])].copy()
    effects["n"] = effects.apply(lambda r: f"{r['n_c3']:.0f}/{r['n_c4']:.0f}", axis=1)
    sns.barplot(data=effects, x="scope", y="difference_c4_minus_c3", hue="evidence_filter", ax=ax, errorbar=None)
    for container, evidence in zip(ax.containers, ("baseline", "expanded")):
        labels = effects.loc[effects["evidence_filter"].eq(evidence)].set_index("scope")["n"]
        ax.bar_label(container, labels=[labels[k.get_text()] for k in ax.get_xticklabels()], padding=3, fontsize=8)
    ax.margins(y=.22)
    ax.axhline(0, color="black", linewidth=.8)
    ax.set(title="GC effects and C3/C4 sample sizes", xlabel="Scope", ylabel="C4 − C3 GC (percentage points)")
    save(fig, "11_baseline_expanded_effect")

    fig, ax = start(9, 5)
    cov = coverage.dropna(subset=["wcvp_id"]).drop_duplicates("wcvp_id")["sequence_status"].value_counts()
    cov.index = cov.index.str.replace("_", " ")
    total = cov.sum()
    bars = ax.barh(cov.index, cov / total * 100, color="#287c91")
    ax.bar_label(bars, labels=[f"{count:,} ({count / total:.1%})" for count in cov], padding=3)
    ax.margins(x=.27)
    ax.set(title=f"NCBI evidence for historical WCVP species (n={total:,})", xlabel="Species (%)")
    save(fig, "12_ncbi_coverage")

    fig, ax = start(10, 5)
    evidence = group.loc[group["metric"].eq("gc_pct") & group["scope"].eq("Poaceae") &
                         group["evidence_filter"].isin(["species_level_evidence", "genus_inferred"])]
    mean = evidence.set_index("evidence_filter")[["mean_c3", "mean_c4"]].rename(columns={"mean_c3":"C3", "mean_c4":"C4"})
    mean.index = ["Genus inference" if k == "genus_inferred" else "Species evidence" for k in mean.index]
    mean.plot.bar(ax=ax, rot=0, color=list(COLORS.values()))
    for i, container in enumerate(ax.containers):
        ax.bar_label(container, labels=[f"n={v}" for v in evidence[["n_c3","n_c4"][i]]], padding=3)
    ax.set(title="Evidence sensitivity in Dataset B", xlabel="Evidence", ylabel="Mean rbcL GC (%)")
    save(fig, "13_evidence_sensitivity")
    return images


def verify(root, images):
    from Bio import SeqIO
    from week14_align import project_codons

    data = {r["wcvp_id"]: r for r in rows(root / "species_metrics.csv")}
    dna = SeqIO.to_dict(SeqIO.parse(root / "rbcL_nucleotide.fasta", "fasta"))
    protein = SeqIO.to_dict(SeqIO.parse(root / "rbcL_protein.fasta", "fasta"))
    aligned = SeqIO.to_dict(SeqIO.parse(root / "aligned_protein.fasta", "fasta"))
    coding = SeqIO.to_dict(SeqIO.parse(root / "aligned_cds.fasta", "fasta"))
    if not set(data) == set(dna) == set(protein) == set(aligned) == set(coding):
        raise ValueError("Sequence IDs differ")
    for ident, r in data.items():
        original = str(dna[ident].seq)
        aligned_aa = str(aligned[ident].seq)
        table = int(r["translation_table"])
        if aligned_aa.replace("-", "") != str(protein[ident].seq):
            raise ValueError(f"Protein alignment mismatch: {ident}")
        if project_codons(aligned_aa, original, table) != str(coding[ident].seq):
            raise ValueError(f"Codon alignment mismatch: {ident}")
        expected = 100 * sum(base in "GC" for base in original[:-3]) / (len(original) - 3)
        if abs(float(r["gc_pct"]) - expected) > 1e-12:
            raise ValueError(f"GC mismatch: {ident}")
    cov = rows(root / "species_coverage.csv")
    if len({r["historical_id"] for r in cov}) != len(cov) or {r["wcvp_id"] for r in cov
            if r["eligible_dataset_b"] == "True"} != set(data):
        raise ValueError("Historical coverage and Dataset B disagree")
    summary = json.loads((root / "analysis_summary.json").read_bytes())
    if 1003 + summary["baseline_comparison"]["added"] - summary["baseline_comparison"]["removed"] != len(data):
        raise ValueError("Baseline reconciliation failed")
    save_json(root / "verification.json", {"status": "PASS", "species": len(data),
             "historical_names": len(cov), "dataset_b_counts": dict(Counter(r["photosynthesis_type"] for r in data.values())),
             "checks": ["unique species IDs", "translation and gap projection for every species",
                        "independent GC recalculation", "population and baseline reconciliation", "PNG resolution"],
             "png_300_dpi": images})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    verify(args.output, figures(args.output))

