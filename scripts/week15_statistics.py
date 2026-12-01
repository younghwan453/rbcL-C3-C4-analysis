"""15주차 벼과 rbcL의 종별 탐색 비교와 계통 민감도 분석."""

import argparse
from pathlib import Path
import math

from Bio import Phylo
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
PACMAD = {"Aristidoideae", "Arundinoideae", "Chloridoideae", "Danthonioideae",
          "Micrairoideae", "Panicoideae"}
GROUPS = ("C3", "C4")
CORE = ("gc_pct", "gc1_pct", "gc2_pct", "gc3_pct",
        "molecular_weight_da", "isoelectric_point", "gravy")
STRATIFIED = ("gc_pct", "gc3_pct", "309I")
SITES = {149: "A", 309: "I"}
CSV_FORMAT = {"index": False, "float_format": "%.12g", "lineterminator": "\n"}


def read_csv(path):
    return pd.read_csv(path, dtype={"wcvp_id": str})


def load_inputs(folder):
    frame = read_csv(folder / "provisional_species_metrics.csv").set_index("wcvp_id")
    if set(frame["photosynthesis_type"]) != set(GROUPS) or frame.index.hasnans or not frame.index.is_unique:
        raise ValueError("Expected unique IDs and both photosynthetic groups")
    if not np.isfinite(frame[list(CORE)].to_numpy()).all():
        raise ValueError("Core traits must be finite")
    amino = read_csv(folder / "provisional_amino_acid_composition.csv")
    codons = read_csv(folder / "provisional_codon_composition.csv")
    residues = read_csv(folder / "provisional_species_candidate_residues.csv")
    for long in (amino, codons, residues):
        if set(long["wcvp_id"]) != set(frame.index):
            raise ValueError("Species ID mismatch in week 14 inputs")
    if not residues["photosynthesis_type"].eq(residues["wcvp_id"].map(frame["photosynthesis_type"])).all():
        raise ValueError("Photosynthesis labels differ between residue and species tables")
    aa = amino.pivot(index="wcvp_id", columns="amino_acid", values="percent")
    frequency = codons.pivot(index="wcvp_id", columns="codon", values="frequency_pct")
    rscu = codons.pivot(index="wcvp_id", columns="codon", values="rscu")
    if aa.shape[1] != 20 or frequency.shape[1] != 61 or rscu.shape != frequency.shape:
        raise ValueError("Unexpected amino-acid or sense-codon alphabet")
    if aa.isna().any().any() or frequency.isna().any().any():
        raise ValueError("Missing composition values")
    if not np.allclose(aa.sum(axis=1), 100) or not np.allclose(frequency.sum(axis=1), 100):
        raise ValueError("Composition percentages do not sum to 100 by species")
    sites = residues.pivot(index="wcvp_id", columns="spinach_position", values="residue")
    if set(sites.columns) != set(SITES):
        raise ValueError("Expected both spinach reference sites")
    binary = pd.DataFrame(index=sites.index)
    for position, target in SITES.items():
        residue = sites[position]
        binary[f"{position}{target}"] = residue.eq(target).astype(float).where(
            residue.notna() & residue.ne("-"))
    traits = frame.join(binary, validate="one_to_one")
    return traits, {"core": frame[list(CORE)], "amino_acid_pct": aa,
                    "codon_frequency_pct": frequency, "rscu": rscu}, binary


def summarize(a, b):
    """C4−C3 차이를 부호 있는 방향으로 산출한다."""
    a, b = pd.Series(a, dtype=float).dropna().to_numpy(), pd.Series(b, dtype=float).dropna().to_numpy()
    n3, n4 = len(a), len(b)
    m3, m4 = (np.mean(a) if n3 else np.nan), (np.mean(b) if n4 else np.nan)
    s3 = (0.0 if np.ptp(a) == 0 else np.std(a, ddof=1)) if n3 > 1 else np.nan
    s4 = (0.0 if np.ptp(b) == 0 else np.std(b, ddof=1)) if n4 > 1 else np.nan
    result = dict(n_c3=n3, n_c4=n4, mean_c3=m3, mean_c4=m4, sd_c3=s3, sd_c4=s4,
                  difference_c4_minus_c3=m4 - m3, hedges_g=np.nan,
                  ci95_low=np.nan, ci95_high=np.nan, p_value=np.nan)
    if min(n3, n4) < 2:
        return {**result, "status": "insufficient_n"}
    if s3 == 0 and s4 == 0:
        return {**result, "status": "both_groups_constant"}
    delta = m4 - m3
    degrees = n3 + n4 - 2
    pooled = math.sqrt(((n3 - 1) * s3**2 + (n4 - 1) * s4**2) / degrees)
    correction = (math.exp(gammaln(degrees / 2) - .5 * math.log(degrees / 2)
                           - gammaln((degrees - 1) / 2)) if degrees > 1 else np.nan)
    s3_sq, s4_sq = s3**2 / n3, s4**2 / n4
    var = s3_sq + s4_sq
    if var == 0:
        return {**result, "status": "zero_standard_error"}
    df = var**2 / (s3_sq**2 / (n3 - 1) + s4_sq**2 / (n4 - 1))
    t = delta / math.sqrt(var)
    half_width = stats.t.ppf(.975, df) * math.sqrt(var)
    return {**result, "hedges_g": correction * delta / pooled,
            "ci95_low": delta - half_width, "ci95_high": delta + half_width,
            "p_value": 2 * stats.t.sf(abs(t), df), "status": "tested"}


def adjust(frame, keys):
    """유효한 검정만 계획된 검정군별 BH 보정에 포함한다."""
    frame = frame.copy()
    frame["p_bh"] = np.nan
    for _, family in frame.groupby(keys, sort=False):
        valid = family["p_value"].dropna()
        if len(valid):
            frame.loc[valid.index, "p_bh"] = multipletests(valid, method="fdr_bh")[1]
    return frame


def groups(frame):
    return {"Poaceae": frame.index, "PACMAD": frame.index[frame["subfamily"].isin(PACMAD)],
            "Panicoideae": frame.index[frame["subfamily"].eq("Panicoideae")]}


def group_results(traits, tables, binary):
    tests, sites = [], []
    for scope, ids in groups(traits).items():
        a = ids[traits.loc[ids, "photosynthesis_type"].eq("C3")]
        b = ids[traits.loc[ids, "photosynthesis_type"].eq("C4")]
        for family, table in tables.items():
            for metric in table.columns:
                tests.append(dict(scope=scope, family=family, metric=metric,
                                  **summarize(table.loc[a, metric], table.loc[b, metric])))
        for metric in binary.columns:
            c3 = binary.loc[a, metric].dropna()
            c4 = binary.loc[b, metric].dropna()
            n3, n4 = len(c3), len(c4)
            hits3, hits4 = int(c3.sum()), int(c4.sum())
            tested = min(n3, n4) > 0 and 0 < hits3 + hits4 < n3 + n4
            fisher = stats.fisher_exact([[hits4, n4 - hits4], [hits3, n3 - hits3]]) if tested else None
            sites.append(dict(scope=scope, family="reference_sites", metric=metric, n_c3=n3, n_c4=n4,
                              hits_c3=hits3, hits_c4=hits4, proportion_c3=hits3 / n3 if n3 else np.nan,
                              proportion_c4=hits4 / n4 if n4 else np.nan,
                              odds_ratio_c4_vs_c3=fisher.statistic if tested else np.nan,
                              p_value=fisher.pvalue if tested else np.nan,
                              status="tested" if tested else "no_testable_variation"))
    return adjust(pd.DataFrame(tests), "family"), adjust(pd.DataFrame(sites), "family")


def group_deltas(traits):
    """두 유형이 있는 속에서 유형별 종 평균과 차이를 계산한다."""
    taxa = traits.assign(genus=traits["accepted_name"].str.split().str[0])
    records = []
    for genus, data in taxa.groupby("genus"):
        if set(data["photosynthesis_type"]) != set(GROUPS):
            continue
        for metric in STRATIFIED:
            grouped = data.groupby("photosynthesis_type")[metric]
            c3 = grouped.get_group("C3").dropna()
            c4 = grouped.get_group("C4").dropna()
            if len(c3) and len(c4):
                records.append(dict(unit=genus, metric=metric, n_c3=len(c3), n_c4=len(c4),
                                    mean_c3=c3.mean(), mean_c4=c4.mean(),
                                    difference_c4_minus_c3=c4.mean() - c3.mean()))
    return pd.DataFrame(records, columns=["unit", "metric", "n_c3", "n_c4", "mean_c3",
                                          "mean_c4", "difference_c4_minus_c3"])


def sister_deltas(tree_path, traits):
    """공개 부분 핵 계통수의 직접 자매 말단 쌍 중 유형이 다른 쌍을 사용한다."""
    tree = Phylo.read(tree_path, "newick")
    ids = [tip.name for tip in tree.get_terminals()]
    if len(ids) != len(set(ids)) or not set(ids) <= set(traits.index):
        raise ValueError("Nuclear tree IDs do not match the species table")
    result = []
    for node in tree.find_clades(terminal=False):
        if len(node.clades) != 2 or not all(clade.is_terminal() for clade in node.clades):
            continue
        a, b = (traits.loc[child.name] for child in node.clades)
        if a["photosynthesis_type"] == b["photosynthesis_type"]:
            continue
        c3, c4 = (a, b) if a["photosynthesis_type"] == "C3" else (b, a)
        for metric in STRATIFIED:
            if pd.notna(c3[metric]) and pd.notna(c4[metric]):
                result.append(dict(unit=f"{c3.name}|{c4.name}", c3_species=c3["accepted_name"],
                                   c4_species=c4["accepted_name"], metric=metric,
                                   difference_c4_minus_c3=c4[metric] - c3[metric]))
    return pd.DataFrame(result, columns=["unit", "c3_species", "c4_species",
                                         "metric", "difference_c4_minus_c3"])


def paired_summary(genus, sister):
    rows = []
    for label, frame in (("mixed_genus", genus), ("discordant_nuclear_sisters", sister)):
        for metric in STRATIFIED:
            values = frame.loc[frame["metric"].eq(metric), "difference_c4_minus_c3"]
            increasing, decreasing = int((values > 1e-9).sum()), int((values < -1e-9).sum())
            n = increasing + decreasing
            rows.append(dict(design=label, metric=metric, n_units=len(values),
                             positive=increasing, negative=decreasing, ties=len(values) - n,
                             mean_delta=values.mean(), median_delta=values.median(),
                             p_value=stats.binomtest(increasing, n).pvalue if n else np.nan))
    return adjust(pd.DataFrame(rows), "design")


def descriptive(frame, name, metrics):
    for scope, rows in frame:
        for metric in metrics:
            for group in GROUPS:
                values = rows.loc[rows["photosynthesis_type"].eq(group), metric].dropna()
                yield dict(dataset=name, scope=scope, metric=metric, group=group, n=len(values),
                           mean=values.mean(), sd=values.std(ddof=1))


def pilot_summaries(root):
    pilot = pd.read_csv(root / "week12/results/species_gc.csv")
    checks = [("all", pilot)]
    for label, rows in pilot.groupby("taxonomic_group"):
        checks.append((label, rows))
    for label, names in {
        "Flaveria": ["Flaveria"], "Atriplex": ["Atriplex"], "Cyperus": ["Cyperus"],
        "Cleomaceae": ["Tarenaya", "Gynandropsis", "Cleome"],
    }.items():
        checks.append((label, pilot[pilot["scientific_name"].str.split().str[0].isin(names)]))
    return list(descriptive(checks, "30_species_pilot", ("gc_pct", "gc3_pct")))


def make_figure(tests, sites, destination):
    figure, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    order = list(groups_order())
    for metric, color, offset in (("gc_pct", "#0072B2", -.12), ("gc3_pct", "#D55E00", .12)):
        part = tests[(tests["family"].eq("core")) & tests["metric"].eq(metric)].set_index("scope").loc[order]
        delta = part["difference_c4_minus_c3"]
        error = np.array([delta - part["ci95_low"], part["ci95_high"] - delta])
        axes[0].errorbar(delta, np.arange(len(order)) + offset, xerr=error, fmt="o",
                         capsize=3, color=color, label=metric.replace("_pct", "").upper())
    axes[0].axvline(0, color="0.45", lw=.8)
    axes[0].set(yticks=range(len(order)), yticklabels=order, xlabel="C4 - C3 (percentage points)",
                title="GC differences and 95% Welch intervals")
    axes[0].invert_yaxis()
    axes[0].legend(frameon=False)
    part = sites[sites["metric"].eq("309I")].set_index("scope").loc[order]
    for group, color, offset in (("c3", "#0072B2", -.17), ("c4", "#D55E00", .17)):
        axes[1].bar(np.arange(len(order)) + offset, 100 * part[f"proportion_{group}"],
                    width=.34, color=color, label=group.upper())
    axes[1].set(xticks=range(len(order)), xticklabels=order, ylabel="Species with I (%)",
                title="Isoleucine at spinach position 309", ylim=(0, 100))
    axes[1].legend(frameon=False)
    figure.tight_layout()
    figure.savefig(destination, dpi=300)
    plt.close(figure)


def groups_order():
    return ("Poaceae", "PACMAD", "Panicoideae")


def run(root, output):
    input_dir = root / "week14/results/provisional"
    traits, tables, binary = load_inputs(input_dir)
    tests, sites = group_results(traits, tables, binary)
    genus = group_deltas(traits)
    tree = input_dir / "provisional_nuclear_species_tree.nwk"
    sisters = sister_deltas(tree, traits)
    paired = paired_summary(genus, sisters)
    coverage = read_csv(input_dir / "provisional_nuclear_tree_coverage.csv").set_index("wcvp_id")
    if not coverage.index.is_unique or set(coverage.index) != set(traits.index):
        raise ValueError("Nuclear coverage and species tables differ")
    reviewed = traits[traits["evidence_level"].eq("reviewed_species_evidence")]
    nuclear = traits.loc[coverage.index[coverage["selected_tree_tip"].notna()]]
    sensitivity = pd.DataFrame(pilot_summaries(root) + list(descriptive(
        [("reviewed_species_evidence", reviewed), ("nuclear_tree_subset", nuclear)],
        "provisional_grasses", STRATIFIED)))
    results, figures = output / "results", output / "figures"
    results.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    for name, frame in {"welch_tests": tests, "site_fisher_tests": sites,
                        "within_genus_differences": genus, "nuclear_sister_differences": sisters,
                        "paired_sign_tests": paired, "sensitivity_descriptives": sensitivity}.items():
        frame.to_csv(results / (name + ".csv"), **CSV_FORMAT)
    make_figure(tests, sites, figures / "provisional_gc_and_residues.png")
    print(f"{len(traits)} species | {len(tests)} Welch comparison rows | {len(sites)} site rows | "
          f"{genus['unit'].nunique()} mixed genera | {sisters['unit'].nunique()} nuclear sister pairs")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=ROOT)
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    run(args.root, args.output or args.root / "week15")
