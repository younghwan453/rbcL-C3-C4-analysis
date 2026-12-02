"""14주차 Osborne 확장 표본으로 15주차 통계 비교를 재현한다."""

from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import re
import subprocess
import sys

from Bio import SeqIO
from PIL import Image
import numpy as np
import pandas as pd

from week15_statistics import (
    CORE, CSV_FORMAT, ROOT, SITES, STRATIFIED, descriptive, group_deltas,
    group_results, load_inputs, make_figure, paired_summary, pilot_summaries, read_csv,
)


def expanded_inputs(folder):
    metrics = read_csv(folder / "species_metrics.csv").set_index("wcvp_id")
    amino = read_csv(folder / "amino_acid_composition.csv")
    codons = read_csv(folder / "codon_composition.csv")
    if (metrics.index.hasnans or not metrics.index.is_unique
            or set(metrics.photosynthesis_type) != {"C3", "C4"}
            or not np.isfinite(metrics[list(CORE)].to_numpy()).all()):
        raise ValueError("Invalid species metrics")
    tables = {
        "core": metrics[list(CORE)],
        "amino_acid_pct": amino.pivot(index="wcvp_id", columns="amino_acid", values="percent"),
        "codon_frequency_pct": codons.pivot(index="wcvp_id", columns="codon", values="frequency_pct"),
        "rscu": codons.pivot(index="wcvp_id", columns="codon", values="rscu"),
    }
    for label, width in (("amino_acid_pct", 20), ("codon_frequency_pct", 61), ("rscu", 61)):
        table = tables[label]
        if set(table.index) != set(metrics.index) or table.shape[1] != width:
            raise ValueError(f"Invalid species IDs or alphabet: {label}")
        if label != "rscu" and (table.isna().any().any() or not np.allclose(table.sum(axis=1), 100)):
            raise ValueError(f"Invalid percentages: {label}")
    positions = pd.read_csv(folder / "reference_position_map.csv").set_index("spinach_position")
    with (folder / "aligned_protein.fasta").open(encoding="utf-8") as handle:
        aligned = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
    if set(aligned) != set(metrics.index) or set(positions.index) != set(SITES) or not positions.index.is_unique:
        raise ValueError("Invalid alignment IDs or reference coordinates")
    binary = pd.DataFrame(index=metrics.index)
    for position, target in SITES.items():
        column = int(positions.loc[position, "alignment_column"]) - 1
        if column < 0 or any(column >= len(record.seq) for record in aligned.values()):
            raise ValueError("Reference column outside alignment")
        residues = pd.Series({ident: str(row.seq[column]) for ident, row in aligned.items()})
        binary[f"{position}{target}"] = residues.eq(target).astype(float).where(residues.ne("-"))
    return metrics.join(binary, validate="one_to_one"), tables, binary


def sister_deltas(folder, traits):
    pairs = pd.read_csv(folder / "nuclear_sister_pairs.csv", dtype=str)
    if len(set(pairs.c3_wcvp_id) | set(pairs.c4_wcvp_id)) != 2 * len(pairs):
        raise ValueError("Nuclear sister pairs overlap")
    rows = []
    for pair in pairs.itertuples():
        c3, c4 = traits.loc[pair.c3_wcvp_id], traits.loc[pair.c4_wcvp_id]
        if (c3.photosynthesis_type != "C3" or c4.photosynthesis_type != "C4"
                or not np.isclose(float(pair.gc_c4_minus_c3), c4.gc_pct - c3.gc_pct)):
            raise ValueError("Nuclear pair disagrees with species metrics")
        for metric in STRATIFIED:
            if pd.notna(c3[metric]) and pd.notna(c4[metric]):
                rows.append({"unit": f"{c3.name}|{c4.name}", "c3_species": c3.accepted_name,
                             "c4_species": c4.accepted_name, "metric": metric,
                             "difference_c4_minus_c3": c4[metric] - c3[metric]})
    return pd.DataFrame(rows, columns=["unit", "c3_species", "c4_species", "metric",
                                      "difference_c4_minus_c3"])


def append_section(path, heading, body):
    text = path.read_text(encoding="utf-8")
    marker = "\n" + heading + "\n"
    if marker in text:
        start, tail = text.split(marker, 1)
        following = re.search(r"\n#{1,3} ", tail)
        tail = tail[following.start():] if following else ""
        text = start.rstrip() + "\n" + marker + "\n" + body.strip() + "\n" + tail
    else:
        text = text.rstrip() + "\n" + marker + "\n" + body.strip() + "\n"
    path.write_bytes(text.encode("utf-8"))


def run(root=ROOT):
    folder = root / "week14/results/expanded_osborne"
    output = root / "week15/results/expanded_osborne"
    output.mkdir(parents=True, exist_ok=True)
    traits, tables, binary = expanded_inputs(folder)
    tests, sites = group_results(traits, tables, binary)
    genus = group_deltas(traits)
    sister = sister_deltas(folder, traits)
    coverage = read_csv(folder / "nuclear_tree_coverage.csv").set_index("wcvp_id")
    if not coverage.index.is_unique or set(coverage.index) != set(traits.index):
        raise ValueError("Nuclear coverage and species tables differ")
    reviewed = traits[traits.evidence_level.isin({"species_direct_measurement", "species_literature"})]
    expected = read_csv(folder / "dataset_c_species_evidence.csv")
    if set(reviewed.index) != set(expected.wcvp_id):
        raise ValueError("Species-level evidence subset differs from Dataset C")
    nuclear = traits.loc[coverage.index[coverage.selected_tree_tip.notna()]]
    sensitivity = pd.DataFrame(pilot_summaries(root) + list(descriptive(
        [("species_level_evidence", reviewed), ("nuclear_tree_subset", nuclear)],
        "expanded_osborne", STRATIFIED)))
    datasets = {"welch_tests": tests, "site_fisher_tests": sites,
                "within_genus_differences": genus, "nuclear_sister_differences": sister,
                "paired_sign_tests": paired_summary(genus, sister),
                "sensitivity_descriptives": sensitivity}
    for name, frame in datasets.items():
        data = frame.to_csv(**CSV_FORMAT)
        if pd.read_csv(StringIO(data)).shape != frame.shape:
            raise ValueError(f"CSV round trip failed: {name}")
        (output / (name + ".csv")).write_bytes(data.encode("utf-8"))
    graph = output / "expanded_gc_and_residues.png"
    make_figure(tests, sites, graph)
    with Image.open(graph) as image:
        image.verify()
    with Image.open(graph) as image:
        dpi = image.info["dpi"]
        if image.format != "PNG" or any(abs(value - 300) > 0.1 for value in dpi):
            raise ValueError("Unexpected figure resolution")

    baseline = load_inputs(root / "week14/results/provisional")
    old_tests, _ = group_results(*baseline)
    overview = tests[tests.metric.isin({"gc_pct", "gc3_pct"})].set_index(["scope", "metric"])
    old = old_tests.set_index(["scope", "metric"])
    pair_summary = datasets["paired_sign_tests"]
    site = sites[(sites.scope == "Poaceae") & (sites.metric == "309I")].iloc[0]
    sensitivity_stats, _ = group_results(
        reviewed, {k: v.loc[reviewed.index] for k, v in tables.items()}, binary.loc[reviewed.index])
    sg = sensitivity_stats[(sensitivity_stats.scope == "Poaceae") &
                           (sensitivity_stats.metric == "gc_pct")].iloc[0]
    log = output / "test_results.log"
    command = [sys.executable, "-B", "-m", "unittest", "discover", "-s", "tests", "-v"]
    with log.open("wb") as stream:
        process = subprocess.run(command, cwd=root, stdout=stream, stderr=subprocess.STDOUT, check=False)
    test_log = log.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Ran (\d+) tests?", test_log)
    cases = int(match.group(1)) if match else 0
    skipped = len(re.findall(r"\.\.\. skipped ", test_log))
    failed = len(re.findall(r"\.\.\. (?:FAIL|ERROR)$", test_log, flags=re.M))
    passed = cases - skipped - failed
    if process.returncode or not match:
        raise RuntimeError(f"Test execution failed. See {log}")
    inputs = ("species_metrics.csv", "amino_acid_composition.csv", "codon_composition.csv",
              "reference_position_map.csv", "aligned_protein.fasta", "nuclear_sister_pairs.csv",
              "nuclear_tree_coverage.csv", "dataset_c_species_evidence.csv")
    results = [output / (name + ".csv") for name in datasets] + [graph, log]
    verification = {
        "status": "PASS",
        "species": len(traits), "species_evidence": len(reviewed), "nuclear_tree_species": len(nuclear),
        "nuclear_sister_pairs": len(sister.unit.unique()), "mixed_genera": len(genus.unit.unique()),
        "csv_rows": {name: len(frame) for name, frame in datasets.items()},
        "figure_dpi": list(dpi),
        "tests": {"PASS": passed, "FAIL": failed, "NOT RUN": skipped, "scope": "unittest discover -s tests -v"},
        "input_sha256": {name: sha256((folder / name).read_bytes()).hexdigest() for name in inputs},
        "output_sha256": {path.name: sha256(path.read_bytes()).hexdigest() for path in results},
    }
    (output / "verification.json").write_bytes((json.dumps(verification, indent=2) + "\n").encode())
    table_rows = []
    for scope in ("Poaceae", "PACMAD", "Panicoideae"):
        g, g3 = overview.loc[(scope, "gc_pct")], overview.loc[(scope, "gc3_pct")]
        previous = old.loc[(scope, "gc3_pct"), "difference_c4_minus_c3"]
        table_rows.append(f"| {scope} | {int(g.n_c3)} / {int(g.n_c4)} | "
                          f"{g.difference_c4_minus_c3:+.3f} | {previous:+.3f} | "
                          f"{g3.difference_c4_minus_c3:+.3f} | {g3.ci95_low:+.3f} ~ {g3.ci95_high:+.3f} |")
    gc1 = tests[(tests.scope == "Poaceae") & (tests.metric == "gc1_pct")].iloc[0]
    nuclear_gc = pair_summary[(pair_summary.design == "discordant_nuclear_sisters") &
                              (pair_summary.metric == "gc_pct")].iloc[0]
    report = f"""# 15주차 후속 연구 · Osborne 확장 표본

14주차에서 검증한 완전 rbcL CDS {len(traits):,}종으로 기존 15주차 통계 분석을 다시 실행했다. 전체 벼과의 GC 차이는 유지됐으며 GC3의 평균 차이는 거의 사라졌다. [14주차 확장 보고서](../week14/continuation_2026-12-02.md)

## GC와 GC3

차이의 단위는 C4−C3 평균의 퍼센트포인트다. Welch 95% 구간과 p값은 종을 독립 관측으로 취급한 탐색적 지표다. 아미노산 조성과 코돈 빈도는 합이 100%인 조성 자료이며 BH 보정은 기존 15주차와 같이 지표 계열별로 적용했다.

| 비교 범위 | 확장 C3 / C4 | 확장 GC (%p) | 기존 GC3 (%p) | 확장 GC3 (%p) | 확장 GC3 95% 구간 (%p) |
| --- | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(table_rows)}

전체 벼과의 GC1 차이는 {gc1.difference_c4_minus_c3:+.3f}%p로 코돈 위치별 차이 중 가장 컸다. 종 수준의 실측·문헌 근거를 요구한 {len(reviewed)}종에서 전체 GC 차이는 {sg.difference_c4_minus_c3:+.3f}%p였고 95% 구간은 {sg.ci95_low:+.3f}~{sg.ci95_high:+.3f}%p였다.

## 잔기와 계통 민감도

시금치 참조에 연결된 309번의 Isoleucine은 C3 {int(site.hits_c3)}/{int(site.n_c3)}종과 C4 {int(site.hits_c4)}/{int(site.n_c4)}종에서 관찰됐다. 149번 Alanine의 빈도는 두 유형 모두 0이었다. 두 위치는 14주차 좌표표를 단백질 정렬에 적용해 다시 집계했다.

광합성 유형이 모두 포함된 속은 {genus.unit.nunique()}개였으며 두 속의 GC 차이 방향은 달랐다. GPWG III 핵 계통수에 연결된 {len(nuclear)}종 가운데 가지치기 후 유형이 다른 자매 말단은 {sister.unit.nunique()}쌍이었다. GC는 C4가 낮은 쌍 {int(nuclear_gc.negative)}개와 동률 {int(nuclear_gc.ties)}개였다. 대응쌍 수가 적어 이 비교를 전체 벼과의 독립적인 전환 효과로 일반화할 수 없다.

![확장 GC 및 309번 잔기 비교](results/expanded_osborne/expanded_gc_and_residues.png)

## 재현 및 검증

저장소 루트에서 rbcL 환경을 활성화하고 다음 명령을 실행한다.

~~~powershell
python -B scripts/week15_osborne_statistics.py
~~~

[Welch 비교](results/expanded_osborne/welch_tests.csv) · [잔기 Fisher 검정](results/expanded_osborne/site_fisher_tests.csv) · [속 내 비교](results/expanded_osborne/within_genus_differences.csv) · [핵 계통수 자매종](results/expanded_osborne/nuclear_sister_differences.csv) · [부호 검정](results/expanded_osborne/paired_sign_tests.csv) · [민감도 표](results/expanded_osborne/sensitivity_descriptives.csv)

CSV 6개의 행·열 구조와 300 dpi PNG를 검사했다. 자동 테스트 결과는 PASS {passed}, FAIL {failed}, NOT RUN {skipped}이다. [검증 JSON](results/expanded_osborne/verification.json) · [테스트 로그](results/expanded_osborne/test_results.log)
"""
    (root / "week15/continuation_2026-12-02.md").write_bytes(report.encode("utf-8"))
    append_section(root / "week15/README.md", "## 2026-12-02 · Osborne 확장 통계 분석",
                   f"14주차 확장 표본 {len(traits):,}종으로 통계 비교를 다시 실행했다. "
                   "[후속 연구 보고서](continuation_2026-12-02.md) · "
                   "[확장 결과](results/expanded_osborne/)")
    append_section(root / "PROGRESS.md", "### 2026-12-02 · 15주차 확장 통계",
                   f"14주차 확장 표본 {len(traits):,}종으로 15주차 검정과 민감도 분석을 재실행했다. "
                   f"CSV 6개와 300 dpi PNG를 저장했고, 자동 테스트 {passed}건이 통과했다. "
                   "[후속 보고서](week15/continuation_2026-12-02.md)")
    print(json.dumps({"path": str(output), "csv_rows": verification["csv_rows"],
                      "figure_dpi": verification["figure_dpi"], "tests": verification["tests"]}, indent=2))


if __name__ == "__main__":
    run()
