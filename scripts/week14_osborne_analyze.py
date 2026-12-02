"""확장된 역사 표본과 현재 비교 표본을 구성하고 종별 조성을 계산한다."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from week12_gc import nucleotide_metrics
from scripts.week13_composition import sequence_composition
from week14_ncbi import save_json
from week14_osborne_population import BINARY, SPECIES_EVIDENCE, Names
from week14_osborne_sources import emit
from week14_osborne_targeted import identify
from week14_screen import rows, summarize


def rank_accessions(candidates):
    unique = {r["nucleotide_accession"]: r for r in candidates}
    return sorted(unique.values(), key=lambda r: (int(r["source_quality"]), r["nucleotide_accession"]))


def fasta(dataset, path, field):
    records = [SeqRecord(Seq(row[field]), id=row["wcvp_id"], description=row["accepted_name"])
               for row in dataset]
    SeqIO.write(records, path, "fasta")


def counts(records):
    return dict(Counter(r["photosynthesis_type"] for r in records))


def metric_rows(dataset):
    metrics, amino, codons = [], [], []
    for r in dataset:
        dna = Seq(r["cds"])
        protein = r["protein"]
        table = int(r["translation_table"])
        current = nucleotide_metrics(dna, table)
        independent = 100 * sum(base in "GC" for base in str(dna)[:-3]) / (len(dna) - 3)
        if not math.isclose(independent, current["gc_pct"], abs_tol=1e-12):
            raise ValueError(f"GC verification failed for {r['wcvp_id']}")
        a, p, c = sequence_composition(dna, protein, table)
        metrics.append({k: v for k, v in r.items() if k not in {"cds", "protein"}} | current | p)
        labels = {k: r[k] for k in ("wcvp_id", "photosynthesis_type", "evidence_level", "subfamily")}
        amino.extend(labels | row for row in a)
        codons.extend(labels | row for row in c)
    return metrics, amino, codons


def stage_summary(metrics, label):
    available = [r for r in summarize(metrics) if r["evidence_filter"] == "all_archived"]
    for row in available:
        row["evidence_filter"] = label
    return available


def compare_baseline(metrics, provisional, output, classification, coverage, original_candidates):
    baseline = rows(provisional / "provisional_species_metrics.csv")
    for row in baseline:
        for field in ("gc_pct", "gc1_pct", "gc2_pct", "gc3_pct", "molecular_weight_da",
                      "isoelectric_point", "gravy"):
            row[field] = float(row[field])
    original_summary = stage_summary(baseline, "baseline")
    stored = {(r["scope"], r["metric"]): r for r in rows(provisional / "provisional_group_metrics.csv")
              if r["evidence_filter"] == "all_archived"}
    for r in original_summary:
        old = stored[r["scope"], r["metric"]]
        if not all(int(old[k]) == r[k] for k in ("n_c3", "n_c4")):
            raise ValueError("Baseline counts differ")
        if not math.isclose(float(old["difference_c4_minus_c3"]), r["difference_c4_minus_c3"], abs_tol=1e-12):
            raise ValueError("Baseline effect size differs")
    old = {r["wcvp_id"]: r for r in baseline}
    new = {r["wcvp_id"]: r for r in metrics}
    added = [r for i, r in new.items() if i not in old]
    removed = [r | {"new_classification": classification.get(i, {}).get("photosynthesis_type", ""),
                    "reason": coverage.get(i, {}).get("status", "historical_taxonomy_unresolved")}
               for i, r in old.items() if i not in new]
    changes = []
    baseline_candidates = {r["nucleotide_accession"] for r in
                           rows(provisional / "provisional_candidate_accessions.csv")}
    for ident in sorted(set(old) | set(new)):
        prior, now = old.get(ident, {}), new.get(ident, {})
        new_class = classification.get(ident, {})
        if (prior.get("photosynthesis_type") != new_class.get("photosynthesis_type")
                or ident not in old or ident not in new):
            changes.append({"wcvp_id": ident, "accepted_name": (now or prior)["accepted_name"],
                            "baseline_type": prior.get("photosynthesis_type", ""),
                            "expanded_type": new_class.get("photosynthesis_type", ""),
                            "expanded_evidence": new_class.get("evidence_level", ""),
                            "expanded_reason": new_class.get("classification_reason", ""),
                            "status": "added" if not prior else "removed" if not now else "reclassified"})
    for r in added:
        acc = r["nucleotide_accession"]
        r["addition_reason"] = (
            "additional_NCBI_accession" if acc not in original_candidates else
            "updated_classification_or_species_eligibility" if acc in baseline_candidates else
            "recovered_source_taxonomy_or_classification"
        )
    emit(output, "added_species", added, ("wcvp_id", "accepted_name"))
    emit(output, "removed_species", removed, ("wcvp_id", "accepted_name", "reason"))
    emit(output, "classification_changes", changes, ("wcvp_id", "accepted_name"))
    acc_changes = [{"wcvp_id": i, "accepted_name": new[i]["accepted_name"],
                    "baseline_accession": old[i]["nucleotide_accession"], "expanded_accession": new[i]["nucleotide_accession"],
                    "gc_pct_change": new[i]["gc_pct"] - old[i]["gc_pct"]}
                   for i in sorted(old.keys() & new.keys())
                   if old[i]["nucleotide_accession"] != new[i]["nucleotide_accession"]]
    emit(output, "representative_changes", acc_changes, ("wcvp_id", "accepted_name"))
    keep = old.keys() & new.keys()
    stages = [
        ("retained_baseline", [old[i] for i in sorted(keep)]),
        ("retained_reclassified", [old[i] | {"photosynthesis_type": new[i]["photosynthesis_type"]} for i in sorted(keep)]),
        ("retained_expanded", [new[i] for i in sorted(keep)]),
        ("expanded", metrics),
    ]
    emit(output, "baseline_vs_expanded", original_summary +
         [r for name, data in stages for r in stage_summary(data, name)])
    return {"baseline_total": len(baseline), "added": len(added), "removed": len(removed),
            "representative_changes": len(acc_changes), "retained_type_changes":
                sum(old[i]["photosynthesis_type"] != new[i]["photosynthesis_type"] for i in keep)}


def build(source, output, provisional, lineage_paths, targets):
    population = rows(output / "population_master.csv")
    classification = {r["wcvp_id"]: r for r in rows(output / "photosynthesis_classification_master.csv")}
    names = Names(source / "wcvp_v16.zip")
    lineage = {}
    for path in lineage_paths:
        if path.exists():
            lineage.update(json.loads(path.read_bytes()))
    prior = rows(output / "cache_records.csv")
    prior_ids = {r["nucleotide_accession"] for r in prior}
    files = ["supplemental_cache_records.csv", "targeted_cache_records.csv"]
    all_records = prior + [record for f in files if (output / f).is_file() for record in rows(output / f)]
    search = {r["wcvp_id"]: r for r in rows(output / "targeted_species_search.csv")} if targets and (
        output / "targeted_species_search.csv").exists() else {}
    missing_download_groups = set()
    if targets and (targets / "snapshot.json").is_file():
        requested = set(json.loads((targets / "snapshot.json").read_bytes())["new_accessions"])
        downloaded = {r["nucleotide_accession"] for r in all_records}
        for path in (targets / "search").glob("*.json"):
            if set(json.loads(path.read_bytes())["ids"]) & (requested - downloaded):
                missing_download_groups.add(path.stem)
    review_path = output / "large_record_source_review.csv"
    reclassified_sources = {r["nucleotide_accession"]: r for r in rows(review_path)} if review_path.exists() else {}
    by_id, candidate_audit, unmapped, accession_ids = defaultdict(list), [], [], set()
    for record in all_records:
        acc = record["nucleotide_accession"]
        if acc in accession_ids:
            raise ValueError(f"Duplicate accession across inputs: {acc}")
        accession_ids.add(acc)
        ident, method = identify(record, names, lineage)
        source_review = reclassified_sources.get(acc, {})
        entry = record | {"wcvp_id": ident, "mapping_method": method,
                          "original_source_quality": record["source_quality"],
                          "source_quality": source_review.get("new_source_quality", record["source_quality"]),
                          "source_quality_review": source_review.get("reason", ""),
                          "ncbi_species_taxid": lineage.get(record["record_taxonomy_id"], {}).get("species_taxid", "")}
        if ident:
            by_id[ident].append(entry)
        elif record["status"] == "validated":
            unmapped.append({k: v for k, v in entry.items() if k not in {"cds", "protein"}})
    emit(output, "unmatched_validated_accessions", unmapped, ("wcvp_id", "nucleotide_accession"))
    dataset_b, dataset_e, representative, partial = [], [], [], []
    partial_fasta = []
    coverage = {}
    quality = ("RefSeq complete plastome", "GenBank complete plastome",
               "RefSeq complete rbcL CDS", "GenBank complete rbcL CDS")
    for ident, info in classification.items():
        historical = info["historical_membership"] == "True"
        available = by_id.get(ident, [])
        eligible = rank_accessions([r for r in available if r["status"] == "validated"
                                    and int(r["source_quality"]) < 4])
        partials = [r for r in available if r["partial_evidence"] == "True"]
        target = search.get(ident, {})
        searched = target.get("search_status") or ("snapshot_hit" if available else "not_yet_searched")
        if eligible:
            seq_status = "complete_cds_available"
        elif partials:
            seq_status = "partial_sequence_only"
        elif available:
            seq_status = "validation_failed"
        elif target.get("query_group") in missing_download_groups:
            seq_status = "download_failed"
        elif searched == "completed":
            seq_status = "sequence_not_found"
        else:
            seq_status = "not_yet_searched"
        status = ("photosynthesis_type_unresolved" if eligible and info["photosynthesis_type"] not in BINARY
                  else seq_status)
        coverage[ident] = info | {"sequence_status": seq_status, "status": status, "search_status": searched,
                                  "observed_accessions": len(available), "complete_accessions": len(eligible),
                                  "partial_accessions": len(partials)}
        if partials and not eligible and historical:
            for entry in partials:
                fragment = entry.get("partial_fragment", "")
                partial.append({k: v for k, v in entry.items() if k not in {"cds", "protein", "partial_fragment"}} |
                               {"accepted_name": info["accepted_name"], "fragment_fasta_available": bool(fragment)})
                if fragment:
                    partial_fasta.append(SeqRecord(Seq(fragment), id=entry["nucleotide_accession"],
                                                   description=f"{ident} {info['accepted_name']}"))
        if not eligible:
            continue
        best = eligible[0]
        best_hash = sha256(best["cds"].encode()).hexdigest()
        ident_subfamily = {r["subfamily"] for r in eligible} - {""}
        subfamily = next(iter(ident_subfamily)) if len(ident_subfamily) == 1 else ""
        chosen = info | best | {"subfamily": subfamily, "distinct_cds": len({r["cds"] for r in eligible}),
                                "eligible_records": len(eligible), "cds_sha256": best_hash}
        if info["photosynthesis_type"] in BINARY:
            if historical:
                dataset_b.append(chosen)
            dataset_e.append(chosen)
        for entry in eligible:
            select = entry is best
            audit = {k: v for k, v in entry.items() if k not in {"cds", "protein", "partial_fragment"}} | {
                "accepted_name": info["accepted_name"], "historical_membership": historical,
                "photosynthesis_type": info["photosynthesis_type"], "eligible_rank": quality[int(entry["source_quality"])],
                "selected": select, "cds_matches_selected": entry["cds"] == best["cds"],
                "selection_reason": "best source rank and accession.version order" if select else
                "lower source rank" if best["source_quality"] != entry["source_quality"] else "accession.version tie-break"}
            candidate_audit.append(audit)
            if select and historical:
                representative.append(audit)
    final_ids = {r["wcvp_id"] for r in dataset_b}
    hist_coverage = [coverage[r["wcvp_id"]] for r in classification.values() if r["historical_membership"] == "True"]
    for row in population:
        ident = row["wcvp_id"]
        status_data = ({k: coverage[ident][k] for k in ("sequence_status", "status", "search_status",
                       "observed_accessions", "complete_accessions", "partial_accessions")} if ident else
                       {"sequence_status": "taxonomy_unresolved", "status": "taxonomy_unresolved",
                        "search_status": "not_yet_searched", "observed_accessions": 0,
                        "complete_accessions": 0, "partial_accessions": 0})
        row.update(status_data, eligible_dataset_b=ident in final_ids and row["photosynthesis_type"] in BINARY)
        if row["status"] == "complete_cds_available" and row["photosynthesis_type"] not in BINARY:
            row["status"] = "photosynthesis_type_unresolved"
    emit(output, "population_master", population)
    emit(output, "dataset_a_historical_population", population)
    emit(output, "species_coverage", population)
    emit(output, "excluded_species", [r for r in population if not r["eligible_dataset_b"]])
    emit(output, "candidate_accessions", candidate_audit)
    emit(output, "representative_accessions", [r for r in representative if r["wcvp_id"] in final_ids])
    emit(output, "dataset_d_partial_accessions", partial, ("wcvp_id", "nucleotide_accession"))
    SeqIO.write(partial_fasta, output / "dataset_d_partial_sequences.fasta", "fasta")
    emit(output, "dataset_e_current_poaceae", [{k: v for k, v in r.items() if k not in {"cds", "protein"}}
                                              for r in dataset_e])
    shared_dna = Counter(r["cds_sha256"] for r in dataset_b)
    for r in dataset_b:
        r["species_with_identical_cds"] = shared_dna[r["cds_sha256"]]
    metrics, amino, codons = metric_rows(dataset_b)
    species_evidence = [r for r in metrics if r["evidence_level"] in SPECIES_EVIDENCE]
    genus_evidence = [r for r in metrics if r["evidence_level"] == "genus_inferred"]
    emit(output, "dataset_c_species_evidence", species_evidence)
    emit(output, "species_metrics", metrics)
    emit(output, "dataset_b_full_length_rbcl", metrics)
    emit(output, "amino_acid_composition", amino)
    emit(output, "codon_composition", codons)
    emit(output, "group_metrics", stage_summary(metrics, "all_historical") +
         stage_summary(species_evidence, "species_level_evidence") + stage_summary(genus_evidence, "genus_inferred"))
    distributions = Counter((r["subfamily"], r["accepted_name"].split()[0], r["photosynthesis_type"]) for r in metrics)
    emit(output, "taxonomic_distribution", [{"subfamily": s, "genus": g, "photosynthesis_type": t, "n_species": n}
                                          for (s, g, t), n in sorted(distributions.items())])
    fasta(dataset_b, output / "rbcL_nucleotide.fasta", "cds")
    fasta(dataset_b, output / "rbcL_protein.fasta", "protein")
    fasta(dataset_e, output / "dataset_e_rbcl_nucleotide.fasta", "cds")
    base_delta = compare_baseline(metrics, provisional, output, classification, coverage,
                                  prior_ids)
    summary = {
        "accession_records": len(all_records), "accession_status": dict(Counter(r["status"] for r in all_records)),
        "unmapped_validated_accessions": len(unmapped),
        "historical_coverage_unique_wcvp_species": dict(Counter(r["sequence_status"] for r in hist_coverage)),
        "historical_search_unique_wcvp_species": sum(r["search_status"] in {"completed", "snapshot_hit"}
                                                      for r in hist_coverage),
        "target_search_status": dict(Counter(r["search_status"] for r in search.values())),
        "historical_unresolved_taxonomy_names": sum(not r["wcvp_id"] for r in population),
        "dataset_b": counts(metrics), "dataset_c": counts(species_evidence), "dataset_e": counts(dataset_e),
        "dataset_d_species": len({r["wcvp_id"] for r in partial}),
        "dataset_d_fragment_records": len(partial_fasta),
        "source_quality_review": {"reviewed": len(reclassified_sources),
                                  "eligible_as_cds": sum(int(r["new_source_quality"]) < 4
                                                         for r in reclassified_sources.values()),
                                  "dataset_b_without_review": len({r["wcvp_id"] for r in candidate_audit
                                      if r["wcvp_id"] in final_ids and int(r["original_source_quality"]) < 4})},
        "cache_only_eligible_dataset_b": len({r["wcvp_id"] for r in candidate_audit
                                               if r["wcvp_id"] in final_ids and r["nucleotide_accession"] in
                                               prior_ids}),
        "distinct_CDS_in_dataset_b": len(shared_dna), "baseline_comparison": base_delta,
    }
    save_json(output / "analysis_summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for label in ("source", "output", "provisional"):
        parser.add_argument(label, type=Path)
    parser.add_argument("--lineage-paths", nargs="+", type=Path, required=True)
    parser.add_argument("--targets", type=Path)
    build(**vars(parser.parse_args()))

