"""역사적 종 이름과 현대 종 ID를 분리해 광합성 근거를 연결한다."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re

from week12_collect import ROOT
from week14_match import WCVP_FIELDS, key, names_file, read_rows
from week14_ncbi import save_json
from week14_osborne_sources import OUTPUTS, emit
from week14_screen import rows
from week14_taxonome import assign_types, map_archive, nameparts
from week14_match import evidence_index

BINARY = {"C3", "C4"}
SPECIES_EVIDENCE = {"species_direct_measurement", "species_literature"}
PRIORITY = {"species_direct_measurement": 0, "species_literature": 1,
            "species_taxonomic_inference": 2, "genus_inferred": 3, "unresolved": 4}
AUTHOR_FIELDS = WCVP_FIELDS | {"taxon_authors", "taxon_name"}
# S3와 본문에서 단일 예외를 제외한 역사적 속 범위를 명시한 두 사례다.
EXCEPTION_DEFAULT = {"aristida": "C4", "eragrostis": "C4", "dregeochloa": "C3", "homolepis": "C3"}
NO_GENERIC = {"panicum", "streptostachys", "alloteropsis", "neurachne", "steinchisma"}


def author_key(author):
    return re.sub(r"[\s.]", "", re.sub(r"\bhitchc\.", "hitchcock", author.casefold()))


class Names:
    def __init__(self, path):
        with names_file(path) as stream:
            poaceae = [r for r in read_rows(stream, AUTHOR_FIELDS, "|,\t") if key(r["family"]) == "poaceae"]
        species = [r for r in poaceae if key(r["taxon_rank"]) == "species" and r["species"]]
        self.accepted_all = {r["plant_name_id"]: r["taxon_name"] for r in species
                             if key(r["taxon_status"]) == "accepted" and r["plant_name_id"]}
        species = [r for r in species if not r["genus_hybrid"] and not r["species_hybrid"]]
        self.accepted = {r["plant_name_id"]: f"{r['genus']} {r['species']}" for r in species
                         if key(r["taxon_status"]) == "accepted" and r["plant_name_id"]}
        self.index, self.aliases = defaultdict(list), defaultdict(set)
        self.names_by_id = defaultdict(set)
        for row in species:
            status = key(row["taxon_status"])
            ident = row["plant_name_id"] if status == "accepted" else row["accepted_plant_name_id"]
            if status not in {"accepted", "synonym"} or ident not in self.accepted:
                continue
            name = f"{row['genus']} {row['species']}"
            self.index[key(name)].append((ident, status, author_key(row["taxon_authors"])))
            self.aliases[key(name)].add(ident)
            self.names_by_id[ident].add(name)

    def match(self, name, authority="", alternatives=()):
        primary = self.index.get(key(name), ())
        primary_ids = {entry[0] for entry in primary}
        second = {i for name, _ in alternatives for i in self.aliases.get(key(name), ())}
        all_ids = primary_ids | second
        auth = author_key(authority)
        qualified = {i for i, _, a in primary if auth and auth == a}
        if len(qualified) == 1:
            ident, = qualified
            status = "accepted_exact" if any(i == ident and s == "accepted" and a == auth
                                            for i, s, a in primary) else "synonym_exact"
            return ident, status + "_authority", all_ids
        if len(all_ids) == 1 and primary_ids:
            ident, = all_ids
            status = "accepted_exact" if any(s == "accepted" for _, s, _ in primary) else "synonym_exact"
            if auth and all(a and a != auth for _, _, a in primary) and ident not in second:
                # 공백·구두점을 정규화한 명명자가 달라도 유일한 이명법 대응은 감사한다.
                status += "_authority_variant"
            return ident, status, all_ids
        synonym_proof = {i for n, a in alternatives if a for i, _, b in self.index.get(key(n), ())
                         if author_key(a) == b}
        if not primary_ids and len(all_ids) == 1 and synonym_proof == all_ids:
            return next(iter(all_ids)), "historical_synonym_authority", all_ids
        status = "multiple_candidates" if len(all_ids) > 1 else "historical_synonym_only" if all_ids else "no_match"
        return "", status, all_ids


def classify(evidence, genus_rows, archive_type):
    sources = [f"{r['source']}={r['type']}({r['level']})" for r in evidence]
    if any(r.get("review_conflict") for r in evidence):
        return "conflict", "unresolved", sources, "disagreement with later species compilation"
    if any(r["type"] == "variable" for r in evidence):
        return "variable", "species_literature", sources, "documented within-species variation"
    direct = [r for r in evidence if r["type"] != "unknown" and r["level"] in SPECIES_EVIDENCE]
    # S1의 탄소 값만으로 중간형이나 종내 차이를 덮어쓰지 않는다.
    independent = [r for r in direct if not r.get("isotope_only")]
    if independent and {r["type"] for r in independent} == {"intermediate"}:
        direct = independent
    types = {r["type"] for r in direct}
    if len(types) > 1:
        return "conflict", "unresolved", sources, "discordant species-level evidence"
    unknowns = [r for r in evidence if r["type"] == "unknown"]
    if direct:
        if unknowns and all(r.get("isotope_only") for r in direct):
            return "unknown", "unresolved", sources, "published unresolved species evidence"
        return next(iter(types)), min((r["level"] for r in direct), key=PRIORITY.get), sources, ""
    if unknowns:
        return "unknown", "unresolved", sources, "published unresolved species evidence"
    inferred = {r["type"] for r in evidence if r["level"] == "species_taxonomic_inference"}
    if len(inferred) == 1:
        return next(iter(inferred)), "species_taxonomic_inference", sources, ""
    types = {r["normalized_type"] for r in genus_rows}
    if len(types) == 1 and types <= BINARY and archive_type in {"", *types}:
        return next(iter(types)), "genus_inferred", sources, ""
    return "unknown", "unresolved", sources, "historical genus mixed, unmatched or archive disagrees"


def archive_species(archive):
    entries, counts, groups = [], Counter(), defaultdict(list)
    with archive.open(encoding="utf-8-sig") as stream:
        for line, content in enumerate(stream, 1):
            row = json.loads(content)
            parts = nameparts(row["name"])
            info = row["info"]
            counts["archive_rows"] += 1
            counts["binomial_rows" if len(parts) == 2 else "infraspecific_rows"] += 1
            name = " ".join(parts[:2])
            authority = row["name"].get("authority", "")
            related = [( " ".join(nameparts(r)), r.get("authority", "")) for r in row.get("othernames", ())
                       if len(nameparts(r)) == 2]
            counts["binomial_synonym_mentions"] += len(related)
            if info.get("Status"):
                counts["historical_status_flag"] += 1
            if info.get("Hybrid"):
                counts["historical_hybrid_flag"] += 1
            taxon = {"source": "Kew_grass_ptype.jsonlines", "archive_line": line, "historical_name": name,
                     "authority": authority, "archive_type": info["Photosynthetic type"], "names": related,
                     "rank": "species" if len(parts) == 2 else "infraspecific",
                     "status_flag": info.get("Status", ""), "hybrid_flag": info.get("Hybrid", "")}
            entries.append(taxon)
            if len(parts) == 2 and not (info.get("Status") or info.get("Hybrid")):
                groups[key(name)].append(taxon)
    counts["qualified_binomial_rows"] = sum(map(len, groups.values()))
    counts["qualified_unique_binomials"] = len(groups)
    return entries, counts, groups


def population(source, output):
    names = Names(source / "wcvp_v16.zip")
    archive = source / "Kew_grass_ptype.jsonlines"
    entries, counts, qualified = archive_species(archive)
    supplements = {i: rows(output / f"osborne_table_s{i}_{suffix}.csv") for i, suffix in OUTPUTS.items()}
    evidence_id, evidence_name, evidence_audit = defaultdict(list), defaultdict(list), []
    masked_unknown_candidates = set()

    def add(name, authority, trait, level, location, **flags):
        ident, mapping, candidates = names.match(name, authority)
        evidence = {"type": trait, "level": level, "source": location, **flags}
        if ident:
            evidence_id[ident].append(evidence)
        evidence_name[key(name)].append(evidence)
        if trait == "unknown" and not ident:
            masked_unknown_candidates.update(candidates)
        evidence_audit.append({"historical_name": name, "authority": authority, "trait": trait, "level": level,
                               "source": location, "wcvp_id": ident, "mapping": mapping,
                               "candidate_wcvp_ids": "|".join(sorted(candidates))})

    s4_by_name = defaultdict(list)
    for row in supplements[4]:
        s4_by_name[key(row["historical_name"])].append(row)
        level = row["evidence_level"]
        trait = row["normalized_type"]
        if level == "unresolved" and trait in BINARY:
            continue
        add(row["historical_name"], row["authority"], trait, level,
            f"S4:{row['worksheet']}:{row['excel_row']}")
    s2_names = {key(r["historical_name"]) for r in supplements[2]}
    for row in supplements[2]:
        name = row["historical_name"]
        add(name, row["authority"], "unknown", "unresolved", f"S2:{row['worksheet']}:{row['excel_row']}")
        if row["synonym"] not in {"", "None"} and len(row["synonym"].split()) == 2:
            add(row["synonym"], row["synonym_authority"], "unknown", "unresolved",
                f"S2 synonym:{row['worksheet']}:{row['excel_row']}")
    for file in ("osborne_table1_evidence.csv", "neurachne_review_evidence.csv"):
        for row in rows(ROOT / "week14" / file):
            add(row["name"], "", row["type"], "species_literature" if row["type"] != "unknown" else "unresolved",
                row["source"])
    # S1: 종 단위에서 모든 직접 표본이 같은 범위이며 출처 충돌이 있는 경우를 감사한다.
    isotopes = defaultdict(list)
    for row in supplements[1]:
        isotopes[key(row["historical_name"])].append(row)
    for group in isotopes.values():
        hints = {r["isotope_hint"] for r in group}
        name = group[0]["historical_name"]
        location = "S1:" + "|".join(r["document_row"] for r in group)
        if len(hints) == 1 and hints <= BINARY:
            infraspecific_only = all(r["sampled_taxon"] != name for r in group)
            if infraspecific_only and len(group) < 2:
                continue
            add(name, "", next(iter(hints)), "species_direct_measurement", location, isotope_only=True)
        elif hints & BINARY:
            add(name, "", "unknown", "unresolved", location)
    crosscheck = ROOT / "week14/results/yogadasan_archive_crosscheck.csv"
    for row in rows(crosscheck):
        if row["comparison"] == "disagree" and row["wcvp_id"]:
            add(row["published_name"], "", row["published_type"], "species_literature",
                "Yogadasan et al. 2023 Table S1")
            add(row["published_name"], "", row["archive_type"], "species_taxonomic_inference",
                "Taxonome C3/C4 discrepancy")
            # 출처가 서로 다른 판정을 전달하고 종별 원문 확인이 남은 경우는 보류한다.
            evidence_id[row["wcvp_id"]].append({"type": "unknown", "level": "unresolved",
                                                 "source": "crosscheck pending", "review_conflict": True})
    genera = defaultdict(list)
    for row in supplements[3]:
        genera[key(row["genus"])].append(row)
    old_audit, old_species, infra = map_archive(archive, names.aliases)
    reviewed, _, _ = evidence_index([ROOT / "week14/osborne_table1_evidence.csv",
                                     ROOT / "week14/neurachne_review_evidence.csv"], names.aliases)
    old = list(assign_types(names.accepted, old_species, infra, reviewed))
    taxonomy_audit = []
    for entry in entries:
        history = entry["historical_name"]
        if entry["rank"] == "infraspecific" or entry["status_flag"] or entry["hybrid_flag"]:
            ident, status, candidates = "", "outside_historical_species_count", set()
        else:
            ident, status, candidates = names.match(history, entry["authority"], entry["names"])
        record = {k: v for k, v in entry.items() if k != "names"}
        record.update(wcvp_id=ident, match_status=status, accepted_name=names.accepted.get(ident, ""),
                      candidate_wcvp_ids="|".join(sorted(candidates)),
                      historical_synonyms="|".join(n for n, _ in entry["names"]))
        taxonomy_audit.append(record)
    master, by_id = [], defaultdict(list)
    audited = {r["archive_line"]: r for r in taxonomy_audit}
    for namekey, group in sorted(qualified.items()):
        entry = group[0]
        matches = [audited[r["archive_line"]] for r in group]
        ids = {r["wcvp_id"] for r in matches}
        ident = next(iter(ids)) if len(ids) == 1 else ""
        status = matches[0]["match_status"] if len(ids) == 1 else "duplicate_historical_name_conflict"
        history = entry["historical_name"]
        genus = namekey.split()[0]
        existing = list(evidence_id.get(ident, ())) + list(evidence_name.get(namekey, ()))
        if ident in masked_unknown_candidates:
            existing.append({"type": "unknown", "level": "unresolved", "source": "ambiguous S2/S4 candidate"})
        candidates = genera[genus]
        raw_types = {r["archive_type"] for r in group}
        raw_trait = next(iter(raw_types)) if len(raw_types) == 1 else "conflict"
        if genus in NO_GENERIC:
            candidates = []
        elif genus in EXCEPTION_DEFAULT:
            candidates = [{**r, "normalized_type": EXCEPTION_DEFAULT[genus]} for r in candidates]
        if raw_trait not in BINARY and not existing:
            candidates = []
        trait, level, proof, reason = classify(existing, candidates, raw_trait)
        if namekey in s2_names:
            trait, level, reason = "unknown", "unresolved", "historical Table S2 name lacks later verified species evidence"
        if level == "genus_inferred":
            proof += [f"S3:{r['worksheet']}:{r['excel_row']}" for r in candidates]
        record = {"historical_id": f"Kew2013:{entry['archive_line']}", "historical_name": history,
                  "authority": entry["authority"], "archive_lines": "|".join(str(r["archive_line"]) for r in group),
                  "historical_type": raw_trait, "wcvp_id": ident, "accepted_name": names.accepted.get(ident, ""),
                  "match_status": status, "historical_s2_unknown": namekey in s2_names,
                  "photosynthesis_type": trait, "evidence_level": level,
                  "evidence_sources": "|".join(sorted(set(proof))), "classification_reason": reason}
        master.append(record)
        if ident:
            by_id[ident].append(record)
    classification = []
    for ident, accepted in sorted(names.accepted_all.items(), key=lambda item: item[1]):
        historical = by_id[ident]
        if historical:
            # 현행 종으로 합쳐진 역사적 이름에서 상충하는 유형을 분리 보존한다.
            active = [r for r in historical if r["photosynthesis_type"] != "unknown"]
            types = {r["photosynthesis_type"] for r in active}
            fully_classified = all(r["photosynthesis_type"] in types for r in historical)
            supported_modern_lumping = (all(r["photosynthesis_type"] in types or r["historical_s2_unknown"]
                                            for r in historical)
                                        and any(r["evidence_level"] in SPECIES_EVIDENCE for r in active))
            if len(types) == 1 and (fully_classified or supported_modern_lumping):
                trait = next(iter(types))
                level = min((r["evidence_level"] for r in active), key=PRIORITY.get)
                reason = "" if fully_classified else "modern WCVP taxon has a separately supported historical name; S2 name stays unresolved"
            else:
                trait = "conflict" if len(types) > 1 else "unknown"
                level = "unresolved"
                reason = "current species includes conflicting or unresolved historical names" if active else "unresolved historical evidence"
            proof = sorted({r["evidence_sources"] for r in historical if r["evidence_sources"]})
        else:
            trait, level, proof, reason = classify(evidence_id.get(ident, ()), [], "")
        classification.append({"wcvp_id": ident, "accepted_name": accepted, "historical_membership": bool(historical),
                               "historical_ids": "|".join(r["historical_id"] for r in historical),
                               "historical_names": "|".join(r["historical_name"] for r in historical),
                               "photosynthesis_type": trait, "evidence_level": level, "evidence_sources": "|".join(proof),
                               "classification_reason": reason})
    emit(output, "osborne_population_master", master)
    emit(output, "population_master", master)
    emit(output, "current_poaceae_population", classification)
    emit(output, "photosynthesis_classification_master", classification)
    emit(output, "taxonomy_matching_audit", taxonomy_audit)
    emit(output, "species_evidence_matching_audit", evidence_audit)
    emit(output, "unresolved_species", [r for r in master if not r["wcvp_id"] or r["photosynthesis_type"] == "unknown"])
    emit(output, "conflicting_photosynthesis_types", [r for r in classification if r["photosynthesis_type"] == "conflict"])
    supplemental_gaps = []
    for table in (2, 4):
        for row in supplements[table]:
            historical_name = key(row["historical_name"])
            identification, _, _ = names.match(row["historical_name"], row["authority"])
            if historical_name not in qualified:
                supplemental_gaps.append({**row, "wcvp_id": identification,
                                          "mapped_historical_species": bool(identification and by_id[identification])})
    emit(output, "supplemental_historical_name_review", supplemental_gaps)
    counts.update({"historical_rows": len(master), "current_poaceae_wcvp_accepted": len(classification),
                   "linked_unique_wcvp_species": sum(r["historical_membership"] for r in classification),
                   "wcvp_linked_historical_names": sum(bool(r["wcvp_id"]) for r in master)})
    summary = {"counts": dict(counts), "historical_match_status": dict(Counter(r["match_status"] for r in master)),
               "historical_traits": dict(Counter(r["photosynthesis_type"] for r in master)),
               "wcvp_linked_historical_traits": dict(Counter(r["photosynthesis_type"] for r in classification
                                                            if r["historical_membership"])),
               "prior_mapping": dict(Counter(r["mapping"] for r in old_audit)),
               "prior_linked_wcvp_species": len(old),
               "prior_type_counts": dict(Counter(r["photosynthesis_type"] for r in old
                                                 if r["status"] == "eligible_provisional")),
               "supplemental_historical_name_review_rows": len(supplemental_gaps),
               "normalized_unique_names": {
                   "S1_species": len(isotopes), "S1_sampled_taxa": len({r["sampled_taxon"] for r in supplements[1]}),
                   "S2_species": len({r["historical_name"] for r in supplements[2]}),
                   "S3_genera": len(genera), "S4_species": len({r["historical_name"] for r in supplements[4]})}}
    save_json(output / "population_summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    population(args.source, args.output)

