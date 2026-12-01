"""저자 공개 Taxonome의 역사적 광합성 유형을 WCVP의 종 ID와 연결한다."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from week12_collect import ROOT, write_csv
from week14_match import evidence_index, key, wcvp_index


ARCHIVE_TYPES = {"C3": "C3", "C4": "C4", "C3-C4": "intermediate",
                 "C3-C4?": "unknown", "unknown": "unknown"}
AUDIT_FIELDS = ("line", "historical_name", "rank", "historical_type", "status_flag",
                "hybrid_flag", "mapping", "wcvp_id", "candidate_wcvp_ids")
MATCH_FIELDS = ("wcvp_id", "accepted_name", "archive_names", "archive_lines",
                "archive_types", "infraspecific_types", "photosynthesis_type",
                "evidence_level", "evidence_sources", "status")


def nameparts(entry):
    """Taxonome의 이름 JSON에서 속·종과 선택적 종하 항목을 읽는다."""
    parts = entry["nameparts"]
    if len(parts) not in (2, 3) or not all(isinstance(p, str) and p.strip() for p in parts[:2]):
        raise ValueError(f"Unexpected Taxonome name: {parts!r}")
    return parts


def aliases_for(entry, aliases):
    parts = nameparts(entry)
    if len(parts) != 2:
        return set()
    return aliases.get(key(" ".join(parts)), set())


def map_archive(path, aliases):
    """각 역사적 행의 매칭 상태와 검토 근거를 반환한다."""
    audit, species, infra = [], defaultdict(list), defaultdict(set)
    with path.open(encoding="utf-8-sig") as stream:
        for line_no, line in enumerate(stream, 1):
            row = json.loads(line)
            parts = nameparts(row["name"])
            info = row["info"]
            trait = ARCHIVE_TYPES[info["Photosynthetic type"]]
            main = key(" ".join(parts[:2]))
            primary = aliases.get(main, set())
            related = set(primary)
            # 종하 동의어를 종 이름으로 잘라서 서로 다른 종을 연결하지 않는다.
            if len(parts) == 2:
                for alias in row.get("othernames", ()):
                    related.update(aliases_for(alias, aliases))
            ident = ""
            if info.get("Status") or info.get("Hybrid"):
                mapping = "flagged_historical_name"
            elif len(related) > 1:
                mapping = "ambiguous_wcvp"
            elif not related:
                mapping = "unmatched_wcvp"
            elif len(parts) == 3:
                ident = next(iter(related))
                infra[ident].add(trait)
                mapping = "infraspecific_only"
            elif not primary:
                mapping = "historical_synonym_only_review"
            else:
                ident = next(iter(primary))
                mapping = "species_match"
            display_name = " ".join(parts[:2])
            if len(parts) == 3:
                rank = parts[2]
                display_name += " " + (" ".join(rank) if isinstance(rank, list) else str(rank))
            mapped = {"line": line_no, "historical_name": display_name,
                      "rank": "species" if len(parts) == 2 else "infraspecific",
                      "historical_type": info["Photosynthetic type"], "status_flag": info.get("Status", ""),
                      "hybrid_flag": info.get("Hybrid", ""), "mapping": mapping, "wcvp_id": ident,
                      "candidate_wcvp_ids": "|".join(sorted(related))}
            audit.append(mapped)
            if mapping == "species_match":
                species[ident].append((mapped, trait))
    return audit, species, infra


def assign_types(accepted, archived, infra, reviewed):
    """분류 일치와 종별 근거를 점검하고 증거 유형이 불명확한 행을 표시한다."""
    for ident, entries in sorted(archived.items(), key=lambda item: (accepted[item[0]], item[0])):
        names = {row["historical_name"] for row, _ in entries}
        types = {trait for _, trait in entries}
        direct = reviewed.get(ident, ())
        direct_types = {row["type"] for row in direct}
        subspecies = infra.get(ident, set())
        status = "eligible_provisional"
        trait = next(iter(types)) if len(types) == 1 else "unknown"
        level = "archive_evidence_level_unknown"
        if len(types) != 1:
            status = "conflicting_archive_names"
        elif direct_types - {trait}:
            status = "conflicting_reviewed_evidence"
            trait = "variable" if "variable" in direct_types else "unknown"
        elif trait in {"C3", "C4"} and subspecies & ({"C3", "C4"} - {trait}):
            status = "conflicting_infraspecific_evidence"
            trait = "variable"
        elif trait not in {"C3", "C4"}:
            status = "non_binary_type"
        elif direct_types == {trait}:
            level = "reviewed_species_evidence"
        yield {"wcvp_id": ident, "accepted_name": accepted[ident],
               "archive_names": "|".join(sorted(names)),
               "archive_lines": "|".join(str(row["line"]) for row, _ in entries),
               "archive_types": "|".join(sorted(types)), "infraspecific_types": "|".join(sorted(subspecies)),
               "photosynthesis_type": trait, "evidence_level": level,
               "evidence_sources": "|".join(sorted({row["source"] for row in direct})), "status": status}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("taxonome", type=Path)
    cli.add_argument("wcvp", type=Path)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    accepted, aliases, _ = wcvp_index(args.wcvp)
    week = ROOT / "week14"
    reviewed, _, _ = evidence_index(
        [week / "osborne_table1_evidence.csv", week / "neurachne_review_evidence.csv"], aliases)
    audit, species, infra = map_archive(args.taxonome, aliases)
    matches = list(assign_types(accepted, species, infra, reviewed))
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "taxonome_archive_audit.csv", AUDIT_FIELDS, audit)
    write_csv(args.output / "taxonome_wcvp.csv", MATCH_FIELDS, matches)
    summary = {"archive_rows": len(audit), "archive_ranks": dict(Counter(row["rank"] for row in audit)),
               "archive_mapping": dict(Counter(row["mapping"] for row in audit)),
               "mapped_current_species": len(matches),
               "classification_status": dict(Counter(row["status"] for row in matches)),
               "provisional_group_counts": dict(Counter(row["photosynthesis_type"] for row in matches
                                                          if row["status"] == "eligible_provisional"))}
    text = json.dumps(summary, indent=2) + "\n"
    (args.output / "taxonome_summary.json").write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
