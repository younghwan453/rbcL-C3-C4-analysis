"""종 계보, 인정명 및 검증된 동의어로 기존 스냅샷의 미확보 종을 일괄 조회한다."""

import argparse
from collections import defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path

from week14_match import key
from week14_ncbi import EntrezClient, FAMILY, GENE, PLASTOME, atomic_write, save_json
from week14_osborne_population import Names
from week14_osborne_sources import emit
from week14_screen import rows


def identify(record, names, lineage):
    original = record["record_organism"]
    direct = names.aliases.get(key(original), set())
    parent = lineage.get(record["record_taxonomy_id"], {})
    ancestor = names.aliases.get(key(parent.get("species_name", "")), set())
    if len(ancestor) == 1:
        if direct and not (direct & ancestor):
            return "", "species_ancestor_conflicts_with_source"
        return next(iter(ancestor)), "ncbi_species_ancestor"
    if len(direct) == 1 and (not ancestor or direct <= ancestor):
        return next(iter(direct)), "exact_source_name"
    return "", "ambiguous_or_unmatched_source"



def screen_downloads(client, ids, destination):
    """거대 핵 염색체 등 rbcL/색소체 후보가 아닌 All Fields 결과를 구분한다."""
    screened = {}
    for offset in range(0, len(ids), 150):
        batch = ids[offset:offset + 150]
        digest = sha256(",".join(batch).encode()).hexdigest()[:20]
        checkpoint = destination / "summary" / f"{digest}.json"
        if not checkpoint.is_file():
            def parse(raw):
                result = json.loads(raw)["result"]
                return {result[i]["accessionversion"]: {
                    "title": result[i]["title"], "length": int(result[i]["slen"])
                } for i in result["uids"] if "error" not in result[i]}
            save_json(checkpoint, client.request("esummary", parse, id=",".join(batch), retmode="json"))
        screened.update(json.loads(checkpoint.read_bytes()))
    return screened


def fetch_batches(client, destination, ids):
    failures = []
    for offset in range(0, len(ids), 50):
        path = destination / "genbank" / f"{offset:07d}.gb.gz"
        if path.is_file():
            continue
        batch = ids[offset:offset + 50]
        try:
            raw = client.genbank(batch)
        except RuntimeError:
            try:
                raw = b"\n".join(client.genbank(batch[i:i + 10]) for i in range(0, len(batch), 10))
            except RuntimeError as error:
                failures.append({"batch": offset, "ids": batch, "reason": str(error)})
                continue
        atomic_write(path, gzip.compress(raw))
        print(f"Targeted GenBank accessions: {min(offset + 50, len(ids))}/{len(ids)}", flush=True)
    save_json(destination / "download_failures.json", failures)


def target_search(client, source, output, prior, additional, destination):
    names = Names(source / "wcvp_v16.zip")
    parents = json.loads((additional / "taxonomy_lineage.json").read_bytes())
    old = rows(output / "cache_records.csv")
    supplemental = rows(output / "supplemental_cache_records.csv")
    taxids, available = defaultdict(set), set()
    prior_snapshot = json.loads((prior / "snapshot.json").read_bytes())
    known = {acc for block in prior_snapshot["results"].values() for acc in block["idlist"]}
    known.update(json.loads((additional / "snapshot.json").read_bytes())["new_accessions"])
    for row in old + supplemental:
        ident, _ = identify(row, names, parents)
        if not ident:
            continue
        parent = parents.get(row["record_taxonomy_id"])
        if parent:
            taxids[ident].add(parent["species_taxid"])
        if row["status"] == "validated" and int(row["source_quality"]) < 4:
            available.add(ident)
    targets = []
    for row in rows(output / "photosynthesis_classification_master.csv"):
        ident = row["wcvp_id"]
        if ident in available or row["historical_membership"] != "True":
            continue
        accepted = row["accepted_name"]
        historical = row["historical_names"].split("|")
        # 탐색식은 인정명과 보존된 역사적 이름 및 고유한 WCVP 동의어를 사용한다.
        names_for_query = {accepted, *historical}
        names_for_query.update(n for n in names.names_by_id[ident]
                               if names.aliases[key(n)] == {ident})
        terms = [f'txid{x}[Organism:exp]' for x in sorted(taxids[ident])]
        terms += [f'"{n}"[Organism]' for n in sorted(names_for_query) if n and '"' not in n]
        targets.append((ident, terms))
    targeted, pending, term_count = [], [], 0
    for ident, terms in targets:
        if pending and term_count + len(terms) > 90:
            targeted.append(pending)
            pending, term_count = [], 0
        pending.append((ident, terms))
        term_count += len(terms)
    if pending:
        targeted.append(pending)
    print(f"Targeted species: {len(targets)} in {len(targeted)} query groups", flush=True)
    new, track = set(), []
    for index, group in enumerate(targeted, 1):
        combined = " OR ".join(term for _, terms in group for term in terms)
        query = f"{FAMILY} AND ({combined}) AND ({GENE} OR rbcL[All Fields] OR ({PLASTOME}))"
        digest = sha256(query.encode()).hexdigest()[:20]
        checkpoint = destination / "search" / f"{digest}.json"
        if checkpoint.is_file():
            result = json.loads(checkpoint.read_bytes())
        else:
            result = {"query": query, "members": [ident for ident, _ in group]}
            try:
                found = client.search(query, history=True)
                count = int(found["count"])
                ids = [acc for offset in range(0, count, 5000)
                       for acc in client.accessions(found, offset, min(5000, count - offset))]
                if len(set(ids)) != count:
                    raise ValueError("Unexpected duplicate records")
                result.update(search_status="completed", ids=ids, count=count,
                              warnings=found.get("warninglist", {}), translation=found["querytranslation"])
                save_json(checkpoint, result)
            except RuntimeError as error:
                result.update(search_status="search_failed", ids=[], count=0, error=str(error))
        for ident, terms in group:
            track.append({"wcvp_id": ident, "query_group": digest, "query_terms": " OR ".join(terms),
                          "search_status": result["search_status"], "batch_hits": result["count"],
                          "batch_warnings": json.dumps(result.get("warnings", {}), ensure_ascii=False),
                          "error": result.get("error", "")})
        new.update(set(result["ids"]) - known)
        if index % 20 == 0:
            print(f"Target query groups {index}/{len(targeted)}, {len(new)} new hits", flush=True)
    emit(output, "targeted_species_search", track)
    metadata = screen_downloads(client, sorted(new), destination)
    reviews = []
    for acc in sorted(new):
        item = metadata.get(acc, {"title": "", "length": 0})
        title = item["title"].casefold()
        plastid = any(word in title for word in ("chloroplast", "plastome", "plastid"))
        chromosome = "chromosome" in title or "whole genome shotgun" in title
        if item["length"] > 500_000 and chromosome and not plastid:
            reviews.append({"accession": acc, **item, "disposition": "excluded_large_nuclear_record"})
    emit(output, "targeted_prefetch_exclusions", reviews, ("accession", "title", "length", "disposition"))
    ids = sorted(new - {r["accession"] for r in reviews})
    save_json(destination / "snapshot.json", {"new_accessions": ids, "all_new_search_hits": len(new),
                                              "prefetch_excluded": len(reviews), "targeted_species": len(targets),
                                              "query_groups": len(targeted)})
    fetch_batches(client, destination, ids)
    print(f"Target search ended with {len(ids)} new accession.versions selected for EFetch", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for label in ("source", "output", "prior", "additional", "destination"):
        parser.add_argument(label, type=Path)
    args = parser.parse_args()
    target_search(EntrezClient(), **vars(args))

