"""추가 Entrez 검색과 종 계보 확인을 중단 후 재실행할 수 있게 저장한다."""

from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
from xml.etree import ElementTree as ET

from week14_ncbi import EntrezClient, FAMILY, atomic_write, save_json
from week14_screen import rows


# 기존 완전성 표기가 없는 긴 색소체와 대체 제목 표기를 조사한다.
QUERIES = {
    "plastid_without_complete_label": (
        f"{FAMILY} AND (chloroplast[Title] OR plastome[Title] OR plastid[Title]) "
        "AND 50000:2147483647[SLEN] AND "
        'NOT ("complete genome"[Title] OR "complete sequence"[Title])'
    ),
    "alternate_rbcl": f'{FAMILY} AND ("ribulose bisphosphate carboxylase"[Title] OR rbcL[All Fields]) '
                      "AND 1000:50000[SLEN]",
}


def additional(client, baseline, output):
    prior = json.loads((baseline / "snapshot.json").read_bytes())
    seen = {acc for block in prior["results"].values() for acc in block["idlist"]}
    path = output / "snapshot.json"
    snapshot = json.loads(path.read_bytes()) if path.exists() else {
        "queries": QUERIES, "results": {}, "utc": datetime.now(timezone.utc).isoformat()
    }
    if snapshot["queries"] != QUERIES:
        raise ValueError("Supplemental query changed")
    for label, query in QUERIES.items():
        if label not in snapshot["results"]:
            first = client.search(query, history=True)
            count = int(first["count"])
            ids = [acc for offset in range(0, count, 5000)
                   for acc in client.accessions(first, offset, min(5000, count - offset))]
            if len(set(ids)) != count:
                raise ValueError(f"Duplicate accessions in {label}")
            snapshot["results"][label] = {"count": count, "idlist": ids,
                                          "querytranslation": first["querytranslation"],
                                          "warninglist": first.get("warninglist", {})}
            print(f"{label}: {count} hits, {len(set(ids) - seen)} outside original snapshot", flush=True)
            save_json(path, snapshot)
    new = sorted({acc for block in snapshot["results"].values() for acc in block["idlist"]} - seen)
    snapshot["new_accessions"] = new
    save_json(path, snapshot)
    for offset in range(0, len(new), 50):
        destination = output / "genbank" / f"{offset:07d}.gb.gz"
        if not destination.exists():
            atomic_write(destination, gzip.compress(client.genbank(new[offset:offset + 50])))
            print(f"Supplemental GenBank accessions: {min(offset + 50, len(new))}/{len(new)}", flush=True)


def parse_taxonomy(raw):
    result = {}
    for taxon in ET.fromstring(raw).findall("Taxon"):
        lineage = {node.findtext("Rank"): node for node in taxon.findall("LineageEx/Taxon")}
        if taxon.findtext("Rank") == "species":
            species = taxon
        else:
            species = lineage.get("species")
        if species is None or "Poaceae" not in {node.findtext("ScientificName") for node in lineage.values()}:
            continue
        entry = {"species_taxid": species.findtext("TaxId"), "species_name": species.findtext("ScientificName"),
                 "original_name": taxon.findtext("ScientificName"), "rank": taxon.findtext("Rank")}
        for ident in [taxon.findtext("TaxId"), *[e.text for e in taxon.findall("AkaTaxIds/TaxId")]]:
            result[ident] = entry
    return result


def taxonomy(client, audit_paths, output):
    ids = sorted({r["record_taxonomy_id"] for path in audit_paths for r in rows(path)
                  if r["record_taxonomy_id"].isdigit()}, key=int)
    mapping = {}
    for offset in range(0, len(ids), 150):
        batch = ids[offset:offset + 150]
        from hashlib import sha256
        token = sha256(",".join(batch).encode()).hexdigest()[:16]
        cached = output / "taxonomy" / f"{token}.json"
        if not cached.exists():
            parsed = client.request("efetch", parse_taxonomy, db="taxonomy", id=",".join(batch), retmode="xml")
            save_json(cached, parsed)
        mapping.update(json.loads(cached.read_bytes()))
    save_json(output / "taxonomy_lineage.json", mapping)
    print(f"NCBI taxonomy requested={len(ids)}, Poaceae species-ancestor mappings={len(set(ids) & mapping.keys())}",
          flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("search", "taxonomy"))
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--audit", type=Path, nargs="+")
    args = parser.parse_args()
    client = EntrezClient()
    if args.mode == "search":
        additional(client, args.baseline, args.output)
    else:
        taxonomy(client, args.audit or [args.baseline / "cds_audit.csv"], args.output)

