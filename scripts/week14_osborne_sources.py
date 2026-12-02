"""Osborne 보충자료를 읽기 전용으로 검사하고 출처를 보존한다."""

import argparse
from collections import Counter, defaultdict
import hashlib
from pathlib import Path
import re
import struct
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import olefile
import xlrd

from week12_collect import write_csv


DOI = "https://doi.org/10.1111/nph.12942"
FILES = {1: ("methodsS1", "doc"), 2: ("notesS1", "docx"), 3: ("tableS1", "doc"),
         4: ("tableS2", "xls"), 5: ("tableS3", "xls"), 6: ("tableS4", "xls")}
XLS = {
    2: ("Sheet1", 4, ("Accepted name", "Author", "Country", "Synonyms", "Author for Synonym"),
        ("historical_name", "authority", "country", "synonym", "synonym_authority")),
    3: ("Table S1", 8, ("Genus Authority", "Photosynthetic types", "Species sampled", "References", "Notes"),
        ("genus_authority", "raw_type", "species_sampled", "reference", "notes")),
    4: ("Table S2", 4, ("Species", "Authority", "Pathway", "k=Kranz n=non-Kranz", "δ13C value",
                       "Other evidence", "Reference"),
        ("historical_name", "authority", "raw_type", "kranz", "delta13c", "other_evidence", "reference")),
}
OUTPUTS = {1: "isotope_evidence", 2: "unknown_species", 3: "genus_types", 4: "species_types"}


def emit(output, name, records, fields=()):
    header = dict.fromkeys([*fields, *(k for row in records for k in row)])
    write_csv(output / (name + ".csv"), tuple(header), records)


def doc_text(path):
    # MS-DOC의 FIB와 CLX piece table에서 본문만 읽는다. 매크로와 링크를 실행하지 않는다.
    with olefile.OleFileIO(path) as ole:
        doc = ole.openstream("WordDocument").read()
        if struct.unpack_from("<HH", doc) != (0xA5EC, 0xC1) or doc[11] & 0x81:
            raise ValueError(f"Unsupported or encrypted Word binary: {path.name}")
        table = ole.openstream("1Table" if doc[11] & 2 else "0Table").read()
    start, length = struct.unpack_from("<II", doc, 0x1A2)
    block = table[start:start + length]
    while block[0] == 1:
        block = block[3 + struct.unpack_from("<H", block, 1)[0]:]
    size = struct.unpack_from("<I", block, 1)[0]
    if block[0] != 2 or size < 4 or (size - 4) % 12 or len(block) != size + 5:
        raise ValueError(f"Invalid Word piece table: {path.name}")
    count = (size - 4) // 12
    positions = struct.unpack_from(f"<{count + 1}I", block, 5)
    segments = []
    for i in range(count):
        offset = struct.unpack_from("<I", block, 5 + 4 * (count + 1) + 8 * i + 2)[0]
        length = positions[i + 1] - positions[i]
        compressed = bool(offset & 0x40000000)
        offset = (offset & 0x3FFFFFFF) // (2 if compressed else 1)
        length *= 1 if compressed else 2
        part = doc[offset:offset + length]
        if len(part) != length:
            raise ValueError(f"Truncated Word piece: {path.name}")
        segments.append(part.decode("cp1252" if compressed else "utf-16le"))
    return "".join(segments)


def docx_paragraphs(path):
    with ZipFile(path) as archive:
        root = ET.fromstring(archive.read("word/document.xml"))
    ns = {"w": root.tag[1:].split("}")[0]}
    return ["".join(node.text or "" for node in para.findall(".//w:t", ns))
            for para in root.findall(".//w:p", ns)]


def isotope_hint(values):
    types = {"C3" if -31 <= v <= -22 else "C4" if -15 <= v <= -10 else "unknown" for v in values}
    return next(iter(types)) if len(types) == 1 else "unknown"


def table_s1(path, text):
    records, audit = [], []
    genus = ""
    for row, chunk in enumerate(text.split("\x07\x07"), 1):
        line = " ".join(chunk.split())
        match = re.match(r"^(\d+)\.\s+([A-Z])\.\s+([a-z][a-z0-9-]*)(.*?)\s*:\s*(.+)$", line)
        alternate = re.match(r"^(59)\.\s+(P)\.\s+(nomnov1)\s+\((Walwhalleya)\.\s+(pungens)\s+([^)]*)\)\s+(.+)$", line)
        if alternate:
            ordinal, initial, epithet, alt_genus, alt_epithet, authority, evidence = alternate.groups()
        if not match and not alternate:
            tail = chunk.split("\r")[-1].strip()
            if re.fullmatch("[A-Z][a-z]+", tail):
                genus = tail
                audit.append({"table": "S1", "document_row": row, "disposition": "genus_heading", "detail": genus})
            elif line:
                audit.append({"table": "S1", "document_row": row, "disposition": "non_data_or_review",
                              "detail": line if len(line) < 130 else line[:130]})
            continue
        if match:
            ordinal, initial, epithet, authority, evidence = match.groups()
        if not genus.startswith(initial):
            raise ValueError(f"Word row {row} has no matching genus heading")
        name = f"{alt_genus} {alt_epithet}" if alternate else f"{genus} {epithet}"
        rank = re.search(r"\b(subsp\.|ssp\.|var\.|f\.)\s+([a-z-]+)", authority)
        taxon = name + (" " + rank.group() if rank else "")
        # 각 표본과 반복 측정값을 보존한다.
        vouchers = re.findall(r"\(([A-Z]{1,6}),?\s+((?:[-−]\d+(?:\.\d+)?\s*,?\s*)+)\)", evidence)
        vals = [float(v.replace("−", "-")) for _, nums in vouchers for v in re.findall(r"[-−]\d+(?:\.\d+)?", nums)]
        records.append({"source_file": path.name, "worksheet": "", "excel_row": "", "document_row": row,
                        "entry_number": ordinal, "historical_name": name, "sampled_taxon": taxon, "raw_taxon": line.split(":")[0],
                        "authority_and_rank_raw": authority.strip(), "specimen_evidence_raw": evidence,
                        "voucher_measurements": "|".join(f"{herb}:{numbers.strip()}" for herb, numbers in vouchers),
                        "delta13c_values": "|".join(str(v) for v in vals), "isotope_hint": isotope_hint(vals),
                        "evidence_level": "species_direct_measurement" if vals else "unresolved"})
        audit.append({"table": "S1", "document_row": row, "disposition": "parsed" if vals else "measurement_review",
                      "detail": taxon})
    return records, audit


def workbook_table(path, table):
    sheet, header_row, expected, columns = XLS[table]
    book = xlrd.open_workbook(path, formatting_info=True)
    ws = book.sheet_by_name(sheet)
    if tuple(ws.row_values(header_row - 1)) != expected:
        raise ValueError(f"Unexpected header at {path.name}:{sheet}:{header_row}")
    records, audit = [], []
    previous = ""
    for i in range(ws.nrows):
        # 원본 순번과 구조를 남기며 제목과 빈 행을 건너뛴다.
        values = [v.strip() if isinstance(v, str) else v for v in ws.row_values(i)]
        item = {"source_file": path.name, "worksheet": sheet, "excel_row": i + 1}
        action = "preamble_or_header" if i < header_row else "empty"
        if i >= header_row and any(v != "" for v in values):
            row = {**item, **dict(zip(columns, values))}
            if table == 2:
                if row["historical_name"]:
                    previous = row["historical_name"]
                elif not (previous and row["synonym"]):
                    raise ValueError(f"Unknown S2 continuation at row {i + 1}")
                row.update(historical_name=previous, continuation=not bool(values[0]),
                           normalized_type="unknown", evidence_level="unresolved")
                action = "synonym_continuation" if row["continuation"] else "parsed"
            if table == 3:
                genus, _, authority = row["genus_authority"].partition(" ")
                if not re.fullmatch("[A-Z][A-Za-z-]+", genus):
                    raise ValueError(f"Unknown S3 genus at row {i + 1}: {genus}")
                raw = row["raw_type"]
                row.update(genus=genus, authority=authority,
                           normalized_type=raw if raw in {"C3", "C4", "unknown"} else "mixed")
                action = "parsed"
            if table == 4:
                raw = row["raw_type"]
                if raw not in {"C3", "C4", "unknown", "C3-C4?"}:
                    raise ValueError(f"Unknown S4 type at row {i + 1}: {raw}")
                if raw not in {"C3", "C4"}:
                    level = "unresolved"
                elif "infer" in row["other_evidence"].lower():
                    level = "species_taxonomic_inference"
                elif "this study" in row["reference"].lower() and row["delta13c"] != "":
                    level = "species_direct_measurement"
                elif row["kranz"] or row["delta13c"] != "" or row["other_evidence"]:
                    level = "species_literature"
                else:
                    level = "unresolved"
                row.update(normalized_type=raw if raw != "C3-C4?" else "unknown", evidence_level=level)
                action = "parsed"
            records.append(row)
        audit.append({**item, "table": f"S{table}", "disposition": action})
    return records, audit, {"worksheet": sheet, "rows": ws.nrows, "columns": ws.ncols,
                            "merged_ranges": len(ws.merged_cells), "parsed_rows": len(records)}


def normalize(source, output):
    inventory, audit, references, tables = [], [], [], {}
    output.mkdir(parents=True, exist_ok=True)
    for number, (label, extension) in FILES.items():
        path, = [p for p in source.glob(f"nph12942-sup-{number:04d}-*") if p.suffix.lower() == "." + extension]
        raw = path.read_bytes()
        item = {"source_file": path.name, "source": DOI, "acquisition": "user_supplied_local",
                "label": label, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
        if extension == "xls":
            table = number - 2
            records, log, shape = workbook_table(path, table)
            audit.extend(log)
            tables[table] = records
            item.update(actual_format="OLE/BIFF Excel workbook", **shape)
        elif extension == "doc":
            doc = doc_text(path)
            item["actual_format"] = "OLE Word binary"
            if number == 3:
                tables[1], log = table_s1(path, doc)
                audit.extend({**r, "source_file": path.name} for r in log)
                item["parsed_rows"] = len(tables[1])
            else:
                entries = doc.split("\r")
        else:
            entries = docx_paragraphs(path)
            item["actual_format"] = "OOXML Word package"
        if number in {1, 2}:
            references.extend({"source_file": path.name, "document_row": i, "reference_or_context": value}
                              for i, raw_value in enumerate(entries, 1)
                              if (value := " ".join(re.sub(r"[\x00-\x1f]", " ", raw_value).split())))
        inventory.append(item)
    notes_index = defaultdict(list)
    for ref in references:
        if "notess1" not in ref["source_file"].lower():
            continue
        citation = re.match(r"^([\w-]+).*?\b((?:18|19|20)\d\d)\b", ref["reference_or_context"])
        if citation:
            notes_index[(citation[1].casefold(), citation[2])].append(ref["document_row"])
    isotope_rows = defaultdict(list)
    for ref in tables[1]:
        isotope_rows[ref["historical_name"]].append(str(ref["document_row"]))
    for table, records in tables.items():
        if table in (3, 4):
            for row in records:
                cited = re.findall(r"([\w-]+)[^;()]*?\(((?:18|19|20)\d\d)", row["reference"])
                linked_notes = sorted({i for name, year in cited for i in notes_index[name.casefold(), year]})
                row["notes_s1_candidate_document_rows"] = "|".join(map(str, linked_notes))
                samples = {row["historical_name"]} if table == 4 else set(re.findall(
                    r"\b[A-Z][a-z]+ [a-z][a-z-]+\b", row["species_sampled"]))
                row["table_s1_exact_name_document_rows"] = "|".join(
                    i for taxon in sorted(samples) for i in isotope_rows[taxon])
        emit(output, f"osborne_table_s{table}_{OUTPUTS[table]}", records)
        counts = Counter(r.get("normalized_type", r.get("isotope_hint")) for r in records)
        for row in records:
            if row.get("reference"):
                references.append({k: row[k] for k in ("source_file", "worksheet", "excel_row")} |
                                  {"reference_or_context": row["reference"],
                                   "taxon": row.get("historical_name", row.get("genus", ""))})
        print(f"S{table}: {len(records)} rows, {dict(counts)}")
    emit(output, "osborne_evidence_references", references)
    emit(output, "osborne_source_inventory", inventory)
    emit(output, "osborne_parse_audit", audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    normalize(args.source, args.output)

