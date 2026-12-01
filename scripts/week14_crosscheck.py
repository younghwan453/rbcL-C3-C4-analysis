"""독립된 공개 보충표로 역사적 분류 일치 여부를 확인하는 대조표를 만든다."""

import argparse
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from week12_collect import write_csv
from week14_match import wcvp_index
from week14_screen import rows, source_identity


WORD = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
FIELDS = ("published_name", "published_subfamily", "published_type", "wcvp_id",
          "accepted_name", "archive_type", "archive_status", "comparison")


def published_classifications(path):
    with ZipFile(path) as doc:
        tree = ElementTree.fromstring(doc.read("word/document.xml"))
    for table in tree.iter(WORD + "tbl"):
        data = [["".join(element.text or "" for element in cell.iter(WORD + "t")).strip()
                 for cell in row.findall(WORD + "tc")] for row in table.findall(WORD + "tr")]
        if data and data[0][:3] == ["Subfamily", "Species", "C3/C4"]:
            entries = data[1:]
            if len(entries) != 135 or len({row[1] for row in entries}) != len(entries):
                raise ValueError("Unexpected count or duplicate species in Supplementary Table S1")
            for row in entries:
                if not all(row[:3]) or row[2] not in {"C3", "C4"}:
                    raise ValueError(f"Unexpected published classification row: {row}")
                yield row[:3]
            return
    raise ValueError("Supplementary Table S1 header did not match")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("supplement", type=Path)
    cli.add_argument("wcvp", type=Path)
    cli.add_argument("archive_types", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    accepted, aliases, _ = wcvp_index(args.wcvp)
    archive = {row["wcvp_id"]: row for row in rows(args.archive_types)}
    results = []
    for subfamily, name, trait in published_classifications(args.supplement):
        ident, match = source_identity(name, aliases)
        historical = archive.get(ident, {})
        archive_type = historical.get("photosynthesis_type", "")
        archive_status = historical.get("status", "")
        if not ident:
            status = match
        elif archive_status != "eligible_provisional":
            status = "archive_label_unavailable"
        else:
            status = "agree" if trait == archive_type else "disagree"
        results.append(dict(zip(FIELDS, (name, subfamily, trait, ident, accepted.get(ident, ""),
                                         archive_type, archive_status, status))))
    write_csv(args.output, FIELDS, results)
    print(dict(Counter(row["comparison"] for row in results)))


if __name__ == "__main__":
    main()
