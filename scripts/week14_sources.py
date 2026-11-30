"""공식 원본을 저장하고 보충표 및 WCVP 스키마를 점검한다."""

import argparse
from datetime import datetime, timezone
import hashlib
import io
from pathlib import Path
import shutil
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from zipfile import ZipFile

from week14_ncbi import ROOT, save_json


WILEY = "https://nph.onlinelibrary.wiley.com/action/downloadSupplement?"
WCVP = "https://kew.iro.bl.uk/bitstreams/1ca7f4eb-3ae6-41b7-98ae-af55457af489/download"
FILENAMES = ("nph12942-sup-0001-MethodsS1.doc", "nph12942-sup-0002-NotesS1.docx",
             "nph12942-sup-0003-TableS1.doc", "nph12942-sup-0004-TableS2.xls",
             "nph12942-sup-0005-TableS3.xls", "nph12942-sup-0006-TableS4.xls")
SOURCES = {name: WILEY + urlencode({"doi": "10.1111/nph.12942", "file": name})
           for name in FILENAMES}
SOURCES["wcvp_v16.zip"] = WCVP


def download(url, path):
    tmp = path.with_suffix(path.suffix + ".part")
    for attempt in range(3):
        try:
            request = Request(url, headers={"User-Agent": "rbcL-Poaceae-Week14/1.0"})
            with urlopen(request, timeout=60) as response, tmp.open("wb") as file:
                shutil.copyfileobj(response, file)
            with tmp.open("rb") as file:
                signature = file.read(8)
            expected = b"PK\x03\x04" if path.suffix in {".zip", ".docx"} else bytes.fromhex("d0cf11e0a1b11ae1")
            if not signature.startswith(expected):
                raise ValueError("unexpected file signature")
            if path.suffix == ".zip":
                with ZipFile(tmp) as archive:
                    if archive.testzip() is not None:
                        raise ValueError("ZIP integrity check failed")
            tmp.replace(path)
            return
        except (OSError, ValueError) as error:
            tmp.unlink(missing_ok=True)
            denied = isinstance(error, HTTPError) and error.code < 500 and error.code != 429
            blocked = isinstance(error, URLError) and getattr(error.reason, "winerror", None) == 10013
            if denied or blocked or attempt == 2:
                raise
            time.sleep(2 ** attempt)


def inspect(path):
    if path.suffix == ".xls":
        import xlrd
        workbook = xlrd.open_workbook(path)
        for sheet in workbook.sheets():
            print(f"{sheet.name} ({sheet.nrows} x {sheet.ncols})")
            for index in range(min(12, sheet.nrows)):
                print(index + 1, sheet.row_values(index))
    elif path.suffix == ".zip":
        with ZipFile(path) as archive:
            for member in archive.infolist():
                print(member.filename, member.file_size)
                if Path(member.filename).name.casefold() == "wcvp_names.csv":
                    with archive.open(member) as raw:
                        print(io.TextIOWrapper(raw, encoding="utf-8-sig").readline().rstrip())


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("download", "inspect"))
    cli.add_argument("--output", type=Path, default=ROOT / "week14" / "cache" / "sources")
    cli.add_argument("files", nargs="*", type=Path)
    args = cli.parse_args()
    if args.mode == "inspect":
        for path in args.files:
            print(path.name)
            inspect(path)
        return
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name, url in SOURCES.items():
        path = args.output / name
        entry = {"source": url, "checked_utc": datetime.now(timezone.utc).isoformat()}
        try:
            if not path.exists():
                download(url, path)
            with path.open("rb") as file:
                entry.update(bytes=path.stat().st_size, sha256=hashlib.file_digest(file, "sha256").hexdigest())
        except HTTPError as error:
            entry["error"] = f"HTTP {error.code}"
        except URLError as error:
            entry["error"] = f"URLError ({type(error.reason).__name__}, WinError {getattr(error.reason, 'winerror', None)})"
        except (OSError, ValueError) as error:
            entry["error"] = type(error).__name__
        manifest[name] = entry
        save_json(args.output / "source_manifest.json", manifest)
        print(name, entry.get("error", entry.get("bytes")), flush=True)
    if any("error" in entry for entry in manifest.values()):
        cli.exit(1)


if __name__ == "__main__":
    main()
