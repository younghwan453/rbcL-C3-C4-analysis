"""고정된 Git 입력의 깨끗한 사본에서 15주차 결과와 테스트를 재현한다."""

import argparse
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
INPUT_COMMIT = "095380a9f3826dbcb0f387756895ee1efbaff075"
FIGURE = Path("figures/provisional_gc_and_residues.png")
FILES = (
    FIGURE, *(Path("results") / (name + ".csv") for name in (
        "welch_tests", "site_fisher_tests", "within_genus_differences",
        "nuclear_sister_differences", "paired_sign_tests", "sensitivity_descriptives",
    )),
)


def execute(tree, *args):
    command = [sys.executable, "-X", "utf8", "-B", *args]
    process = subprocess.run(command, cwd=tree, capture_output=True, encoding="utf-8")
    if process.returncode:
        raise RuntimeError(f"Failed: {args}\n{process.stdout}\n{process.stderr}")
    return {"command": "python " + " ".join(args), "exit_code": process.returncode,
            "stdout": process.stdout.strip(), "stderr": process.stderr.strip()}


def compare(original, replay):
    data = original.read_bytes()
    replay_data = replay.read_bytes()
    if data != replay_data:
        raise ValueError(f"Different output: {original.name}")
    if original.suffix == ".png":
        with Image.open(replay) as figure:
            if figure.format != "PNG" or not all(abs(dpi - 300) < .1 for dpi in figure.info["dpi"]):
                raise ValueError("Expected a 300 dpi PNG")
            figure.verify()
    return {"path": original.relative_to(ROOT / "week15").as_posix(),
            "bytes": len(data), "sha256": sha256(data).hexdigest(), "byte_identical": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, default=ROOT / "week15/results/reproducibility.json")
    options = parser.parse_args()
    archive = subprocess.check_output(["git", "-c", f"safe.directory={ROOT.as_posix()}", "-C", str(ROOT),
                                       "archive", "--format=zip", INPUT_COMMIT])
    with TemporaryDirectory(prefix="rbcl-week15-") as directory:
        clean = Path(directory)
        with ZipFile(BytesIO(archive)) as zipped:
            zipped.extractall(clean)
        for path in (Path("scripts/week15_statistics.py"), Path("tests/test_week15_statistics.py")):
            shutil.copy2(ROOT / path, clean / path)
        for path in FILES:
            if (clean / "week15" / path).exists():
                raise ValueError(f"Fresh copy already has an output: {path}")

        stats_run = execute(clean, "scripts/week15_statistics.py")
        test_run = execute(clean, "-W", "ignore::DeprecationWarning", "-W",
                           "ignore::PendingDeprecationWarning", "-m", "unittest", "discover", "-s", "tests")
        comparisons = [compare(ROOT / "week15" / path, clean / "week15" / path) for path in FILES]

    libraries = ("biopython", "numpy", "pandas", "scipy", "statsmodels", "matplotlib")
    report = {"input_commit": INPUT_COMMIT, "platform": platform.system(), "python": platform.python_version(),
              "libraries": {name: version(name) for name in libraries},
              "fresh_results_were_absent": True, "original_input_files_used": "tracked week 12 and week 14 outputs",
              "executions": [stats_run, test_run], "comparisons": comparisons}
    text = json.dumps(report, indent=2) + "\n"
    options.write.write_text(text, encoding="utf-8")
    print(f"{len(comparisons)} files byte-identical and clean-copy tests passed")


if __name__ == "__main__":
    main()
