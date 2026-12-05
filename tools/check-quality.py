"""Verify CTest and clang-tidy coverage and syntax-check the project Python scripts."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def check_rpa(ctest: str, build: Path) -> None:
    listing = subprocess.check_output(
        [ctest, "--test-dir", str(build), "--show-only=json-v1"], text=True
    )
    required = {"rpa_nozzle", "rpa_nozzle_integration", "rpa_dxf_import"}
    enabled = {
        test["name"]
        for test in json.loads(listing)["tests"]
        if not any(
            prop["name"] == "DISABLED" and prop["value"]
            for prop in test.get("properties", [])
        )
    }
    if missing := required - enabled:
        raise SystemExit("Required RPA tests missing or disabled: " + ", ".join(sorted(missing)))
    print("Required RPA tests registered and enabled: " + ", ".join(sorted(required)))


def check_python() -> None:
    files = sorted(path for directory in ("tests", "tools", "verification")
                   for path in (ROOT / directory).rglob("*.py"))
    for path in files:
        compile(path.read_bytes(), str(path.relative_to(ROOT)), "exec")
    print(f"Checked syntax of {len(files)} Python files")


def check_tidy(executable: str, build: Path, jobs: int) -> None:
    directories = ("src", "tests", "verification")
    files = sorted(path for directory in directories
                   for path in (ROOT / directory).rglob("*.cpp"))
    database = json.loads((build / "compile_commands.json").read_text())
    compiled = {(Path(entry["directory"]) / entry["file"]).resolve() for entry in database}
    if missing := set(files) - compiled:
        raise SystemExit("C++ files missing in the compilation database:\n" +
                         "\n".join(str(path.relative_to(ROOT)) for path in sorted(missing)))

    flags = [executable, "-p", str(build),
             f"--header-filter=^{re.escape(str(ROOT))}/(include|src|tests|verification)/",
             "--warnings-as-errors=*"]

    def analyze(path: Path) -> subprocess.CompletedProcess:
        return subprocess.run(flags + [str(path)], cwd=ROOT, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)

    print(f"Running clang-tidy on all {len(files)} C++ translation units", flush=True)
    failures = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for path, result in zip(files, pool.map(analyze, files), strict=True):
            failures += result.returncode != 0
            if result.stdout:
                print(f"--- {path.relative_to(ROOT)} ---\n{result.stdout}", end="", flush=True)
    print(f"clang-tidy completed for {len(files)} units, {failures} failed")
    if failures:
        raise SystemExit(1)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("python")
    rpa = commands.add_parser("rpa")
    rpa.add_argument("ctest")
    rpa.add_argument("build", type=Path)
    tidy = commands.add_parser("tidy")
    tidy.add_argument("executable")
    tidy.add_argument("build", type=Path)
    tidy.add_argument("jobs", type=int)
    args = parser.parse_args()

    if args.command == "rpa":
        check_rpa(args.ctest, args.build)
    elif args.command == "tidy":
        if args.jobs < 1:
            parser.error("jobs must be positive")
        check_tidy(args.executable, args.build, args.jobs)
    else:
        check_python()


if __name__ == "__main__":
    main()
