"""Exercise the CLI's output contract on a temporary, small Poiseuille case."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def run_case(executable, case):
    return subprocess.run([executable, str(case)], capture_output=True, text=True, timeout=30)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def main():
    executable, template = sys.argv[1:]
    with tempfile.TemporaryDirectory() as temporary:
        case = Path(temporary)
        for directory in ("0", "system"):
            shutil.copytree(Path(template) / directory, case / directory)
        mesh = case / "system/meshDict"
        mesh.write_text(mesh.read_text().replace("size 0.1;", "size 0.5;"))
        control = case / "system/controlDict"
        control.write_text(control.read_text().replace("liveConvergence true;", "liveConvergence false;")
                           + "\ninitialization { type zero; }\n")

        results = case / "results"
        results.mkdir()
        legacy = results / "solution.vtu"
        legacy.write_text("historical data\n")

        first = run_case(executable, case)
        require(first.returncode == 0, first.stderr)
        latest = results / "latest"
        original = latest.resolve(strict=True)
        solution = (original / "solution.vtu").read_bytes()
        require((original / "convergence.csv").is_file(), "Missing run history.")

        # Incompatible normal velocity is rejected inside SIMPLE after a run
        # directory and its live CSV have been created.
        u = case / "0/u"
        valid_u = u.read_text()
        u.write_text(valid_u.replace("type zeroGradient;", "type fixedValue; value uniform 0;", 1))
        failure = run_case(executable, case)
        require(failure.returncode != 0 and "FixedPressure" in failure.stderr, failure.stderr)
        require(latest.resolve(strict=True) == original, "A failed run changed latest.")
        require(len(list((results / "runs").iterdir())) == 2, "Failed run diagnostics were lost.")

        u.write_text(valid_u)
        with ThreadPoolExecutor(max_workers=2) as pool:
            successes = list(pool.map(lambda _: run_case(executable, case), range(2)))
        require(all(p.returncode == 0 for p in successes), "\n".join(p.stderr for p in successes))
        runs = list((results / "runs").iterdir())
        require(len(runs) == 4, "Concurrent runs shared output directories.")
        complete = {run for run in runs if (run / "solution.vtu").is_file()}
        require(len(complete) == 3 and latest.resolve(strict=True) in complete - {original},
                "Latest does not resolve to a newly completed run.")
        require((original / "solution.vtu").read_bytes() == solution, "Previous successful output changed.")
        require(legacy.read_text() == "historical data\n", "Legacy output was replaced.")


if __name__ == "__main__":
    main()
