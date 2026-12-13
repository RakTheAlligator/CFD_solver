# Quality tooling

The [CI workflow](../.github/workflows/ci.yml) and local checks invoke the same
scripts from the repository. The installer targets Ubuntu 24.04 and 26.04 on
x86-64. System prerequisites are GNU C++, the Eigen and Gmsh development
packages, and standard archive utilities. The Ubuntu package names are
`g++ libeigen3-dev libgmsh-dev wget unzip zstd`.

From the repository root:

```bash
bash tools/install-quality-tools.sh
bash tools/check-format.sh
bash tools/quality.sh python
bash tools/quality.sh tidy
bash tools/quality.sh test-debug
bash tools/quality.sh test-release
bash tools/quality.sh sanitize-gcc
bash tools/quality.sh sanitize
```

`tools/install-quality-tools.sh build` installs the subset needed for the GCC
test jobs. The full installation downloads about 1.4 GB of archives and
extracts only the LLVM tools and resources used here. Archives, tools, the
Python virtual environment and build trees stay in the Git-ignored
`.quality-tools/` directory. The installer checks official archive digests
before extraction. Its CPython launcher supplies the library directory to
Python processes so the GitHub-hosted binaries can run from the project.

- `check-format.sh` checks all C++ headers and sources under `include/`,
  `src/`, `tests/` and `verification/` using `.clang-format`. Use
  `bash tools/quality.sh format-fix` to apply the same formatter.
- `tidy` requires a compile command for every translation unit under
  `src/`, `tests/` and `verification/`. It analyzes project headers included
  by those units. It enforces the blocking rules in `.clang-tidy` and reports
  advisory findings in the same pass. See [Static analysis](StaticAnalysis.md)
  for the rule selection and how to review findings.
- `python` checks the syntax of every Python script under `tests/`,
  `tools/` and `verification/`. CTest executes the existing Python regression
  scripts under the pinned interpreter, including the DXF tests.
- The GCC Debug, Release and sanitizer jobs use C++20 with the system
  compiler, Eigen and Gmsh. The additional sanitizer job uses the pinned
  Clang, compiler-rt (ASan and UBSan) and LLVM symbolizer. Leak detection
  remains off in the two sanitizer jobs.
  All four builds compile the optional verification drivers and run the
  standard CTest suite, which checks that the required RPA tests are registered.
  The standalone studies and the extended RPA parameter matrix require
  separate invocations.

`QUALITY_JOBS` controls parallel compilation and clang-tidy processes, with a
default of two. Use `bash tools/quality.sh test-debug` or
`bash tools/quality.sh tidy` to generate the GCC compilation database used by
`.clangd`. In the editor, select the installed executable
`.quality-tools/llvm-<version>/bin/clangd`. For a command-line check:

```bash
bash tools/quality.sh clangd --check=src/compressible/solvers/AxisymmetricEulerSolver.cpp
```

## Updating pinned versions

1. Select the stable release from [LLVM](https://github.com/llvm/llvm-project/releases),
   [Kitware](https://github.com/Kitware/CMake/releases),
   [Ninja](https://github.com/ninja-build/ninja/releases),
   [CPython](https://www.python.org/downloads/) or [pip](https://pypi.org/project/pip/).
   For CPython, also verify that [GitHub's Python distributions](https://github.com/actions/python-versions/releases)
   include the two required Ubuntu archives. Update release IDs and the SHA-256
   digests in [quality-versions.sh](../tools/quality-versions.sh). Check that
   the installer still selects the correct Clang binaries and resource directory.
2. Update the pip pin in [requirements-quality.txt](../tools/requirements-quality.txt)
   when needed. That file also pins the dependencies of the existing
   [ezdxf requirement](../tools/requirements-cad.txt). Check wheel availability
   for the selected CPython version. When removing a Python package from the
   list, use a fresh quality virtual environment to confirm the new dependency set.
3. Compare the clang-tidy rule inventories before changing the explicit rule
   lists. See [Static analysis](StaticAnalysis.md) for the review procedure.
   Rerun the shared commands above, review differences in diagnostics and
   test results, and confirm clangd loads the generated database. Verify the
   GitHub Actions jobs on their runner before treating the update as qualified
   there.
