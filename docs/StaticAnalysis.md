# Static analysis

Run `bash tools/quality.sh tidy` from the repository root. CI invokes the same
command with the same LLVM 23.1.7 release. The wrapper configures GCC Debug with
C++20, tests and optional verification drivers, and requires a compilation
database entry for every `.cpp` in `src/`, `tests/` and `verification/`. All
translation units are analyzed. The header filter includes the project headers
in those translation units. To retain compiler notes and analysis paths:

```bash
bash tools/quality.sh tidy > .quality-tools/clang-tidy.log 2>&1
```

## Blocking and advisory rules

The [blocking rules](../.clang-tidy) are an explicit selection of 256 checks.
They include path-sensitive null, bounds, lifetime, uninitialized-value and
arithmetic analysis, plus checks for dangling handles, moves, unchecked
optionals, resource management and code clarity. Compiler errors, configuration
errors and missing compilation database entries fail the job. The IDE uses the
same blocking selection through `.clang-tidy`.

The wrapper adds [12 advisory rules](../tools/clang-tidy-advisory.txt) in the
same pass and prints their findings as warnings. Treat new findings in these
rules as review inputs. For an index, establish its range and where that range
is enforced. For a conversion, check the valid input domain and any change
in precision. For a copy or flush, inspect the ownership or I/O contract and
the frequency of the operation.

The former family globs and the three explicit exclusions resolved to 286
checks in the previously installed LLVM 21.1.8 and 306 in LLVM 23.1.7.
`--list-checks` shows 29 additional names and nine absent names, including
renamed or consolidated analyzer checks. The additions include rules for
arithmetic on null pointers, variadic arguments, raw memory operations on
nontrivial objects and invalid enum defaults. LLVM 22 introduced the indexed
container check and moved several aliases into the bug-prone family.
LLVM 23 adds and reorganizes further checks, including more specific rules
for string views and selection statements.
[LLVM 22 release notes](https://releases.llvm.org/22.1.0/tools/clang/tools/extra/docs/ReleaseNotes.html)
[LLVM 23 release notes](https://releases.llvm.org/23.1.0/tools/clang/tools/extra/docs/ReleaseNotes.html)

The 38 former Fuchsia, MPI, Apple/Objective-C and WebKit analyzer entries are
outside the supported Linux C++20 builds and the project's APIs. The earlier
exclusions for easily swapped parameters, magic numbers and public data
members remain excluded. These heuristics have low specificity for
dimensionless analytical fixtures, named aggregate state and geometric
coordinates. Use typed structures, documented units and named constants where
they clarify an interface.

When upgrading LLVM, run `clang-tidy --list-checks` with the candidate binary
on the repository configuration, and compare the old and new inventories with
`clang-tidy --checks='*' --list-checks`. Review new or renamed checks before
editing either selection. The wrapper verifies the selected names before each
run. A compiler update can change the behavior of an existing check, so review
the diagnostic diff as well as the list of rule names.

## Findings from the migration

The original log contained 5,994 occurrences and 4,593 distinct findings.
Deduplication uses the source path, line, column, diagnostic text and rule
list, independent of the translation unit and severity. A diagnostic emitted
by aliases is counted once.

With the corrections and this policy, the same LLVM 23.1.7 run exited zero
on all 141 translation units. It reported zero blocking diagnostics and
5,879 advisory occurrences for 4,583 distinct diagnostics. The indexed container
rule accounts for 5,199 occurrences at 4,374 sites. A repeated finding may
refer to a single access in a shared header.

| Rule or rule group | Occurrences / distinct | Disposition |
|---|---:|---|
| `cppcoreguidelines-pro-bounds-avoid-unchecked-container-access` | 5,199 / 4,375 | Advisory. Accesses are reported syntactically even in bounded loops. Review the origin of each index, with priority on imported data and public views. The Gmsh curve parameter contract required a correction. |
| `cppcoreguidelines-pro-bounds-constant-array-index` | 169 / 116 | Advisory. These findings are in verification code and tests, where loop bounds and component sets constrain indices into fixed arrays. Check that the component set matches the size when either changes. |
| `cppcoreguidelines-pro-bounds-pointer-arithmetic` | 31 / 13 | Advisory. The surviving uses include byte-span overlap, ranges supplied to `from_chars` and a test with an interior span. Audit the underlying storage, range and end pointer. |
| `cppcoreguidelines-explicit-constructor` | 402 / 5 | Advisory. The reported conversions cover borrowing a live mesh, borrowing a scalar field, adding element constness to a view and constructing a boundary condition from its tag. The borrowing interfaces restrict rvalues. |
| `cppcoreguidelines-special-member-functions` | 107 / 1 | Blocking. `BorrowedMesh::Identity` now declares its existing move-only semantics explicitly. |
| `bugprone-unchecked-optional-access` | 7 / 7 | Blocking. The tests and the quadrilateral diagnostics printer now check availability at the access. An active wall layer alone does not imply both optional inputs exist. |
| `bugprone-narrowing-conversions` and its Core Guidelines alias | 36 / 36 | Advisory. Findings concern small grid indices converted to geometric coordinates and long-double analytical references passed to double-precision test comparisons. Preserve the reference arithmetic and inspect ranges before making explicit conversions. |
| `bugprone-integer-division` | 2 / 2 | Advisory. The reported integer quotients select discrete row indices in the manufactured grid before conversion to physical coordinates. |
| `bugprone-float-loop-counter` | 1 / 1 | Advisory. The RPA geometric recurrence uses a floating-point step and a separate integer counter bounded by `tail.size()`. |
| `bugprone-throwing-static-initialization` | 8 / 8 | Advisory. The reports are gas fixtures initialized from fixed admissible constants. Revisit this rule for static initialization that depends on runtime inputs. |
| `bugprone-signed-bitwise` | 1 / 1 | Blocking. The checkpoint corruption test now flips the bit in unsigned arithmetic. |
| `performance-unnecessary-value-param`, `performance-use-std-move` | 27 / 24 | Advisory. These concern mostly mesh borrows during construction and small numbers of test-fixture copies. Changes to reference signatures or move order need a reason grounded in ownership or measured cost. |
| `performance-avoid-endl` | 2 / 2 | Advisory. The two flushes expose the run directory and an MMS progress marker to the caller. |
| `clang-analyzer-security.ArrayBound` | 2 / 2 | Blocking for project code. The two findings in Eigen's sparse matrix header are reported as advisory only when checking the sparse pattern translation unit. |

### Indexed access and mesh contracts

The 4,375 distinct container-access findings cover 13 in public headers, 1,116
in production sources, 2,215 in tests and 1,031 in verification drivers and
support. The rule flags `operator[]` independent of the contract that supplies
the index. Keep checked validation at data and API boundaries, with direct
indexing inside traversals whose bounds follow from those contracts.
[LLVM check description](https://clang.llvm.org/extra/clang-tidy/checks/cppcoreguidelines/pro-bounds-avoid-unchecked-container-access.html)

- `build_mesh` validates ordered offsets and connected node IDs before the
  topology is built. Topology validation checks face ownership, the internal
  neighbour IDs and boundary groups. `Mesh` exposes read-only topology spans
  and documents their cardinality. A face loop uses those IDs only after
  distinguishing boundary and internal faces.
- The scalar convection and diffusion operators validate field, boundary and
  workspace cardinalities at their entry points. The gradient-aware convection
  operator also rejects overlapping storage before mutating outputs. This
  supports direct owner/neighbour indexing inside assembly.
- At I/O boundaries, the case lexer checks cursor and look-ahead bounds,
  checkpoint decoding validates field and schedule cardinalities, and VTK
  output validates supplied cell data before traversal. Positional argument
  indexes in verification drivers follow argument-count checks.
- Gmsh can omit parametric coordinates even when requested. An equal number of
  node tags and prescribed positions therefore does not justify indexing the
  parameter buffer during sorting. `order_rpa_curve_nodes` validates its
  cardinality and finiteness before sorting. The test covers ordering,
  missing parameters and a non-finite value.
  [Gmsh getNodes contract](https://gmsh.info/doc/texinfo/gmsh.html#index-gmsh_002fmodel_002fmesh_002fgetNodes)

The path-sensitive analyzer, debug tests and ASan/UBSan complement these
preconditions. Their coverage depends on the paths analyzed or exercised.

### Eigen analysis paths

The first diagnostic, at `SparseMatrix.h:319` on the tested Eigen installation,
requires a nonempty triplet range and a zero or negative sparse outer extent.
`build_mesh` rejects empty cell storage, a live `BorrowedMesh` is required,
and `EigenSparseMatrixPattern` inserts a diagonal for every cell. Cell and
entry counts are checked before converting to Eigen's index types. The
reported extent is infeasible on this code path.

The second diagnostic, at `SparseMatrix.h:437`, follows an uncompressed
sparse-copy path. `initialize_matrix` starts with compressed storage, reserves
the packed coefficient buffer, inserts in column order, finalizes and swaps
it into the result. Updating values through `valuePtr()` leaves the storage
compressed. Furthermore `finalize()` starts its signed cursor at a
nonnegative dimension and increments it after the backward scan, including
the case where the scan ends at −1. The negative write in the reported path
is infeasible. Both paths were reproduced with LLVM 21.1.8. The local
instrumented sparse-matrix tests from the toolchain migration passed.

The shared runner retains both findings in the log. It makes the severity
exception only for `clang-analyzer-security.ArrayBound` in Eigen's
`SparseMatrix.h` while checking `EigenSparseMatrixPattern.cpp`. Other origins
in that translation unit, the rule in other translation units and other
blocking diagnostics retain their failure behavior.

### clangd

`clangd --check` builds an AST and applies candidate code actions at token
positions. The Extract Function action rejects a selected `break` or
`continue` whose enclosing loop or switch lies outside the selection.
`--check` adds these failed applications to its error count. An LSP session
using the repository database returned a hover and a go-to-definition result
for `spatial_.assemble` with no published diagnostics on the opened source.
In the IDE the limitation applies to those extraction selections.
[clangd check driver](https://github.com/llvm/llvm-project/blob/llvmorg-23.1.7/clang-tools-extra/clangd/tool/Check.cpp)
[Extract Function implementation](https://github.com/llvm/llvm-project/blob/llvmorg-23.1.7/clang-tools-extra/clangd/refactor/tweaks/ExtractFunction.cpp)

## Local qualification

The complete format and clang-tidy checks passed on Ubuntu 26.04, along with
Python syntax checks, the 62-test GCC Debug suite and both RPA tests under
Clang ASan/UBSan. The versioned archives matched their pinned digests. The
Ubuntu 24.04 CPython archive also loaded the pinned CAD modules on the local
host. A complete run in the GitHub-hosted Ubuntu 24.04 environment remains
to be verified.
