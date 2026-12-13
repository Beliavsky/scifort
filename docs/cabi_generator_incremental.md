# Incremental C ABI generation

The unified pipeline reuses unchanged C artifacts, the combined Python bundle
and dependency summaries. Caching preserves the artifact contents defined
by the reviewed inputs. The cache is local build data under the ignored `build/` tree.

## Commands in CMD

```bat
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --no-cache --timing
```

Use the pinned generator environment described in the
[generator guide](../tools/cabi_generator/README.md). For this checkout its Python
is `build\cabi-generator-venv\Scripts\python.exe`. The first command normally
populates `build/cabi-generator-cache`; a repeated call reuses unchanged work.
`--cache-dir PATH` selects another directory. Check mode compares every expected
artifact with disk even on a cache hit, and never creates, repairs or updates
cache files. A missing or edited generated file still fails the check.

## What invalidates cached work

Keys include the generator's Python modules/templates and requirements file,
Python and fparser versions, root/path context, manifest and Python policy data,
and normalized source content. Source hashes, not mtimes, determine reuse, so a
changed source with a restored timestamp is still detected. LF and CRLF source
checkouts agree.

C artifacts are cached per manifest/native-source combination. The Python
bundle is cached against its policy and all referenced manifests/native
sources; a change to any of those inputs rebuilds that bundle. Within that
rebuild, Python array groups reuse their own rendered methods and metadata.
Only groups whose settings, manifests, native source content or referenced
release declarations changed are rendered again. Scalar group names are also
dependencies, so adding a conflicting name still fails validation. Changing
the package output directory alone can reuse unchanged array groups. Scalar
providers and the enclosing package assembly still run when their bundle key
changes; this is not a promise of zero parsing for every incremental edit.
Custom formatters passed directly to the array helper remain uncached.

Dependency summaries are cached per source content. The provider index and
dependency graph are reconstructed from a fresh source-file listing each time, so adding,
removing or duplicating a provider is not hidden by a warm cache. Cross-manifest
symbol/output checks and original-source protection still run.

Parser trees are shared only within a run. Disk entries use JSON and checksums;
truncated or malformed entries are recomputed. Entries are written atomically
after successful generation. A failed validation does not commit pending cache
entries. This is a local build cache, not an authenticity mechanism for data
supplied by others; `--no-cache` rebuilds from source while retaining current-run
reuse.

Untracked preprocessing/INCLUDE inputs bypass artifact/parse caching. The build
planner and API audit reject INCLUDE inputs requiring separate tracking. The
pinned logical reader's raw iterator is used before automatic include expansion,
so an existing include file is detected as well as a missing one. Merely
mentioning "includes" in a comment does not disable caching.

## Public API candidate report

[The saved report](cabi_uncovered_apis.md) and
[JSON companion](cabi_uncovered_apis.json) inspect native `src/stats` and
`src/special` exports and C call paths in `src/c_api`. Regenerate with:

```bat
python tools/cabi_generator/audit.py src/stats src/special --abi-source src/c_api --manifest-batch bindings/cabi_config/manifests.json --python-policy bindings/cabi_config/python.json --output docs/cabi_uncovered_apis.json
```

Append `--check` for a non-writing comparison. The audit shares the cache flags.
It distinguishes configured interfaces, observed C reachability, unmapped
candidates and unresolved exports. An indirect call path does not establish a
reviewed argument contract. It follows explicit ONLY imports/renames and local
calls; wildcard imports, procedure pointers, type-bound calls and external
procedures need manual review. Generic overloads are followed conservatively.

Unsupported source syntax is listed as an inspection error. The tool saves an
explicitly incomplete report and returns nonzero in that case. Such errors and
public types/constants/reexports are not counted as proven API gaps. Declared
array ranks/shapes are recorded to guide review; mathematical shape constraints
are not inferred.

## Validation

The generator test suite covers compiled Fortran/C/C++ clients in checked and
optimized configurations. New tests cover cold/warm/cache-disabled equality,
content changes with unchanged mtimes, changed policies/dependencies,
added/removed/duplicate providers, symbol collisions, parser/tool invalidation,
corrupt cache files, line endings, output protection, existing INCLUDE files,
non-writing checks and conservative audit classifications.

`test_python_array_cache` additionally checks per-group invalidation, external
release dependencies, metadata container/key preservation, custom formatter
execution, and strict C11/C++11/Python clients of cached adapters in checked and
optimized builds. Cached metadata contains ordinary JSON data with explicit
container tags; it cannot deserialize Python executable objects.

```bat
python -m unittest discover -s tools/cabi_generator/tests -v
```

The pipeline compares expected artifact contents with the checked-in files.
Cold/warm/cache-disabled reproducibility tests also exercise the cache. This bounds the change to generator execution and diagnostics.
Ordinary FPM builds use the checked-in Fortran and do not invoke the generator;
the [QMC contract](qmc_c_api.md) records the focused native/C/Python checks
for the new interfaces and integer-arithmetic fixes.

### Python array-group cache validation (2026-12-13)

Fifty focused tests passed with GNU Fortran 16.2.0 (MinGW-UCRT r3).
The nine new group-cache tests also passed with GNU Fortran 17.0.0
20261129 (experimental). The compiled fixtures use checked flags
`-O0 -g -fcheck=all -fbacktrace -ftrapv` and optimized `-O3`, together with
`-std=f2018 -Werror=implicit-interface`. Strict C11/C++11 and generated Python
clients exercise both profiles. Tests used Python 3.13.3 and fparser 0.2.5;
Python clients used NumPy 2.2.6.

With `tools/cabi_generator` and its `tests` directory on `PYTHONPATH`, the focused
commands were:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest test_python_array_cache test_generation_cache -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_python_generator test_python_arrays test_pipeline test_optional_arrays test_complex_arrays test_array_results -v
```

The first command was repeated with gfortran 17 for `test_python_array_cache`.
On Windows, the runs selected each compiler's directory on `PATH`; subprocess
Python clients used the existing local DLL-directory bootstrap through
`PYTHONPATH` and `CALLBACK_COMPILER_BIN`.

The complete pipeline regenerated 3,187 artifacts in 930.989 seconds with the
new tool fingerprint and no prior matching cache entries. Tracked generated
interfaces remained byte-identical. A read-only project-policy probe reused all
563 array groups with zero misses/parses. Renaming one input in a copied policy
rendered only that group; all other classes and metadata were unchanged, and
the changed group matched the uncached renderer. No native numerical source or generated
Fortran adapter changed, so the numerical FPM suite was not rerun for this
isolated generator optimization. Local Markdown targets, Python syntax, ASCII
source and Git whitespace checks also passed.

### Current follow-up

[QMC utility interfaces](qmc_c_api.md) extend the reviewed pipeline to 984
artifacts. The audit now handles the eleven earlier inspection failures with
visible, audit-only syntax projections, and inventories known declarations in
public-default modules. Unsupported syntax still produces an incomplete report.
See the [generator guide](../tools/cabi_generator/README.md#audit-compatibility-and-progress)
for the projection limits, progress/timing flags and assumed-rank metadata.

Long literal integer table values may be omitted from audit ASTs, while their
declarations and original source hashes remain. Audit parses are released after
each source summary. These optimizations never feed wrapper generation.
The report remains a conservative declaration/call-path inventory, not a count
of proven missing interfaces or mathematical shape contracts.


The [persistent QMC engine batch](qmc_engines_c_api.md) adds five entry points
using existing opaque-handle and RNG codecs. The reviewed pipeline now contains
988 artifacts; no generator implementation change is required. The audit reports
1,160 exports reachable from C and zero source-inspection errors.


[QMC distribution and Poisson-disk adapters](qmc_samplers_c_api.md) add eight
entry points using the existing handle, RNG and default-integer policies.
The reviewed pipeline now contains 992 artifacts; native int64 interval
mapping remains separate from the bounded C-int mapping interface.


The fixed-width integer follow-up adds opt-in int32/int64 argument policies,
a QMC int64 mapping symbol and an int64 engine-count symbol. Existing C
prototypes are preserved. Regeneration still covers 992 artifacts; changing
shared generator/runtime code correctly invalidates the current tool-wide
cache fingerprint, so this update required a cold rebuild of cached summaries.


The [Airy/Bessel zero batch](special_zeros_c_api.md) adds allocatable-result
staging and scalar-derived exact output dimensions. Three manifests expose
14 interfaces and extend the reviewed pipeline to 1004 artifacts. A focused
source audit covers the two native modules and three new adapters; the
historical whole-project export inventory is not refreshed by this batch.


The [Airy-value and Bessel-derivative batch](special_values_c_api.md) adds
17 scalar/bulk interfaces through three project-owned bridges, using existing
policies without changing the generator implementation. The reviewed pipeline
now contains 1016 artifacts. Paired arrays, empty inputs, derivative defaults,
complex packing and caller buffers are documented and checked in focused debug
and optimized integration runs. Native algorithm bodies remain unchanged.


The [complex-Bessel and Hankel value batch](cylindrical_values_c_api.md) adds
21 bulk interfaces through three project-owned bridges, without generator
implementation changes. The reviewed pipeline now contains 1028 artifacts.
Reviewed shape contracts cover paired real-order/argument arrays and complex
results; tests cover both sides of the branch cut, native endpoint conventions,
scaled large arguments, integer guards and caller-owned outputs.


The [spherical/Riccati-Bessel batch](spherical_values_c_api.md) adds 14 interfaces
and extends scalar-derived dimensions with opt-in nonnegative constant offsets.
C validates dimensions by subtraction after minimum checks; Python validates
computed lengths before allocation. The reviewed pipeline contains 1040 artifacts.
Native zero-based Riccati allocations remain inside Fortran and are copied in
order to caller buffers. Original exact-size string policies remain supported.


The [elliptic-function batch](elliptic_values_c_api.md) adds 27 scalar/bulk
interfaces through four project-owned bridges. Generator implementation is
unchanged. The reviewed pipeline contains 1056 artifacts, covering Legendre
integrals, real/complex Carlson forms and four-output Jacobi elliptic calls.
Paired-array contracts and native parameter, branch and principal-value
conventions are reviewed independently of observed internal C reachability.


The [orthogonal-polynomial batch](polynomial_values_c_api.md) adds 46 interfaces
through two project-owned bridges, with no generator implementation changes.
The reviewed pipeline contains 1064 artifacts. Paired integer degree arrays,
real parameter arrays, supported complex arguments and uniform associated-
Laguerre defaults are explicit policies; normalization and native domain
contracts are reviewed separately from observed C call reachability.
