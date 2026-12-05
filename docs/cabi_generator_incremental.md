# Incremental C ABI generation

The unified pipeline reuses unchanged C artifacts, the combined Python bundle
and dependency summaries. Numerical source and generated interface contracts
are unchanged. The cache is local build data under the ignored `build/` tree.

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
sources; a change to any of those inputs rebuilds that bundle. Dependency
summaries are cached per source content. The provider index and dependency
graph are reconstructed from a fresh source-file listing each time, so adding,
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

```bat
python -m unittest discover -s tools/cabi_generator/tests -v
```

The repository comparison computes all 980 expected artifacts in cold, warm and
cache-disabled modes, compares their content, and verifies the checked-in
artifacts. This bounds the change to generator execution and diagnostics.
Ordinary FPM builds use the checked-in Fortran and do not invoke the generator;
the unchanged numerical suite was not rerun for this tooling-only batch.

### Recorded checks (Windows, 2026-12-04)

Python 3.13.3 with fparser 0.2.5 ran the complete generator suite: 149 tests
passed. Its compiled fixtures used Equation GNU Fortran 17.0.0 20260510
(experimental), including runtime-checked and optimized clients. After the
INCLUDE-reader and identifier fixes, the affected cache, pipeline and audit suites
passed another 29 focused tests (14 + 8 + 7). The exact focused commands were:

```bat
python -m unittest discover -s tools/cabi_generator/tests -p test_generation_cache.py -v
python -m unittest discover -s tools/cabi_generator/tests -p test_pipeline.py -v
python -m unittest discover -s tools/cabi_generator/tests -p test_api_audit.py -v
```

The saved audit contains 1,733 inspected public exports: 186 configured,
1,118 with observed C reachability, 290 candidates and 139 unresolved exports.
Eleven source inspections are incomplete, chiefly because the pinned parser
cannot handle their syntax. See the report's explicit error list. These counts
are an inventory for review, not a measure of interface completeness.

The repository cold and warm comparisons both matched all 980 checked-in artifacts.
The warm run had 2,502 disk hits, zero misses and zero parses. Illustrative
elapsed times were 484.8 s cold and 91.2 s warm (about 5.3 times faster); the
independent audit was running concurrently, so these are not controlled speed
benchmarks. Timings include artifact computation/cache commit and exclude the
subsequent checked-in-file comparison. An earlier cold/warm/cache-disabled
comparison also matched all 980 artifacts; the final INCLUDE-reader change was
then covered by the 29 focused tests and the cold/warm comparison.

A subsequent full audit comparison exposed a false INCLUDE classification of
QMC's `include_upper` assignment. The final fix parses `INCLUDE` statements
rather than matching an identifier prefix. The 29 focused tests passed again;
the affected QMC declarations were reparsed and matched the saved report, and
all 547 audited sources were checked for false INCLUDE exclusions. Their source
hashes are unchanged. The full cold audit comparison was not repeated after
this isolated correction; the saved report retains its 11 documented parser
inspection errors. No C manifest targets `src/stats/qmc.f90`, so this eligibility
correction does not change any reviewed generated artifact.
