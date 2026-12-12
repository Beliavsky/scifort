# Full-tree interface inventory

The [candidate report](cabi_full_api_candidates.md) inventories module-level
public exports throughout native `src`, with `src/c_api` used to trace existing
C entry points. Its [JSON companion](cabi_full_api_candidates.json) retains
source hashes, declarations and observed symbols for review. The large JSON
contains repeated call-path evidence; it is generated data.

This is broader than the historical stats/special-only
[uncovered API report](cabi_uncovered_apis.md). It does not measure the fraction
callable from Python. C reachability can be an internal implementation call,
with no direct argument-level C contract or usable Python method.

The December 11 snapshot after commit `c76bc92` has 9,455 export records:
335 configured, 2,352 with observed C reachability, 1,663 candidates without
either, and 5,105 unresolved.
Records include reexports, types and constants, so these counts are not counts
of distinct numerical procedures. Nineteen source-inspection errors also
remain. They are parser/projection limitations, not compiler failures, and are
listed in the report. Wildcard reexports, type-bound methods, callbacks,
external procedures and options/overloads need additional manual review.

These counts describe the saved snapshot. Regenerate and check it before using
the counts to assess later interface batches or the current working tree.

Neither the configured nor reachable classification establishes numerical
correctness or interface completeness. Reviewed manifests, shape contracts and
compiled C/Python integration tests remain the evidence for individual APIs.

Regenerate from CMD using the pinned generator environment:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\audit_cabi_coverage.py --progress --timing
build\cabi-generator-venv\Scripts\python.exe tools\audit_cabi_coverage.py --check --timing
```

The SciFort path-selection driver lives outside `tools/cabi_generator`, keeping
the reusable auditor project-independent. It uses the existing parser cache.
An initial uncached inspection can take many minutes; subsequent inspections
reuse unchanged source projections. `--check` compares both saved files.
The command returns exit code one while inspection is incomplete, even when
the saved files match; a stale report produces an additional explicit message.
Do not suppress that status as evidence of complete coverage.

Local validation on 2026-12-10 inspected all 1,032 native/adapter source files,
then refreshed the changed source and checked the saved outputs. No numerical
code is changed by this read-only inventory. Numerical suites are not required
for this separate reporting change.
