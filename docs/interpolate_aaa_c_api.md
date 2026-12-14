# AAA C and Python interfaces

The generated adapters expose the native real and complex adaptive rational
approximations. All four input-type combinations are supported. Numerical
algorithms, retained third-party notices and spectral limits are unchanged.
See the [native AAA guide](interpolate_aaa.md) for numerical behavior and
[larger-spectrum validation](../validation/aaa_large_2026-11-13.md).

## Coverage

| Group | Entries | Operations |
| --- | ---: | --- |
| `interpolate_aaa` | 4 | Real/real, real/complex, complex/real and complex/complex construction |
| `interpolate_aaa_real` | 17 | Validity, convergence, fit/cleanup status, error, copied supports/values/weights/history, scalar/vector real/complex queries, poles, roots, residues and cleanup |
| `interpolate_aaa_complex` | 17 | The same operations for complex representations |
| Shared interpolation ownership | 4 | Create/release real and complex owners |
| Total | 42 | Generated C and Python entry points |

The policies live under `bindings/cabi_config/forwarding/interpolate_aaa*.json`
and matching C configurations. Existing generic ownership, private nested
component review, native-status outputs and transactional mutation generate the
adapters. No handwritten C wrapper or project-specific generator branch is used.
Native constrained array arguments have readable shape/dimension comments.

## Two status channels

**Protocol status zero means that results were transferred; inspect
`native_code` for the numerical outcome.** Constructors, evaluation, spectra and
cleanup keep native diagnostics separate from foreign buffer/owner failures.

| Native code | Meaning |
| ---: | --- |
| 0 | Successful native operation |
| 1 | Invalid input or query |
| 2 | Sample tolerance not attained within the support budget |
| 3 | Numerical or spectral calculation failed |
| 4 | Spectral support limit exceeded |
| 5 | Native setup allocation failed |
| 6 | Roots undefined for an identically zero function |

A usable constructor result is retained even after nonconvergence or an
automatic-cleanup error. An unusable result returns protocol status 1 and
preserves the destination; its `native_code` is readable. Protocol status 8
means transport allocation failure and 9 means invalid owner or insufficient
capacity; ordinary numerical outputs must not be read in these cases.
Capacity-managed outputs publish required counts on capacity status 9.
Getters without a native status have only the protocol channel.

Vector evaluation preserves every native result slot, including NaNs at failed
queries and valid results elsewhere; the native code identifies the first
failed query. Empty query vectors retain native behavior. Spectral failures
retain the native allocated result, normally empty. Zero-function roots report
code 6, distinct from the successful empty roots of a nonzero constant.

Cleanup commits native diagnostic updates even when it fails. In that case the
representation data remain unchanged, while `cleanup_status` records the failed
attempt. Successful cleanup can loosen the fit beyond its original tolerance;
inspect convergence and maximum error afterward. Error history retains the
native fitting history.

## Buffers and ownership

Create an owner before construction and release it exactly once. Handles are
opaque typed boxes; Fortran records, allocatable arrays and compiler descriptors
never cross C. Construction copies samples. Getter results are copied into
caller-owned buffers. Do not alias output buffers with inputs or other outputs,
or release a handle while another operation is using it.

Real arrays use binary64; complex C values use the generated adjacent real and
imaginary component representation. Consult the generated headers for exact
prototypes. Arrays use Fortran ordering, explicit lengths/capacities and used
counts. Logical controls use integer flags with independent presence flags.
A spectrum has at most `m-1` finite entries for `m` retained supports. Python
requests this bound to avoid computing an eigensolve twice just to size a buffer.
The existing spectral backend supports up to 512 retained supports; fitting and
evaluation can use larger budgets with automatic cleanup disabled.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.linspace(-2.0, 2.0, 101)
with lib.interpolate.aaa(x, x/(1+x*x), clean_up=False) as fit:
    values = fit(np.array([0.2, 0.7]))
    poles = fit.poles()
    print(fit.converged, fit.fit_status, fit.max_error)
    partial, native_code = fit(np.array([0.2, np.nan]), return_status=True)
```

Use the same library-loading convention as the [Python interface guide](../bindings/python/README.md).
Either complex input vector selects a complex owner. Inputs must be paired
vectors; the native fitter requires finite coordinates, discards nonfinite
samples, and retains the first finite value for duplicate coordinates. Controls
`rtol`, `max_terms`, `clean_up` and `clean_up_tol` preserve native defaults when
omitted. Query arrays may have any shape; result shapes match them. Support
properties and spectra return independent arrays. Owners support context
management and explicit `close()`.

Construction warns when a valid model has a nonzero native outcome. Evaluation
warns and retains partial values. Spectra and cleanup raise on native failure by
default. `return_status=True` returns `(values, native_code)` without converting
that diagnostic into an exception or query warning. Construction diagnostics
are also available as `construction_status`.

## Regeneration and validation

Regenerate ownership and forwarding sources before the complete pipeline:

```bat
python tools/cabi_generator/forward_ownership.py bindings/cabi_config/forwarding/interpolate_polynomial_ownership.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_aaa.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_aaa_real.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_aaa_complex.json
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
```

Append `--check` for read-only verification. The tests in
`bindings/python/tests/test_aaa_c_api.py` cover all constructor/query types,
analytic and installed-SciPy reference values, partial arrays, capacity retries,
invalid construction preservation, cleanup diagnostics, copied fields, lifetimes,
threads, strict C11/C++11 clients and both native AAA test programs. Shared-owner
regressions cover the existing polynomial, B-spline and FITPACK interfaces.

Local checked validation used GNU Fortran 16.2.0 (MinGW-UCRT r3) and
17.0.0 20261129 (experimental). Both passed all eight AAA test groups, including
the two native programs and strict C/C++ clients. The checked flags were
`-O0 -g -fcheck=all -fbacktrace -ftrapv -std=f2018 -fimplicit-none
-Werror=implicit-interface`. The 31 existing polynomial/B-spline/FITPACK test
groups also passed with GNU Fortran 16. The regenerated package was tested with:

```bat
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "FC=C:\gcc16\mingw64\bin\gfortran.exe"
set "AAA_BUILD_LABEL=aaa16-c-api"
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_aaa_c_api -v
```

GNU Fortran 16.2.0 also passed all eight groups with `-O3`, retaining the same
standard/interface flags. The optimized run uses
`set "SCIFORT_QUADRATURE_CHECKED=0"` before the same test command; omit that
setting for runtime checks. The first optimized build exhausted temporary disk
space before tests ran; after deleting disposable prior-batch binaries, the
retry completed successfully.

The focused dependency closure contains 46 sources; the related shared-owner
regression build contains 90. No numerical expressions changed in the 55 native
AAA procedures, as checked by parsed signatures, declarations and executable
syntax. This bounded interface batch did not rerun the full FPM suite locally;
cross-platform full-suite validation remains for CI on these changes.

Compatibility checks preserve 696 existing generated classes, all 30 previous
shared-owner specifications and their C prototypes. The build plan retains
existing sources, flags and external inputs; only the shared ownership module
gains native dependencies. Topological ordering remains valid, with the existing
barycentric group moving after the newly inserted AAA groups.
The final read-only pipeline check verified all 3,207 artifacts with zero cache
misses or parses. All 1,745 build-source hashes matched, and separate ownership
and forwarding regeneration checks passed.
