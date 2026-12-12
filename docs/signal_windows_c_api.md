# Signal windows and DPSS interfaces

Three reviewed groups expose nine C/Python methods. They reuse the original
native window and Slepian implementations; no window formula or eigensolver is
implemented in the interface layer.

| Group | Methods | Scope |
| --- | ---: | --- |
| `signal_windows` | 5 | Named elementary windows, general cosine, Chebyshev, Taylor and KBD |
| `signal_window_factory` | 2 | Native `get_window` and validated `spectral_named_window` |
| `signal_dpss` | 2 | Native-default and explicit-normalization DPSS records |

The [forwarding recipes](../bindings/cabi_config/signal_bridges.json) feed the
project-independent generator. Its record adapter reads the public native type
declaration, evaluates the original function once, reports used sizes and checks
all result fields before copying them. The native record layout stays inside
Fortran. These generated adapters are also the foundation for subsequent
spectral-estimator interfaces.

## Python methods

```python
from scifort import Scifort

api = Scifort("scifort.dll")
w = api.signal.windows.hann(64)
periodic = api.signal.windows.hann(64, sym=False)
chebyshev = api.signal.windows.chebwin(64, 80.0)
tapers, ratios = api.signal.windows.dpss(64, 3.5, 4, return_ratios=True)
native_partial = api.signal.windows.dpss(128, 3.5, 4, solver="partial")
```

The window namespace includes:

- `boxcar`, `hann`, `hamming`, `blackman`, `bartlett`, `flattop`, `triang`,
  `parzen`, `bohman`, `blackmanharris`, `nuttall`, `barthann`, `cosine`, `lanczos`;
- `kaiser`, `gaussian`, `general_gaussian`, `general_hamming`, `tukey`,
  `exponential`, `general_cosine`, `chebwin`, `taylor`, `kaiser_bessel_derived`;
- `dpss`, `window_samples` and `get_window`.

Individual window methods default to symmetric output. `window_samples` and
`get_window` preserve the native factory's periodic default when `fftbins=None`.
`api.signal.get_window` delegates to that same factory. Names are the reviewed
case-sensitive native string enums; native aliases are retained.

The factory uses explicit native `parameter`, `parameter2` and `coefficients`
keywords (**SciFort extension**), rather than SciPy tuple/numeric window
specifications. `window_samples` and the raw `spectral_named_window` helper are
also **SciFort extension** methods. For example:

```python
kaiser = api.signal.get_window("kaiser", 64, parameter=6.0)
cosine = api.signal.get_window("general_cosine", 64, coefficients=[0.5, 0.5])
```

The individual `exponential(M, center=None, tau=1.0, sym=True)` method translates
these Python keywords to the native factory's tau/center ordering. An explicit
displaced center requires periodic output, following the native contract.
An empty general-cosine coefficient vector remains present and differs from
omitting the required coefficients in the factory. Empty series produce zeros
for lengths greater than one; singleton windows follow native conventions.

## DPSS defaults and layouts

`dpss(M, NW, Kmax=None, sym=None, norm=None, return_ratios=False, *,
solver="auto", ratio_method="auto")` preserves native optional presence.
`norm=None` omits the native normalization argument. Native normalization then
defaults to `approximate` with omitted `Kmax`, and `l2` with supplied `Kmax`.
An explicit normalization uses the second generated entry point. Accepted
Python choices are `2`/`"l2"`, `"approximate"` and `"subsample"`.
The `"l2"` spelling is a **SciFort extension** alias for SciPy's numeric `2`.

Native/C tapers have shape `(M,K)` with samples down columns. Python returns
one vector with omitted `Kmax`, or tapers as rows `(K,M)` with supplied `Kmax`.
With `return_ratios=True`, Python consistently returns `(tapers, ratios)`.
The native zero-length result has zero tapers and ratios; the raw group retains
its reported `(0,0)` shape. Empty and singleton results with supplied `Kmax`
retain the same matrix/tuple convention as ordinary results; SciPy 1.15.3 has
different early-return conventions for these cases. Native parameter/status
validation is retained rather than emulating SciPy's validation order.

`solver` (`auto`, `ql`, `partial`) and `ratio_method` (`auto`, `direct`, `fft`)
are **SciFort extension** options. They select native algorithms. Native DPSS
computes concentration ratios even when Python returns only tapers. The
interface does not replace the native algorithm-selection rules.

The symmetric `M=2, Kmax=2` reference uses the exact two-by-two sinc
concentration eigenproblem: SciPy 1.15.3 raises `IndexError` in that case.
Eigenvectors are compared up to their mathematically arbitrary signs.

## C arrays, status and ownership

Headers and explicit-shape Fortran wrappers are generated from each group's
manifest. Buffers use binary64 values, C integers, column-major matrices and
caller-owned memory. All buffers must have their declared capacities and valid
addresses, including empty buffers; outputs must not overlap each other or
inputs. No allocation, descriptor, native logical or record layout crosses C.
Presence flags are zero for absence or one for presence; absent values are
ignored. Mapped logical values are zero/one when present. Character arguments
use the reviewed integer choices in the generated header/coverage metadata.

Window result buffers have exactly the requested native result length. DPSS
allows excess capacities: `sample_capacity`, `taper_capacity` and
`ratio_capacity`. `samples_used`, `tapers_used` and `ratios_used` describe the
leading valid sections on native success. Padding remains zero. Insufficient
capacity returns status 9 and the required used sizes, with zero data buffers;
no partial result-field data is copied. The native computation occurs once.

Status 0 means success, 1 native invalid input, 2 native DPSS convergence/setup
failure, and 9 invalid bridge dimensions, enum choices or result capacity.
Python's convenience methods raise `ValueError` for nonzero status and preserve
`TypeError` for unsupported types. Raw generated groups return `ArrayResult`
with status and numeric outputs. Native numerical endpoint behavior remains
authoritative; the Python facade is not a drop-in replacement for SciPy.

## Regeneration and validation

```bat
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --timing
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check --timing
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_windows_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_windows_c_api -v
```

The fixture builds the affected production closure and covers all nine methods
against direct native calls, independent SciPy references, optional normalization
and coefficient presence, periodic/symmetric output, empty/invalid inputs,
capacity metadata, padding, C11/C++11 clients and independent threaded calls.
Original window and DPSS regression programs cover dependent native algorithms.
One program uses a temporary direct-provider import instead of the broad signal
facade; all numerical assertions remain unchanged.

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C/C++
clients use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`. The full native suite
remains required on the final state before merge/release.

The consuming tests passed in both profiles with GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Each
profile compiled the 21-source production closure. The numerical suite outside
the affected window/DPSS paths was not rerun for this batch.
The complete reusable-generator regression suite also passed all 262 tests;
its recorded source hashes match the final generator files used for this batch.

The advanced window implementations retain their existing SciPy BSD-3-Clause
provenance and full notices in `THIRD_PARTY_LICENSES.md`; the forwarding and
record-copy code is original MIT glue. See
[CODE_PROVENANCE.md](../CODE_PROVENANCE.md) for the existing algorithm sources.
