# Fourier, real-to-real and fast Hankel interfaces

Seven reviewed groups expose 69 C/Python methods. Three native forwarding
modules are generated from recipes by the project-independent
[forwarding emitter](../tools/cabi_generator/forward_bridges.py); their ordinary
Fortran interfaces feed the existing C/Python generator. Multidimensional
methods use flat buffers and integer shape vectors with rank dispatch inside
Fortran. All numerical transforms remain in the original native providers.

| Group | Methods | Scope |
| --- | ---: | --- |
| `fft_vectors_real` | 12 | Real-input Fourier/Hermitian, cosine/sine and shift methods |
| `fft_vectors_complex` | 10 | Complex-input Fourier/Hermitian, cosine/sine and shift methods |
| `fft_nd_real` | 18 | Multidimensional and two-axis real-input transforms and shifts |
| `fft_nd_complex` | 14 | Multidimensional and two-axis complex-input transforms and shifts |
| `fft_utilities` | 4 | Frequency grids and next/previous native fast lengths |
| `fft_hankel` | 5 | Forward/inverse FFTLog, offset selection and axis batches |
| `fft_plans` | 6 | Owned plan creation, release, initialization, execution, clearing and length |

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.arange(24.).reshape(2, 3, 4)
spectrum = api.fft.rfftn(a, axes=(0, 2), norm="ortho")
restored = api.fft.irfftn(spectrum, s=(2, 4), axes=(0, 2), norm="ortho")
cosines = api.fft.dct(a, type=2, axis=1, norm="ortho")

with api.fft.plan(17) as plan:
    spectrum = plan.execute(np.arange(17.))
    restored = plan.inverse(spectrum)
```

## Python methods

`api.fft` exposes the native families with zero-based Python axes:

- `fft`, `ifft`, `rfft`, `irfft`, `hfft`, `ihfft` accept `n=None`, `axis=-1`
  and `norm=None`.
- `fftn`, `ifftn`, `rfftn`, `irfftn`, `hfftn`, `ihfftn` accept `s=None`,
  `axes=None` and `norm=None`.
- `fft2`, `ifft2`, `rfft2`, `irfft2`, `hfft2`, `ihfft2` accept `s=None`,
  `axes=(-2,-1)` and `norm=None` and require input rank at least two.
- `dct`, `idct`, `dst`, `idst` accept `type=2`, `n=None`, `axis=-1`,
  `norm=None` and `orthogonalize=None`. Their `*n` variants accept `s` and
  `axes` instead of `n` and `axis`.
- `fftfreq`, `rfftfreq`, `next_fast_len`, `prev_fast_len`, `fftshift` and
  `ifftshift` provide the corresponding native utilities.
- `fht`, `ifht` and `fhtoffset` expose the native FFTLog methods. The optional
  keyword `axis=-1` on `fht`/`ifht` is a SciFort extension for selectable-axis
  batches.

Inputs use binary64 real/complex precision. Integer and boolean sample arrays
are converted to binary64 real arrays. Half-spectrum forward methods `rfft*`
and `ihfft*` require real input; inverse half-spectrum methods accept real or
complex samples and return real output. Array ranks 1-15 are supported.
Returned multidimensional arrays use Fortran element order.

`norm=None` maps to native `backward`; the other choices are `forward` and
`ortho`. Character names are reviewed C integer enums internally. Optional
`orthogonalize=None` remains absent natively, preserving the default determined
by normalization. Explicit booleans remain distinct from absence. Native DCT
and DST types I-IV are supported; DCT I requires a selected length at least two.
SciFort honors explicit orthogonalization for complex inputs. SciPy 1.15.3's
[complex dispatch path](https://github.com/scipy/scipy/blob/v1.15.3/scipy/fft/_pocketfft/realtransforms.py)
omits that override; validation uses separate real/imaginary real-transform
references for this intentional compatibility difference.

Negative Python axes are normalized and converted to one-based native axes.
Axes must be distinct. An omitted `s` preserves native length inference. An
omitted `axes` selects the last `len(s)` axes when `s` is supplied, otherwise all
axes; two-axis variants default to the last two. Supplied transform lengths are
positive. Half transforms need at least one selected axis. Empty untransformed
dimensions and explicitly padded empty inputs follow native behavior. Empty
axes remain present and distinct from omitted axes.

Frequency spacing defaults to one, may be negative, and must be finite and
nonzero. Native fast lengths use the backend's factors 2, 3, 5 and 7; they need
not match SciPy's backend choices. The optional `real=None` flag preserves native
absence; the current backend uses the same supported factors for both values.

The facade raises `ValueError` on nonzero native status and uses `TypeError` for
unsupported input types. FFT/DCT/DST inputs must be finite; native plan execution
and shift methods retain their own nonfinite behavior. Repeated axes, native
fast-length choices, status handling and some endpoint/error behavior differ
from SciPy. Broadcasting, worker-count and overwrite options are not part of
this interface. No SciPy runtime dependency is introduced.

## C storage and shape contracts

Vector methods use caller-owned exact-size buffers. Allocated native function
results are computed once and copied into the provided buffer. Mismatched output
size returns status 9. Native errors retain their original status. Integer
lengths, counts and shape-vector elements use the C/default integer domain.

Multidimensional methods take flat input/output buffers plus independent shape
vectors in Fortran axis order. The generated bridge verifies:

- the reviewed rank interval (1-15, or 2-15 for two-axis methods);
- equal input/output ranks and nonnegative extents;
- exact agreement between flat element counts and shape products;
- representable descriptor byte strides, including empty shapes.

The native provider then validates transformed output geometry, selected axes,
parameter values and numerical conditions. Native pointer views are local to the
call and are never retained. No Fortran descriptor crosses C. Complex buffers
use consecutive real/imaginary double pairs. All buffers, including absent and
empty buffers, satisfy the valid-pointer and non-overlap rules in the headers.

Optional input arrays and numeric/logical scalars have presence flags. Zero
means absent and ignores the value; one means present. Present empty `s`/`axes`
arrays are not converted to absence. The Python layer derives optional-array
lengths from present values and uses explicit zero-length fallbacks when absent.
Raw C axes remain one-based.

Character normalization enums are 0 `backward`, 1 `forward` and 2 `ortho`.
Scalar logical values use 0 false and 1 true, alongside a separate presence flag
when optional. Native status is 0 success, 1 invalid input, 2 setup failure, and
FFTLog also uses 3 singular and 4 range error. Adapter shape/handle errors use 9.
Complex output buffers publish only on status 0. Other native failure metadata
and real-buffer contents follow the particular bridge/provider contract.
Consult each generated header and shape document for argument order and extents.

## Owned reusable FFT plans

`api.fft.plan(n=None)` is a SciFort extension wrapping native `fft_plan`.
An absent length creates a live uninitialized object. `initialize(n)` prepares a
positive length; native initialization failure retains the prior preparation.
`length` reports zero for an uninitialized or cleared plan. `execute(x)` returns
the unscaled complex forward transform, and `inverse(x)` returns the inverse
divided by the prepared length. Input vectors are copied before native in-place
execution and remain unchanged. Their length must equal the prepared length.

`clear()` releases work storage while keeping the object alive. `close()` releases
the object and is idempotent; context-manager exit also closes it. Python's owned
handle layer serializes operations on the same plan. Independent plans support
independent calls. C callers must synchronize shared mutable plans themselves.
Opaque C handles contain no public derived-type layout; releasing a handle makes
all aliases invalid. A valid null handle slot can be destroyed repeatedly.

The [plan integration](../src/c_api/fft_plan_bridge.f90) owns allocation and
destruction; numerical plan initialization and execution remain native. This
project-specific ownership glue is outside the reusable generator.

## Regeneration and focused checks

The driver first regenerates/checks forwarding sources from
[`fft_bridges.json`](../bindings/cabi_config/fft_bridges.json), then runs the
ordinary C/Python pipeline. Unchanged forwarding files are not rewritten.

```bat
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_fft_interfaces.py --timing
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_fft_interfaces.py --check --timing
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_fft_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_fft_c_api -v
```

The focused fixture builds the production transform dependency closure. It
covers every generated method, direct native stateless references, independent
SciPy comparisons, ranks 1-15, type/normalization/orthogonalization combinations,
cropping/padding, reordered axes, empty/invalid layouts, C11/C++11 clients,
original native regressions, plan lifetime/reinitialization and threaded calls.
Two signal regression programs use temporary direct-provider imports to avoid
the unrelated modules imported by the public signal facade; their numerical
statements/assertions are unchanged. The facade itself is covered by the full
native suite.
The spectral regression also checks supplied and absent window coefficients.
Explicit native presence guards avoid a null-descriptor read observed with
gfortran 17.0.0 (20261129), `-O0 -fcheck=all -ftrapv`; the original source
reproduces that crash, while its `-O3` build passes. The guards preserve the
same native defaults and keep the checked fixture's diagnostics enabled.
The full `fpm test` suite remains required on the final state before merge/release.

The checked fixture uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; the optimized
fixture uses `-O3`. Both use `-std=f2018 -fimplicit-none
-Werror=implicit-interface`. C and C++ clients use `-std=c11`/`-std=c++11`,
`-Wall -Wextra -Werror`. The Windows validation compiler is GNU Fortran/GCC/G++
17.0.0 (20261129 experimental); Python references use Python 3.13.3, NumPy 2.2.6
and SciPy 1.15.3. The focused build contains 29 production sources. Subsequent
shape-comment corrections are checked against the compiled executable text
and do not require numerical recompilation.

Validation on this state: all 259 reusable-generator tests passed, all 12 FFT
interface tests passed in each profile, and the extra, advanced and cosine/DPSS
native window regression programs passed in both profiles. The full native
suite was not run for this bounded interface/forwarding change. Generator tests
can be repeated independently with:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools\cabi_generator\tests -v
```

FFTLog retains its existing MIT AND BSD-3-Clause provenance and notices; the
forwarding/interface code is original MIT glue. Existing algorithm references
in [CODE_PROVENANCE.md](../CODE_PROVENANCE.md) remain authoritative.
