# Distribution score batch interfaces

These fifteen methods are SciFort extensions exposing existing native log-density
or log-mass derivatives through native array procedures, explicit-shape C
wrappers and NumPy broadcasting. Numerical algorithms are unchanged.

| Python method on `api.score` | Inputs in native order | Numerical outputs |
| --- | --- | --- |
| `ncf` | `x, dfn, dfd, nc` | `logf, ddfn, ddfd, dnc, dx` |
| `nct` | `z, df, nc` | `logf, ddf, dnc, dz` |
| `ncx2` | `x, df, nc` | `logf, ddf, dnc, dx` |
| `skellam` | `k, mu1, mu2` | `logf, dmu1, dmu2` |
| `nchypergeom_fisher` | `count, m, n, draws, odds` | `logf, dodds` |
| `nchypergeom_wallenius` | `count, m, n, draws, odds` | `logf, dodds` |
| `gausshyper` | `q, a, b, c, z` | `logf, da, db, dc, dz_shape, dq` |
| `genhyperbolic` | `z, p, a, b` | `logf, dp_shape, da, db, dz` |
| `geninvgauss` | `z, p, b` | `logf, dp_shape, db_shape, dz` |
| `norminvgauss` | `z, a, b` | `logf, da, db, dz` |
| `landau` | `z` | `logf, dz` |
| `ksone` | `x, n` | `logf, dx` |
| `kstwo` | `z, n` | `logf, dz` |
| `kstwobign` | `z` | `logf, dz` |
| `irwinhall` | `x, n` | `logf, dx` |

Every result also includes `point_status`. The methods return `ArrayResult`
with call-level `status=0` and an `outputs` dictionary. All numerical outputs are
binary64. `point_status` uses native C integers: zero if no output for that point
is NaN, one otherwise. Infinities alone do not imply failure. An invalid point
does not stop evaluation of later points. This flag does not certify accuracy or
convergence of a finite native result.

## Mathematical and numerical contract

The continuous inputs are standardized observations. There is no implicit
`loc`/`scale` adjustment or chain rule. `dx` and `dz` differentiate the
standardized observation, and the other outputs differentiate the parameter
named after `d`. Density derivatives at unsupported points are not inferred
from ordinary PDF endpoint values. In particular, `ncf` and `ncx2` require a
finite positive `x`; their lower endpoints produce NaNs. Degrees of freedom
are positive; noncentralities are nonnegative for F/chi-square and finite real
for t. Native t behavior at positive infinite degrees of freedom is the normal
limit, with zero `ddf`.

Skellam uses an unshifted integer-valued real observation and positive finite
Poisson means. The finite-population families use unshifted integer-valued real
counts, positive integer-valued real population `m`, integer `n,draws` in `[0,m]`
and positive finite `odds`. Their native support, invalid-parameter, tail and
numerical limitations remain applicable. For an impossible count, a log mass of
negative infinity and a NaN score yields `point_status=1`.

The new adapters add guards before native integer conversions/workspace
arithmetic. Guard rejection fills all numerical outputs for that point with NaN:

- F/chi-square mixture indices must satisfy both `h+100001 < H` and
  `h+10*sqrt(max(1,h))+21 < H`, where `h=nc/2` and `H=huge(0)`.
- Skellam requires a finite observation. For valid positive finite means, the
  conservative integer-recurrence guard is
  `abs(k)+2*sqrt(mu1*mu2) <= sqrt(H)-4`, evaluated without forming a potentially
  overflowing product. This is an adapter capacity limit, not mathematical
  support. Invalid native mean parameters still return native NaNs.
- Wallenius requires finite counts to satisfy `abs(count) <= H` and finite
  `draws < H`, protecting its count conversion and arrays with bounds `0:draws`.
- Both finite-population families require finite `m < H`, leaving room for
  terminal native support-loop increments.

These are integer-safety checks, not memory or execution-time budgets. Large
valid finite-population problems can still require substantial resources. The
underlying algorithms and their existing accuracy limits are unchanged.

## Specialized distribution contracts

The nine additional score methods are SciFort extensions. They expose native
standardized derivatives without differentiating an integer shape or applying a
location/scale chain rule. `gausshyper` differentiates the observation `q` as
`dq` and its tilt parameter `z` as `dz_shape`. In the other new families, `dx`
or `dz` differentiates the observation. The four scalar derivative functions
(`ksone`, `kstwo`, `kstwobign`, `irwinhall`) are paired with their native log-PDF
in the batch adapter; all methods consequently return `logf` and named scores.

| Family | Native score domain and conventions |
| --- | --- |
| `gausshyper` | `0 < q < 1`, finite `a,b > 0`, finite `c`, finite `z > -1`. |
| `genhyperbolic` | Finite `p,a,b`, `a > 0`; ordinary density permits `abs(b)=a` when `p < 0`, but derivatives at this boundary are NaN. Interior scores require `abs(b) < a`. |
| `geninvgauss` | Finite `p`, positive finite `b`, finite `z > 0`. |
| `norminvgauss` | Finite `a,b`, `a > 0`, `abs(b) < a`, finite observation. |
| `landau` | Finite observation; native left, central and right representations and their accuracy limits apply. Native nonfinite observations give `logf=-inf` and a NaN derivative. |
| `ksone` | Finite observation in `(0,1)`, positive integer-valued real `n`. Native interior knots give a NaN derivative (except the `n=1` uniform special case). |
| `kstwo` | Finite observation in `(0.5/n,1)`, positive integer-valued real `n`. The derivative uses the native finite-difference method, retaining its knot, cancellation and accuracy behavior. |
| `kstwobign` | Positive finite observation. Nonpositive/nonfinite observations are rejected before native series evaluation. |
| `irwinhall` | Finite observation in `(0,n)`, positive integer-valued real `n`. Native B-spline knot conventions are retained; for example, `n=2,x=1` returns a zero score even though the mathematical density has a cusp. |

For the three integer-shape families, the adapters require
`1 <= n <= huge(0)-3` and `n == aint(n)` before calling native validators that
use integer `floor`/`int` or automatic arrays. Nonfinite observations and invalid
shapes fill all outputs with NaN. Finite out-of-support observations otherwise
retain the separate native log-PDF and score results.

Additional quadrature-capacity guards apply before native evaluation. Positive
Gauss-hypergeometric beta shapes must be at least `64/huge(1.0_dp)`, a
conservative guard for the native truncation expression `55/(pi*min(a,b,1))`.
The Bessel score guard reviews both normalizing and observation arguments for
generalized hyperbolic, the shape argument for generalized inverse Gaussian,
and the observation argument for normal inverse Gaussian. For a finite positive
Bessel argument `v` and finite order `nu`, it bounds the native quadrature using:

- `o = abs(nu)+1` to cover neighboring orders;
- `t = max(100, asinh(o/v)+10, log(2/min(v,1))+10)`;
- `w = min(0.5, 4/sqrt(max(1,hypot(v,o))))`;
- `v >= 2/huge(1.0_dp)`, a representable `o/v`, and
  `t/w < huge(0)-1`.

Calls needing only argument derivatives can use the native asymptotic path
when `v >= max(12,0.5*o*o+8)` without this quadrature count. These are
conservative adapter capacity restrictions, not new mathematical support
boundaries or error estimates. A rejected point receives NaNs and does not
prevent later points from running. Native finite values retain their existing
numerical limitations; a zero point flag is not a convergence guarantee.

## Python interface

Create `api = Scifort(path_to_library)` as described in the
[Python binding guide](../bindings/python/README.md). Inputs use NumPy batch
broadcasting; scalar inputs produce zero-dimensional outputs. There are no
event axes for these methods. Empty broadcast batches are accepted. Each
extent, flattened count and rank must fit the existing binding limits (C int
counts, rank at most 15). Native slice order is Fortran order.

```python
import numpy as np

result = api.score.ncx2(np.array([[1.], [3.]]), df=5., nc=[0., 2., 4.])
assert result.outputs['logf'].shape == (2, 3)
assert np.all(result.outputs['point_status'] == 0)

result = api.score.nchypergeom_fisher([1., 2., 3.], m=14., n=6., draws=5., odds=1.5)
assert result.outputs['dodds'].shape == (3,)

out = {'logf': np.empty(3), 'dmu1': np.empty(3), 'dmu2': np.empty(3),
       'point_status': np.empty(3, dtype=np.intc)}
result = api.score.skellam([-1., 0., 1.], 3., 2., out=out)
assert result.outputs['logf'] is out['logf']
```

Optional `out` maps any subset of output names to writable, aligned,
native-endian, C- or Fortran-contiguous arrays with exact broadcast shape.
Numerical arrays require `float64`, flags require `intc`. Inputs can be strided
or byte-swapped. Outputs must be disjoint from original inputs and other
outputs. Python rejects shape, dtype, rank, capacity and storage errors before
native evaluation and preserves caller buffers. It raises `ValueError` for
nonzero call-level status. Raw generated access is `api.score_batch`.

```python
result = api.score.gausshyper([.2, .4, .7], 2., 3., .7, .5)
assert result.outputs['dq'].shape == (3,)
assert result.outputs['dz_shape'].shape == (3,)

result = api.score.genhyperbolic([[.2], [.4]], [-.5, .7], 2.5, .3)
assert result.outputs['dp_shape'].shape == (2, 2)

result = api.score.irwinhall([.3, 1.7], 2.)
assert np.all(result.outputs['point_status'] == 0)
```

## Native and C interfaces

The [native bridge](../src/c_api/score_batch_bridge.f90) contains fifteen assumed-shape
subroutines with full original procedure names and trailing shape comments.
Every array has shape `(nbatch)`, `nbatch >= 0`, and lengths must fit default
integer. [Structured shape contracts](score_batch_bridge_shapes.md) are checked
against the [manifest](../bindings/cabi_config/score_batch.json).

The [generated explicit-shape wrappers](../src/c_api/generated/score_batch_generated.f90)
and [C/C++ header](../include/scifort_generated_score_batch.h) expose
`scifort_<native-procedure>_batch_f64`, beginning with `int nbatch` by value.
Input pointers, numerical output pointers, `point_status` and call-level
`status` follow in native argument order. Use the generated header for exact
signatures. Arrays use contiguous, aligned, disjoint caller-owned storage.
Pointers must be valid, nonnull and adequately sized even for empty calls.
These thin adapters do not inspect arbitrary C pointer validity.

Call-level status zero means the batch was processed. One rejects invalid
shapes/lengths before output writes. Empty calls return zero without changing
outputs. Existing C symbols are unchanged; no Fortran descriptors, hidden
state or compiler-dependent data cross the ABI.

## Focused validation

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test*score_batch.py -v
fpm test --profile debug --target test_score_batch
fpm test --profile debug --target test_specialized_score_batch
```

The Python test module normally builds checked and optimized libraries. On
Windows, `SCIFORT_SPECIAL_BASELINE` can point to a compatible existing build
with `build.json`, modules and `scifort.dll`, compiling only the new adapters.
Tests compare all fifteen native/bridge/C paths exactly, compare log values and
finite-difference derivatives with independent SciPy references, and enumerate
finite-population probabilities and scores using rational arithmetic. They
also cover central/normal-limit identities, invalid and guarded inputs,
continuation, shapes, output aliases, storage layouts, empties and C11/C++17
clients.

The focused scope includes the original six score methods, the nine specialized
methods, their dependencies and the shared score-test build fixture. Native
numerical kernels, shared Python packer/runtime and generator templates are
unchanged. The full `fpm test` suite remains a pre-merge/CI requirement.

Validation on 2026-12-04 passed all 18 focused Python test methods (the original
nine and nine specialized tests) in checked and optimized Windows builds.
Expanded nonfinite-parameter cases and the final extreme-order guard were also
retested in both profiles after review. Tests used NumPy 2.2.6 and SciPy 1.15.3.
The shared-library compiler was Equation gfortran 17.0.0 20260510 (experimental),
with `-O0 -g -fcheck=all -fbacktrace` and `-O3` profiles, both adding
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. Compatible cached
numerical dependencies were selected using `SCIFORT_SPECIAL_BASELINE`.

The complete 27-source dependency closure was compiled afresh with Windows
WinLibs gfortran 16.2.0 r3 and the same gfortran 17, each at `-O0 -g` and `-O3`,
with `-fcheck=all -fbacktrace -std=f2018 -fimplicit-none
-Werror=implicit-interface`. Each build successfully executed
`test/test_specialized_score_batch.f90`. Linux gfortran 14.2 and 16.2 passed
that test through Compiler Explorer using the checked flags. Actual macOS
execution and the full FPM suite were not run.

Generation uses the normal pipeline:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
```

The independent score-manifest check is:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\generate.py bindings\cabi_config\score_batch.json --check
```

The pipeline generated 980 artifacts and all 643 registered source hashes
matched. The independent four-artifact score check passed. The final generated
score metadata matched the metadata exercised by the focused tests; the six
existing score specifications/methods and other generated API classes were
unchanged. Original bridge bodies, numerical kernels and shared Python packing
and runtime code were preserved. Local links, ASCII/Fortran line limits,
whitespace and unattended-test input checks passed.
