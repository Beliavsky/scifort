# Distribution score batch interfaces

These six methods are SciFort extensions exposing existing native log-density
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

## Native and C interfaces

The [native bridge](../src/c_api/score_batch_bridge.f90) contains six assumed-shape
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
python -m unittest discover -s bindings\python\tests -p test_score_batch.py -v
fpm test --profile debug --target test_score_batch
```

The Python test module normally builds checked and optimized libraries. On
Windows, `SCIFORT_SPECIAL_BASELINE` can point to a compatible existing build
with `build.json`, modules and `scifort.dll`, compiling only the new adapters.
Tests compare all six native/bridge/C paths exactly, compare log values and
finite-difference derivatives with independent SciPy references, and enumerate
finite-population probabilities and scores using rational arithmetic. They
also cover central/normal-limit identities, invalid and guarded inputs,
continuation, shapes, output aliases, storage layouts, empties and C11/C++17
clients.

Validation on 2026-12-04 passed all nine integration test methods in both
checked and optimized Windows builds, including the Python examples and
compiled C11/C++17 clients. The compiler was Equation gfortran
17.0.0 20260510 (experimental). Checked flags were
`-O0 -g -fcheck=all -fbacktrace`; optimized flags used `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. These tests compiled
the new adapters against compatible cached dependencies using
`SCIFORT_SPECIAL_BASELINE`.

The complete 17-source dependency closure was also compiled afresh with
Windows WinLibs gfortran 16.2.0 r3 and the same gfortran 17, each with `-O0 -g`
and `-O3`, plus `-fcheck=all -fbacktrace -std=f2018 -fimplicit-none
-Werror=implicit-interface`. Each executable successfully ran
`test/test_score_batch.f90`. Linux gfortran 14.2 and 16.2 passed the same test
through Compiler Explorer using the checked flags. macOS was not tested.

The pipeline generated 980 artifacts. After the final comment/guard review,
the four score artifacts were regenerated and checked independently; the
pipeline dependency resolver refreshed the two changed source hashes while
verifying that source order, module providers and dependency edges were
unchanged. Final source hashes, existing generated API classes, local links,
ASCII/line limits, whitespace and unattended-test input checks were reviewed.

This focused scope covers the six new interfaces and their dependencies.
Numerical kernels, shared Python packer/runtime and generator templates were
unchanged. The full `fpm test` suite remains a pre-merge/CI requirement.
