# QMC array utilities through C and Python

Seven reviewed utilities call the existing native QMC algorithms. This batch
adds interface adapters and shape documentation. It also checks native sequence
indices, avoids an intermediate integer overflow, and uses defined bit shifts
for 64-bit Sobol direction updates. Mathematical algorithms are unchanged,
and no external implementation is imported.

## Shapes and storage

Samples have mathematical shape `(n,d)`: points are rows and coordinates are
columns. C buffers use contiguous Fortran column-major storage, so coordinate
`j` of point `i` is at `sample[i+n*j]` using zero-based indices. All buffers
and scalar output pointers must be valid and non-null, including empty arrays.
Buffers must not overlap. The total sample count must fit default integer.

[Generated explicit-shape wrappers](../src/c_api/generated/qmc_generated.f90),
[C header](../include/scifort_generated_qmc.h),
[reviewed bridge shapes](qmc_bridge_shapes.md), and
[manifest](../bindings/cabi_config/qmc.json) describe the boundary. Native
assumed-shape declarations remain in [qmc.f90](../src/stats/qmc.f90) and
[qmc_lloyd.f90](../src/stats/qmc_lloyd.f90).

| Python method under `api.qmc` | Inputs and outputs | Options |
| --- | --- | --- |
| `scale` | `sample(n,d)`, `lower(d)`, `upper(d)` -> `scaled(n,d)` | `reverse=False` |
| `discrepancy` | `sample(n,d)` -> scalar `value` | `method=1`, `iterative=False` |
| `update_discrepancy` | `x_new(d)`, `sample(n,d)`, scalar `initial_disc` -> scalar `value` | centered discrepancy only |
| `geometric_discrepancy` | `sample(n,d)` -> scalar `value` | `method=1`, `metric=1` |
| `van_der_corput` | explicit `state` -> `sequence(n)` | `base=2`, `start_index=0`, `scramble=False`, `n=1` |
| `random_cd` | explicit `state`, `sample(n,d)` -> `optimized(n,d)`, `n_accepted`, `n_performed` | `n_iters=10000`, `n_nochange=100` |
| `lloyd` | `sample(n,d)` -> `optimized(n,d)`, `n_iterations` | `tol=1e-5`, `maxiter=10` |

C symbol names are `scifort_qmc_<method>_f64`; see the header for argument
ordering. C callers supply every option. Logical flags accept exactly zero
or one. Python accepts actual booleans for those options.

Discrepancy method IDs are **1 CD, 2 WD, 3 MD, 4 L2-star**. Geometric method IDs
are **1 mindist, 2 mst** and metric IDs are **1 euclidean, 2 cityblock**. These
IDs are stable C ABI values. `mindist` follows native behavior and ignores
zero distances between coincident points; an entirely coincident sample fails.

The discrepancy update requires an `initial_disc` from centered discrepancy
with `iterative=True`; it appends `x_new` without recomputing that original
quantity. The adapter validates finiteness, but cannot verify how a supplied
initial discrepancy was obtained. Native zero-row/zero-coordinate update
behavior is retained. Ordinary discrepancy requires `n,d >= 1`; geometric
discrepancy requires `n >= 2, d >= 1`. Samples must lie in the unit cube.

Scaling permits empty extents and includes both support endpoints. Bounds must
be finite with `upper > lower`. Reverse scaling maps those bounds to `[0,1]`.
Lloyd optimization requires `d >= 2` and `n >= d+1`. Its triangulation and
convergence behavior remain those of the native SciFort implementation.

## State, errors and outputs

Both random routines use the existing caller-owned MRG32k3a codec:
`int64_t state[6]`, validated even for empty requests. Invalid serialized state
returns status 4 before outputs or state change. Unscrambled van der Corput
does not consume state. An empty sequence consumes no state, including when
scrambling is requested; this is an adapter-level SciFort extension relative
to the native helper's creation of permutations for an empty scrambled draw.
Nonempty requests require `start_index+n-1` to fit default integer and
`n < huge(default integer)` so the loop counter can finish without overflow. Scrambling
uses native digit permutations; it does not promise SciPy-identical streams.

Each scrambled van der Corput call creates permutations afresh from the supplied
state. Adjacent calls are not continuation chunks of one scrambled engine.
Use state snapshots to replay a complete request. Persistent Sobol and Halton
engines are outside this batch.

Optimizer counters are SciFort extensions. The optimizers copy input points into a distinct output and call the native
in-place procedure on that copy. Inputs remain unchanged; random-CD also
updates its explicit state. No hidden RNG or registry is introduced.

All Python methods return `ArrayResult(status, outputs)`; native numerical
failures remain visible as statuses and NaNs. Status meanings are:

| Status | Meaning |
| ---: | --- |
| 0 | success |
| 1 | invalid extent, shape, sample count or C logical flag |
| 2 | invalid method/metric, parameters, data or unsafe sequence index |
| 3 | native bounds rejection, where that method distinguishes it |
| 4 | invalid serialized RNG state |

Invalid C extents/flags and invalid serialized state leave all other outputs
unchanged. After entering the bridge, discrepancy scalar outputs start as NaN;
optimizer counters start at zero, and an optimizer output is copied from its
input before native validation. Native optimization errors can leave that
copy partially modified. Scaling retains native zero-initialized outputs on
native errors. A rejected van der Corput base/index leaves output unchanged.
Status 1/2 validations in the bridge before copying leave array outputs
unchanged. C callers must always inspect status before using outputs.

Python checks shapes, dtypes, state ownership and overlapping buffers before
calling C, accepting C-contiguous, Fortran-contiguous and strided read inputs.
It allocates or validates separate Fortran-contiguous output arrays. Method
IDs and native numerical statuses remain visible; broadcasting is not added.

## Example

Rebuild the development library after regenerating interfaces, then use:

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path, dll_directories=compiler_runtime_directories)
x = np.array([[0.1, 0.2], [0.4, 0.8], [0.7, 0.3], [0.9, 0.6]])
result = api.qmc.discrepancy(x)  # centered discrepancy
assert result.status == 0
print(result.outputs['value'])
rng = api.rng(12345)
sequence = api.qmc.van_der_corput(rng, n=8)
optimized = api.qmc.random_cd(rng, x, n_iters=100)
assert optimized.status == 0
print(optimized.outputs['optimized'])
```

## Validation

The Python suite compares discrepancy, scaling and geometric discrepancy with
SciPy and radical inverses with independent rational arithmetic. It exercises
empty calls, endpoints, NaN/infinity, invalid IDs/options, strided layouts,
shape/alias/ownership rejection, index overflow, explicit-state replay and
optimizer invariants. Separate Fortran clients compare all seven C entry
points with native calls and exact state advancement. C and C++ clients compile
against the generated header.

CMD commands for a complete checked binding-library build and focused tests:

```bat
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
set SCIFORT_QMC_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_qmc_c_api.py -v
set SCIFORT_QMC_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_qmc_c_api.py -v
```

The native/C agreement program is also an FPM target:

```bat
fpm test --target test_qmc_c_api --profile debug
```

These tests need NumPy, SciPy, gfortran, gcc and g++. Ordinary users of the
checked-in Python interface need no fparser installation. On Windows an
optional `SCIFORT_QMC_BASELINE` directory containing a compatible existing
`scifort.dll`, module files and `build.json` allows focused addon compilation.
Run checked and optimized baselines in separate Python processes. Optional
`SCIFORT_QMC_PYTHON` selects a generated `_generated.py` for focused checks;
its QMC metadata must match the checked-in group when that group is available.

### Recorded checks (Windows, 2026-12-04)

Compiler: Equation GNU Fortran 17.0.0 20260510 (experimental), with matching
gcc/g++ C and C++ clients. Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and the
pinned generator environment's fparser 0.2.5 were used. FPM is 0.12.0, alpha.

The final focused QMC checks used `-std=f2018 -fimplicit-none
-Werror=implicit-interface` with either `-O0 -g -fcheck=all -fbacktrace -ftrapv`
or `-O3`. Seven behavior tests passed in each profile; the full-owner test is
intentionally skipped for addon DLLs. A complete checked Python-library build
and full `Scifort` owner construction were also checked after adding the seven
interfaces. The final localized integer fixes do not alter interfaces or build
dependencies and were checked through focused builds rather than another full
library rebuild.

The existing `test/test_qmc.f90` regression was compiled with direct imports
of `scifort_qmc` and `scifort_sensitivity_analysis` in an ignored build copy;
its numerical assertions and reference data were unchanged. This bounds
regression coverage to QMC and sensitivity dependencies without compiling the
entire `scifort_stats` facade. Its checks include the 21,201-dimensional,
64-bit Sobol references. The new FPM target's same native/C agreement program
was compiled and run directly by the Python tests, including maximum valid
van der Corput indices, rejected overflowing ranges and 64-bit Sobol points.

The generator suite passed 157 tests. After the audit-only table optimization,
all 16 affected audit tests passed again. The unified 984-artifact pipeline and
the public-API report were regenerated and checked for reproducibility. Audited
syntax projections remain isolated from numerical compilation and wrapper
generation.

The root command `fpm test --target test_qmc_c_api --profile debug` started a
cold whole-library compilation and was stopped to avoid duplicating the full
binding-library compilation. Its target was not run through FPM in this check;
the equivalent native/C program passed the direct checked and optimized builds.
The full numerical suite was not rerun: changes are limited to the QMC module,
new interface adapters and isolated generator/audit tooling. Linux and macOS
were not available for local validation.
## Persistent engines

Sobol, Halton and Latin-hypercube owners are documented separately in
[Persistent QMC engines](qmc_engines_c_api.md).
