# Persistent QMC engines

The generated [C header](../include/scifort_generated_qmc_engine.h) and Python
`api.qmc_engine` group wrap native Sobol, Halton and Latin-hypercube engines.
The implementation uses existing SciFort numerical routines and explicit
caller-owned RNG state. No process-wide registry or hidden RNG is introduced.

| Method ID | Native engine | Options used |
| ---: | --- | --- |
| 1 | Sobol | dimension 1..21201, scramble, bits 1..64 |
| 2 | Halton | dimension >= 1, scramble |
| 3 | Latin hypercube | dimension >= 1, scramble, strength 1 or 2 |

`bits` and `strength` are ignored for engines that do not use them. This first
engine interface does not expose native post-sampling optimization options;
the separate [QMC utilities](qmc_c_api.md) provide random-CD and Lloyd.

`scifort_qmc_engine_count_i64(handle, count, status)` queries the exact consumed
count through an `int64_t *` output. It does not sample, consume RNG or change
the engine. Sobol/Halton counts include skipped positions; LHS counts returned
points. Reset returns the count to zero. A null handle returns status 5 and
count zero. Python exposes this as the read-only `engine.num_generated`
property, returning a Python integer. The underlying native counter limits
remain unchanged; a 64-bit transport does not increase Halton/LHS capacity.

## Python ownership and sampling

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
state = api.rng(12345)
with api.qmc_engine_owner("sobol", 2, state, scramble=True, bits=30) as engine:
    points = engine.random_base2(5)  # shape (32, 2)
    engine.reset()
    repeated = engine.random_base2(5)  # identical scrambled sequence
```

Use `"halton"` or `"latin_hypercube"` for the other engines. `random(n)`
advances the engine and returns an `(n,d)` float64 array. Optional `out=` supplies
a writable Fortran-contiguous buffer of that shape. `random_base2(m)` is Sobol
only, accepts m in 0..30, and requires the cumulative count after the draw to
be a power of two. `fast_forward(n)` skips Sobol/Halton positions; it is
unsupported for Latin hypercubes. Sobol skipping currently takes time
proportional to the number of skipped points.

`reset()` retains engine scrambling and does not rewind the external stream.
For Sobol and Halton this replays the same sequence. Latin-hypercube draws are
independent designs; reset only resets their count. To reproduce an LHS draw,
restore the external RNG snapshot as well. Strength-two LHS requires n=p**2
for a prime p and d<=p+1. Even unscrambled LHS uses RNG for permutations.

Owners support `close()` and context managers, retain their library, serialize
calls against destruction and reject calls after close. Copying and pickling
owners is prohibited. The supplied state must belong to the same library
instance. Retaining an engine also retains that state. Do not concurrently
share one external RNG between engines without caller synchronization.

## C buffers and lifetime

Create into a null `void *` slot; failure leaves it null. Borrow the resulting
handle for calls, then pass its address to destruction. Destruction nulls the
slot and accepts an already null slot. A copied pointer is a borrowed alias;
destroying the owner invalidates every alias. C callers must serialize calls
and destruction, supply valid pointers and avoid stale or wrong-type handles.
The API cannot validate arbitrary nonnull pointers.

Sampling accepts n and d explicitly, writes n*d doubles in Fortran column-major
order, and requires d to equal the engine dimension. Point i, coordinate j is
at `sample[i + n*j]` with zero-based C indices. `m=-1` requests ordinary
sampling; m>=0 requests Sobol base-two sampling and n must equal 2**m. Output,
state, status and handle storage must be valid and disjoint. Follow the
generated header's buffer rules even for zero extents.

| Status | Meaning |
| ---: | --- |
| 0 | Success |
| 1 | Invalid extent, sample shape or logical flag |
| 2 | Invalid options, exhausted counter/sequence, or unsupported operation |
| 4 | Invalid serialized RNG state |
| 5 | Null handle |
| 6 | Owner allocation failure |

State validation occurs before native calls, including deterministic or empty
requests. Sobol/Halton allow empty ordinary draws; LHS requires n>=1. Bridge
sampling errors fill valid output extents with NaNs; failures rejected by the
generated extent/flag/state guards leave output buffers untouched. Invalid
requests do not advance counters or consume RNG. Native internal allocation
failures are not comprehensively converted to status codes; status 6 covers
the outer owner allocation only.

Halton/LHS cumulative counts are limited to the native default integer maximum.
Sobol uses a signed 64-bit counter and also enforces its configured bit depth;
bits=64 does not allow a count beyond the signed maximum. Overflow is rejected
before integer addition, sampling or RNG consumption.

## Focused validation

`test/test_qmc_c_api.f90` compares all three engines with native calls, including
serialized RNG equality, null destruction and counter boundaries. The Python
QMC test module adds SciPy unscrambled sequence references, split draws,
reset/skip, scrambled replay, LHS strata and strength-two cell occupancy,
ownership and output-error checks. Its C fixture compiles as both C and C++.
Use `python -m unittest discover -s bindings/python/tests -p test_qmc_c_api.py -v`
with a built library, or run the native FPM target `test_qmc_c_api`.

### Local checks (2026-12-05)

On Windows, GNU Fortran 17.0.0 20260510 (experimental) passed ten focused tests
in each profile; one complete-library constructor test was skipped in addon
mode. The native agreement program and C/C++ clients passed in both profiles.
Debug flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized used `-O3`.
Both used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The exact focused CMD invocation used the unchanged native dependency DLL and
compiled the changed QMC sources and both bridge modules into an addon DLL:

```bat
set SCIFORT_QMC_BASELINE=C:\fortran\scifort\build\python-bindings\8560a7a140252687
set SCIFORT_QMC_PYTHON=C:\fortran\scifort\build\qmc-focused-python\_generated.py
python -m unittest discover -s bindings/python/tests -p test_qmc_c_api.py -v
```

Optimized checks used baseline `a29a106d8c8cf97e` in a separate Python process.
These cache paths are local validation artifacts, not required installation
paths. Ordinary runs without these environment variables build the complete
library from its checked-in dependency plan.

The existing QMC/sensitivity regression also passed debug and optimized builds.
As in the prior utility batch, an ignored copy replaced only the umbrella
`scifort_stats` import with direct QMC/sensitivity imports; numerical assertions
and reference data were unchanged. The full numerical suite and the FPM driver
were not rerun for this bounded QMC change. Linux/macOS were unavailable.
The unified generator and audit reports were regenerated and checked.


Distribution samplers, Poisson-disk owners and integer mapping are described
in [QMC sampler interfaces](qmc_samplers_c_api.md).
