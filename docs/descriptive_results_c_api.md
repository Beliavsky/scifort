# Mode, descriptive summaries and retained trimming arrays

`api.descriptive` adds four methods to its existing descriptive-statistics
interfaces. All accept real arrays of ranks one through fifteen and return
`ArrayResult(status, outputs)`. The numerical kernels are the existing native
summary and proportion-trimming engines. The reusable generator is unchanged.

| Method | Outputs | Options and defaults |
| --- | --- | --- |
| `mode` | `mode`, `count` | `axis=0`, `nan_policy="propagate"`, `keepdims=False` |
| `describe` | `nobs`, `minimum`, `maximum`, `mean`, `variance`, `skewness`, `kurtosis` | `axis=0`, `ddof=1`, `bias=True`, `nan_policy="propagate"`, `keepdims=False` |
| `trimboth` | `value` | Required `proportiontocut` in [0,0.5], `axis=0` |
| `trim1` | `value` | Required `proportiontocut` in [0,1], `tail="right"`, `axis=0` |

## Summary axes, numerical behavior and buffers

`mode` and `describe` support integer, negative, tuple and all-element (`None`)
axes. Empty tuples and `describe(keepdims=True)` are SciFort extensions. Whole
reductions without kept dimensions produce scalar-shaped arrays. Summary
outputs have the same logical shape; `count` and `nobs` use native-endian
NumPy `intc`, and other outputs use native-endian `float64`.

`mode` chooses the smallest value when counts tie. Under propagation, NaNs
form a category sorted after finite values and infinities; a tied non-NaN
category wins. Empty or all-omitted slices produce NaN with count zero.
`describe` rejects empty inputs. It retains native Fisher excess kurtosis,
variance adjustment and skew/kurtosis bias corrections. In particular,
`ddof` greater than a slice's observation count can produce negative variance;
this existing native behavior differs from some SciPy paths.

For `describe(nan_policy="omit")`, a NaN anywhere in the packed input activates
finite-value masking across all slices. Thus infinity removal can depend on
whether another slice contains a NaN. Calling the native matrix routine once
preserves this existing behavior; the facade does not independently filter each
slice. `nan_policy="raise"` rejects NaNs before native error-stop paths.

An `out` dictionary must contain every named output, with exact shape and dtype,
writable Fortran-contiguous buffers, disjoint from inputs and each other.
Successful calls preserve their identities. Call-level errors preserve all
supplied output buffers together, including integer counts.

```python
import numpy as np

# api = Scifort(library_path)
x = np.array([[1., 3.], [1., 4.], [2., 5.], [4., 6.]])
r = api.descriptive.mode(x)
assert r.status == 0
np.testing.assert_array_equal(r.outputs["mode"], [1., 3.])
np.testing.assert_array_equal(r.outputs["count"], [2, 1])
d = api.descriptive.describe(x, axis=None)
assert d.outputs["nobs"] == 8
np.testing.assert_allclose(d.outputs["mean"], 3.25)
```

## Retained trimming arrays

Trimming accepts one integer axis, including negative axes, or `None` to
flatten in Python C order. Tuple axes and `keepdims` are not supported. For a
nonempty input with selected extent `n`, let `cut=floor(proportiontocut*n)`.
`trimboth` retains `n-2*cut` values; `trim1` retains `n-cut`. `tail="left"`
removes the smallest values; `"right"` removes the largest. Fractions must be
finite. There is no NaN-policy option: sorting places NaNs last, and they can
therefore be retained or removed according to the tail.

Results are sorted along the selected axis. SciPy's partition-based output
ordering is unspecified, so equality comparisons should sort its result.
Empty input arrays preserve their shape, including nonzero extents on other
axes; `axis=None` instead returns an empty vector. This native convention can
differ from SciPy `trim1`, which can reduce another extent of an empty input.

Allowing an empty result at `trimboth(proportiontocut=0.5)` for even lengths
is a **SciFort extension**: SciPy 1.15.3 and the native nonempty-input path
reject that case. The bridge allocates the valid empty result directly.
An odd length retains its central value. `trim1(proportiontocut=1)` returns
an empty selected extent. A single `out={"value": buffer}` obeys the same
shape/dtype/alias rules as other descriptive methods.

```python
t = api.descriptive.trimboth(x, 0.25)
assert t.outputs["value"].shape == (2, 2)
np.testing.assert_array_equal(t.outputs["value"], [[1., 4.], [2., 5.]])
assert api.descriptive.trim1(x, 1.).outputs["value"].shape == (0, 2)
```

## C and raw Python contracts

[The generated header](../include/scifort_generated_descriptive_results.h)
declares four stable `scifort_descriptive_*_slices_f64` symbols. All use
caller-owned explicit-shape arrays with column-major layout. Observation
buffers have shape `(n_obs,n_slices)`. Summary buffers have extent `n_slices`;
trimming buffers have shape `(n_keep,n_slices)`. Counts use C `int` and other
values C `double`. Pass non-null valid storage even for empty arrays; the
explicit-shape ABI does not validate null pointers or memory capacities.
Input/output buffers and separate output buffers must not overlap.
Extents and the total observation count must fit a default Fortran integer;
the Python facade checks this before packing.

Status 0 means success, 1 invalid dimensions/options, 2 rejected input NaNs,
and 3 a staged native result does not match the declared output extent. Errors
preserve caller outputs. Successful numerical NaNs retain status zero.
NaN rejection applies only to summaries. NaN policies
are 0 propagation, 1 omission and 2 rejection; `bias` is 0 corrected or 1 biased;
`tail_code` is 1 left or 2 right. `describe` requires both input extents positive;
other methods permit zero extents. Mode also requires `n_obs < huge(C int)`.

`api.descriptive_slices` exposes the raw column methods. Raw summary names
include `mode_value`, `count_value` and `mean_value`; the facade maps them to
the names above. Raw trimming callers must supply the exact `n_keep` argument
(its generated Python default is zero). The facade computes it automatically.
An incorrect declared length returns status 3 before caller outputs are copied;
the declared buffer must still be valid for its stated extent.

[Reviewed structured shape contracts](descriptive_results_shapes.md) cover
these four bridges. Readable argument documentation also covers 79 native
summary/trimming procedures, including private helpers. Their executable
statements are unchanged; split declarations only attach individual comments.

## Focused validation and limits

From CMD:

```bat
set SCIFORT_DESCRIPTIVE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_descriptive_results_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_descriptive_results_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked ABI library/client flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`;
optimized flags are `-O3`. Both add `-std=f2018 -fimplicit-none
-Werror=implicit-interface`. C11/C++11 clients use `-Wall -Wextra -Werror`.
The focused build contains eighteen sources, including earlier descriptive
adapters; tests exercise previous interfaces, all four new methods, SciPy
references, ranks 1..15, layouts, empty arrays, rejection, buffer identities,
capacity canaries and native/C agreement. Original native summary and
proportion-trimming reference programs retain all assertions.

On Equation GNU Fortran 17.0.0 (20261129 experimental), the unchanged original
rank-15 native summary regression aborts when its summary module is compiled
with `-ftrapv`. This was reproduced using the pre-change source. That standalone
regression compiles the module locally without `-ftrapv`, retaining bounds and
other runtime checks; the ABI library and all new clients retain `-ftrapv`.
The compiler/runtime cause is not established. The C/Python paths pack inputs
into rank-two native calls and do not encounter this high-rank forwarding path.

Local results on Windows, 2026-12-09, with Equation GNU Fortran/GCC/G++
17.0.0 (20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Checked integration, with standalone native exception above | 19 tests passed |
| Optimized integration | 19 tests passed |
| Generated pipeline consistency | 1,203 artifacts checked |
| Native/C/C++ callers | Passed in both profiles |
| Documentation Python examples | Passed |
| Native source comparison | Four files retain identical executable tokens after declaration normalization |

Full `fpm test`, all-group shared-library construction, Linux and macOS are
outside this focused validation. Run the full suite before release or merge.
