# Generated state-space and discretization interfaces

The [owned model interfaces](lti_models_c_api.md) build continuous/discrete
objects around these representations, with shared handles across providers.

The [LTI frequency guide](lti_frequency_c_api.md) covers frequency/Bode sweeps
and reusable MIMO frequency plans built from these representations.

Five providers expose 34 raw C/Python methods for 32 native procedures:

| Python group | Methods | Coverage |
| --- | ---: | --- |
| `signal_state_space` | 12 | TF/SS/ZPK conversions, numerator output rows and complex gains |
| `signal_tf_normalize` | 8 | Real/complex coefficient combinations, vectors and output rows |
| `signal_abcd_normalize` | 3 | Real, complex and integer specializations of native class inputs |
| `signal_cont2discrete` | 10 | State-space, TF and ZPK discretization |
| `signal_matrix_exp` | 1 | Native complex Pade matrix exponential (SciFort extension) |

The [forwarding recipes](../bindings/cabi_config/forwarding) select native
procedures, record fields, polymorphic types and capacities. The
[C policies](../bindings/cabi_config) and [Python policy](../bindings/cabi_config/python.json)
generate explicit-shape Fortran adapters, C headers and NumPy/ctypes methods.
Class descriptors and allocated records remain inside Fortran. The generator
contains no SciFort numerical algorithms or project-specific type names.

## Python convenience methods

`api.signal` provides `tf2ss`, `ss2tf`, `zpk2ss`, `ss2zpk`, `normalize`,
`abcd_normalize`, `cont2discrete` and `matrix_exp_pade`. These methods choose
capacities and return cropped, independently owned arrays or tuples.

```python
A, B, C, D = api.signal.tf2ss([0.2, 1.0], [1.0, 3.0, 2.0])
Ad, Bd, Cd, Dd, dt = api.signal.cont2discrete((A, B, C, D), 0.1)
b, a = api.signal.ss2tf(Ad, Bd, Cd, Dd, input=0)
z, p, k = api.signal.ss2zpk(Ad, Bd, Cd, Dd, input=0, output=0)
```

Facade channel indices are zero-based; raw methods retain native one-based
indices. `ss2tf` returns one numerator row per output. The `output` selection
in `ss2zpk` and the matrix-exponential helper are SciFort extensions.
Complex-gain overloads are SciFort extensions to SciPy's real-gain contract.
SciFort preserves these gains even for real or conjugate-paired root sets;
SciPy 1.15.3 can discard the imaginary gain in its ZPK-to-TF conversion.

`cont2discrete` accepts a TF pair, ZPK triple or state-space quadruple and
returns the corresponding result tuple followed by the interval. Methods are
`zoh`, `foh`, `gbt`, `bilinear`, `euler`, `backward_diff` and `impulse`;
native aliases `tustin` and `forward_diff` are retained. `gbt` requires `alpha`
in [0,1]. The interval must be finite and positive. Impulse invariance requires
zero direct feedthrough. TF/ZPK conversions retain native polynomial/root
conditioning and properness requirements.

`normalize` returns `(b,a)`, using descending powers, a monic denominator and
the native leading-numerator-column trimming threshold. Vector input returns
a vector numerator; matrix input retains output rows. The raw result also
reports `out_trimmed`. Native static-gain TF conversion uses one dummy zero
state; the facade preserves that representation.

ABCD normalization infers omitted matrices and fills missing values with zeros.
Its Python keywords are lowercase `a,b,c,d`, following the native API;
SciPy uses uppercase matrix keywords.
`None` means absent. A present empty array still contributes its extents to
native dimension inference. For example, an empty `(0,0)` A and a `(1,1)` D
can represent a system with no states. Nonempty matrices must satisfy the
inferred dimensions. Native declarations document the inference order and
presence requirements. The facade promotes mixed real/complex inputs; a raw
integer specialization is also available.

## C and raw Python contract

Include a generated provider header or the [aggregate header](../include/scifort_generated.h).
Arrays use column-major order and caller-owned storage. Complex values use
interleaved binary64 real/imaginary components; descriptors and native record
layouts never cross C. Distinct buffers must not overlap. Raw Python validates
dtype, layout, presence and overlap, and accepts the existing `out` mapping
for caller-owned output arrays.

Record outputs use capacities plus `out_<field>_used<axis>` extents. Capacity
0 is allowed, but does not request a successful sizing-only call. Read results
only after status 0. Status 9 reports invalid transport or insufficient capacity;
used extents can then report required capacity. Native status 1 means invalid
input; native status 2 means numerical failure where the provider distinguishes
it. Generated adapters preserve native failure behavior.

The matrix-exponential helper retains its native status argument `info`: 0
means success, 1 means native failure, and 9 means bridge/transport failure.
Its used extents are `exp_matrix_used1` and `exp_matrix_used2`.

Optional arrays have separate integer presence flags in C. Absent and
present-empty arrays are different calls. ABCD forwarding uses explicit
presence branches before constructing native class descriptors. Its numerical
implementation is unchanged.

## Focused validation

[Integration tests](../bindings/python/tests/test_state_space_c_api.py) exercise
all raw methods against SciPy, ABCD presence masks and empty matrices, failures,
capacities, layouts, complex inputs, channel selection, discretization methods,
independent concurrent calls and strict C11/C++11 clients. Checked and optimized
builds use the generated dependency closure. Native arithmetic is unchanged;
reviewed procedures are recursive for overlapping independent foreign calls.

Generated shape contracts:
[state space](signal_state_space_shapes.md),
[TF normalization](signal_tf_normalize_shapes.md),
[ABCD normalization](signal_abcd_normalize_shapes.md),
[discretization](signal_cont2discrete_shapes.md),
[matrix exponential](signal_matrix_exp_shapes.md).
