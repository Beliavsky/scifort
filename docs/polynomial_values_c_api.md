# Orthogonal-polynomial evaluation interfaces

Forty-six generated interfaces call existing native evaluators: scalar/bulk
calls for 16 real families and bulk calls for the 14 families with native complex
support. Native numerical bodies and generator implementation are unchanged.

`api.polynomial_values` contains all real scalar methods below and their `_array`
forms. `api.complex_polynomial_values` contains the supported complex `_array`
forms. Complex scalar arguments can be supplied in length-one arrays.

| Methods | Argument order | Native complex support |
| --- | --- | --- |
| `eval_legendre`, `eval_laguerre` | `(n,x)` | Yes |
| `eval_jacobi` | `(n,alpha,beta,x)` | Yes |
| `eval_gegenbauer`, `eval_genlaguerre` | `(n,alpha,x)` | Yes |
| `eval_hermite`, `eval_hermitenorm` | `(n,x)` | No |
| `eval_chebyt`, `eval_chebyu`, `eval_chebyc`, `eval_chebys` | `(n,x)` | Yes |
| `eval_sh_legendre`, `eval_sh_chebyt`, `eval_sh_chebyu` | `(n,x)` | Yes |
| `eval_sh_jacobi` | `(n,p,q,x)` | Yes |
| `assoc_laguerre` | `(x,n,k=0.0)` | Yes |

All methods return `ArrayResult(status, outputs)` with output `value` and accept
keyword-only `out=`. Scalar results are zero-dimensional float64 NumPy arrays;
real bulk results are float64 and complex results complex128. For bulk calls,
all array inputs have rank one and matching length `count >= 0`. Empty arrays
are valid. Degrees are integer inputs, not real-valued analytic continuation
parameters. Parameter arrays remain real even when x and value are complex.

Bulk parameters are paired element by element, without scalar broadcasting.
The associated-Laguerre k parameter is an exception: it is one uniform real
scalar per batch and defaults to 0 in Python. Its x and n inputs are arrays.
For an empty degree array use `np.empty(0,dtype=np.intc)` rather than an untyped
empty list. Repeat other scalar parameters explicitly when evaluating a batch.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
n = np.array([0, 1, 4, 7], dtype=np.intc)
x = np.array([-0.3, 0.2, 0.5, 0.9])
result = api.polynomial_values.eval_legendre_array(n, x)
assert result.status == 0
values = result.outputs["value"]

result = api.complex_polynomial_values.eval_jacobi_array(
    n, np.full(n.shape, 0.2), np.full(n.shape, 1.3), x+0.2j)
assert result.status == 0

# Argument order follows assoc_laguerre; k=0 is supplied by Python.
result = api.polynomial_values.assoc_laguerre_array(x, n)
assert result.status == 0
```

## Native degree and parameter contracts

Nonnegative integer degrees are supported. Negative degrees produce native NaN
with call status 0; noninteger degrees are rejected by Python. This preserves
SciFort's polynomial API rather than exposing SciPy's broader noninteger-degree
continuations. Degrees above 1073741823 are rejected as call-level errors. This
conservative common bound prevents overflow in native integer expressions such
as n+k in shifted-Jacobi normalization when k approaches n. It is an arithmetic
bound, not a practical computation-time guarantee for large degrees.

Arguments x must be finite; real arguments need not lie inside the usual
orthogonality interval. Native parameter restrictions are:

| Family | Restriction |
| --- | --- |
| Jacobi | Finite alpha and beta, each greater than -1 |
| Gegenbauer | Finite alpha greater than -1/2 |
| Generalized Laguerre | Finite alpha greater than -1 |
| Associated Laguerre | Finite k greater than -1; identical to generalized Laguerre with alpha=k |
| Shifted Jacobi | Finite p and q, with q>0 and p-q>-1 |

Invalid numerical parameters or nonfinite x produce native NaNs with status 0.
Native output NaNs/infinities and numerical limitations remain unchanged. No
new approximation, complex Hermite support or accuracy guarantee is introduced.

## Normalizations and shifted families

Hermite `eval_hermite` is the physicists' H_n convention; `eval_hermitenorm` is
the probabilists' He_n convention. They obey
`H_n(x) = 2**(n/2)*He_n(sqrt(2)*x)`.

Chebyshev T and U are the usual first/second-kind polynomials. The rescaled forms
are `C_n(x)=2*T_n(x/2)` and `S_n(x)=U_n(x/2)`; in particular C_0=2 while S_0=1.
Shifted Legendre/T/U evaluate the corresponding unshifted polynomial at 2*x-1.
Shifted Jacobi evaluates `P_n^(p-q,q-1)(2*x-1)` divided by the native product
`product((n+k+p-1)/k, k=1..n)`. The empty product for n=0 is one. These
normalizations are retained in both real and supported complex interfaces.

Associated Laguerre keeps SciPy's argument order `(x,n,k)`, and calls the native
generalized-Laguerre evaluator with `(n,k,x)`. The C boundary always requires k;
only Python supplies the default. Uniform k avoids constructing a repeated
parameter array; generalized Laguerre accepts paired alpha arrays when needed.

## C and caller-owned buffers

| Group | Generated header | Reviewed native shapes |
| --- | --- | --- |
| Real polynomials | [header](../include/scifort_generated_polynomial_values.h) | [shapes](polynomial_values_shapes.md) |
| Complex polynomials | [header](../include/scifort_generated_complex_polynomial_values.h) | [shapes](complex_polynomial_values_shapes.md) |

Bulk C calls receive an explicit count, inputs, output storage and a status
pointer. Degrees use C int; real inputs/outputs use double. Complex inputs and
outputs use interleaved real/imaginary doubles with physical Fortran shape
`(2,count)`. No Fortran descriptor, compiler complex layout or ownership crosses
C. All pointers must be valid and nonnull even for empty or rejected calls;
arrays are contiguous and all buffers must be disjoint.

```c
#include "scifort_generated_polynomial_values.h"
int degrees[3] = {0, 1, 4};
double x[3] = {0.2, 0.3, 0.4}, values[3];
int status;
scifort_eval_legendre_array_f64(3, degrees, x, values, &status);
```

Status 0 means a valid call, including native numerical NaNs/infinities.
Status 1 rejects negative counts or unsafe degrees without changing output.
Native bridges additionally reject unequal assumed-shape input/output lengths
before evaluation. Empty calls validate the interface and return 0 without
evaluating polynomial elements. Complex output components are copied only after
call success. Numerical parameter validity is handled by native evaluators.

Python validates integer degree types/ranges, ranks and equal array lengths
before C. `out={"value": array}` requires exact output shape/dtype, writable,
aligned, contiguous, native-endian storage disjoint from all inputs. The caller
owns its arrays throughout; automatically allocated output is also supported.

## Validation

Tests cover all 46 native/C interfaces on ordinary and invalid numerical inputs,
complex component packing, scalar/bulk agreement, empty and rejected calls,
native shape checks and sentinel preservation. C11/C++11 clients independently
check low-degree Legendre/Jacobi/Hermite/Chebyshev/associated/shifted identities.
Python compares every supported real/complex family against SciPy, checks
conjugates, real-axis agreement, parameter domains, defaults, caller buffers and
Hermite/Chebyshev/shifted normalization identities. The existing orthogonal-
polynomial native regression program runs with its assertions unchanged.

Local Windows validation used Equation gfortran/gcc/g++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5.
All seven integration tests passed in both debug and optimized builds. Debug
flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`.
Both used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The local integration harness rebuilt the orthogonal-polynomial numerical source,
two bridges and two adapters against cached unchanged dependency DLLs. Focused
Python metadata and runtime matched the final generated repository bindings.
Exact local CMD settings and commands were:

```bat
set SCIFORT_POLYNOMIAL_PYTHON=%CD%\build\polynomial-work\python\_generated.py
set SCIFORT_POLYNOMIAL_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_polynomial_values_c_api.py -v
set SCIFORT_POLYNOMIAL_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_polynomial_values_c_api.py -v
set SCIFORT_POLYNOMIAL_PYTHON=
set SCIFORT_POLYNOMIAL_BASELINE=
```

Those cache paths describe this local run. Without the overrides, the same test
uses the normal complete binding-library build helper;
`SCIFORT_POLYNOMIAL_CHECKED=0` selects its optimized build. The reviewed pipeline
consistency check passed for all 1064 artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

A batch-scoped audit of both bridges, the numerical module and both generated
adapters found no source-inspection errors. The whole-project API inventory was
not regenerated. ASCII, Fortran line lengths, documentation links, source notices,
the diff and native executable-body equality were checked. Full `fpm test`,
the unchanged generator unit suite and Linux/macOS checks were not run: numerical
bodies and generator implementation are unchanged, with affected numerical and
integration paths covered above.
