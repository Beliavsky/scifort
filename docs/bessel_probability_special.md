# Error and Bessel probability interfaces

This page documents 25 existing native methods exposed under `api.special`.
The complete group contains 140 methods and 420 C symbols. Each method has
scalar, uniform-parameter bulk and elementwise entry points and NumPy
broadcasting/output-buffer support. All mathematical inputs are required
binary64 values, including the integer-valued orders described below.

See also [zeta and exponential-integral interfaces](zeta_integral_special.md).

| Signature, in native argument order | Computes |
| --- | --- |
| `dawsn(x)` | Dawson integral on the real line. |
| `erfi(x)` | Real imaginary error function. |
| `erfcx(x)` | Exponentially scaled complementary error function. |
| `i0(x)` | Modified Bessel I0. |
| `i1(x)` | Modified Bessel I1. |
| `j0(x)` | Bessel J0. |
| `j1(x)` | Bessel J1. |
| `k0(x)` | Modified Bessel K0. |
| `k0e(x)` | Exponentially scaled modified Bessel K0. |
| `k1(x)` | Modified Bessel K1. |
| `k1e(x)` | Exponentially scaled modified Bessel K1. |
| `y0(x)` | Bessel Y0. |
| `y1(x)` | Bessel Y1. |
| `iv(v, x)` | Real ordered modified Bessel I. |
| `ive(v, x)` | Exponentially scaled real ordered modified Bessel I. |
| `kn(n, x)` | Integer-order modified Bessel K. |
| `kv(v, x)` | Real ordered modified Bessel K. |
| `kve(v, x)` | Exponentially scaled real ordered modified Bessel K. |
| `yn(n, x)` | Integer-order Bessel Y. |
| `besseli_ratio(nu, x)` | Ratio I_(nu+1)/I_nu; SciFort extension. |
| `log_besseli_scaled(nu, x)` | Logarithm of exp(-x)*I_nu(x); SciFort extension. |
| `log_besselk(nu, x)` | Logarithm of K_nu(x); SciFort extension. |
| `log_besselk_scaled(nu, x)` | Logarithm of exp(x)*K_nu(x); SciFort extension. |
| `log_besselk_order_derivative(nu, x)` | Order derivative of log(K_nu(x)); SciFort extension. |
| `besselk_log_derivative_x(nu, x)` | Argument derivative of log(K_nu(x)); SciFort extension. |

## Domains and endpoints

These interfaces reuse the existing [error-function](../src/special/error_fresnel.f90),
[classical Bessel](../src/special/bessel_classic.f90),
[ordered Bessel](../src/special/bessel_order.f90),
[Bessel I normalizer](../src/special/bessel_i.f90) and
[Bessel K normalizer](../src/special/bessel_k.f90) modules. Their numerical
algorithms, coefficients, convergence rules and native APIs are unchanged.

- `dawsn`, `erfi` and `erfcx` accept the extended real line. Dawson has signed
  zero limits at signed infinity; erfi has signed infinite limits. Erfcx gives
  zero at positive infinity and positive infinity at negative infinity.
  Its scaled evaluation avoids forming exp(x*x)*erfc(x) directly at large
  positive x. Negative large x and sufficiently large erfi inputs overflow
  to the native infinities.
- `i0`, `i1`, `j0` and `j1` require finite arguments; nonfinite inputs return
  NaN under these native contracts. I0/J0 at zero give one; I1/J1 give zero.
  I0/I1 are restored from scaled kernels and can overflow for large finite x.
  These finite-input conventions are retained even where another library may
  supply an infinite-argument limit.
- `y0` and `y1` require finite nonnegative arguments. They give negative infinity
  at zero and NaN for negative or infinite inputs. J/Y values reuse Fortran
  standard intrinsics, so their last-bit behavior may vary by compiler/runtime.
- `k0`, `k1`, `k0e` and `k1e` accept nonnegative x, giving positive infinity at
  zero and zero at positive infinity; negative inputs give NaN. The `e` forms
  compute exp(x)*K directly through the logarithmic scaled kernel.
- `iv` and `ive` accept finite real orders and finite real coordinates.
  Negative coordinates require an exactly integral real order. Negative orders
  use the native I/K reflection identity; an integer-order sign applies at
  negative x. Native endpoint rules and cancellation limits are retained.
- `kv` and `kve` accept finite real orders and nonnegative x. Both give infinity
  at zero and are even in order. Kv gives zero at positive infinite x; kve
  requires finite x and gives NaN at infinity. `kn` follows the K contract with
  an integer-valued order. `yn` uses an integer order and the finite nonnegative
  Y domain, including parity for negative orders.

NaNs propagate for all methods in this batch. These wrappers add no blanket
positive/finite filter that would remove a valid native zero or infinite limit.
Numerical accuracy and supported practical parameter ranges remain those of
the existing kernels; this interface does not promise uniform relative accuracy
across the whole binary64 parameter plane. In particular, very large order or
argument combinations can exceed native iteration, scaling or integer-index
limits. The I normalizer helpers were designed primarily for directional
statistics, with integer and half-integer orders.

## SciFort extension methods

The six logarithmic, ratio and derivative names in the table are **SciFort
extensions**; shared I/K methods retain their SciPy-style names.

- `besseli_ratio(nu,x)` computes I_(nu+1)(x)/I_nu(x); both inputs must be finite
  and nonnegative. At x=0 it gives zero.
- `log_besseli_scaled(nu,x)` computes log(exp(-x)*I_nu(x)) for finite nu>=0,
  x>=0. At x=0 it gives zero for nu=0 and negative infinity for positive nu.
- `log_besselk` and `log_besselk_scaled` accept finite real nu and nonnegative
  x, giving positive infinity at zero and negative infinity at positive
  infinity. They preserve a useful logarithm when unscaled K underflows.
- `log_besselk_order_derivative` is d log(K_nu(x))/d nu. It requires finite nu
  and finite positive x, is odd in nu and gives zero at nu=0.
- `besselk_log_derivative_x` is d log(K_nu(x))/dx, formed from neighboring
  logarithmic K values. Its domain is finite nu and finite positive x;
  unsupported zero/infinite endpoints give NaN under the native arithmetic.

The extension domains are not broadened by their wrappers. Overflow in extreme
native asymptotic intermediates and finite iteration budgets remain relevant.
No derivative of a numerically underflowed K value is formed in these adapters.

## Integer-order conversion

`kn.n` and `yn.n` are binary64 representations of integers. Finite exact
integrality is checked before conversion. The range is bounded by both the
native default-integer range and [-2147483647,2147483647]; the asymmetric
machine minimum -2147483648 is excluded, avoiding overflow when taking abs(n).
Invalid orders return NaN in all three calling forms, with call-level status
zero. The native integer procedures and their signatures are unchanged.

## Array memory and Python behavior

Symbols are `scifort_NAME_f64`, `scifort_NAME_vec_f64` and
`scifort_NAME_elementwise_f64`; see the
[generated header](../include/scifort_generated_distribution_special.h).
Bulk calls vary the first mathematical argument and keep other arguments
scalar. Thus ordered Bessel bulk calls vary order, while Python can broadcast
or vary the coordinate using the elementwise path. That path accepts one
contiguous length-n input array per argument and a separate length-n output.
All buffers must be valid and nonoverlapping.

Invalid lengths produce status 1 without writing output. Pointer-bulk calls
also reject nonempty NULL buffers. Explicit-shape elementwise calls cannot
check NULL pointers and require valid nonempty buffers. Empty calls permit
NULL buffers and return zero status. Numerical NaNs/infinities are results,
not call-level errors.

Python returns floats for scalars and preserves broadcast shapes for arrays.
Optional `out` must be writable contiguous binary64 storage of exactly that
shape, with no input overlap. Empty, strided, read-only and nonnative-endian
inputs work. Complex/text inputs and invalid shapes/outputs are rejected before
calling C.

```python
y = api.special.erfcx([0.0, 10.0, 1000.0])
k = api.special.kve(1.3, [1.0, 1000.0])
logk = api.special.log_besselk_scaled(1.3, [1000.0, 10000.0])
r = api.special.besseli_ratio([0.0, 0.5, 1.0], 2.4)
```

## References, shapes and provenance

Ordinary references use public installed SciPy methods and stable identities.
Three fixed order-derivative references were computed independently with
mpmath 1.3.0 at 70 decimal digits for exact binary64 fixture inputs and saved
in the tests; mpmath is not a runtime/test dependency. No finite-difference
approximation is used as the order-derivative oracle. Argument-derivative
references use the independent SciPy derivative/K ratio.

All five native modules were screened for assumed-shape dummy arguments,
including private helpers; none were found. The separate
[probability-plot shape review](probability_plot_shapes.md) documents array
relationships without exposing the plotting module's terminating error paths
through C. Generated explicit-shape comments do not duplicate declared extents.

Forwarders, policies and interface tests are original MIT SciFort code. Existing
[numerical provenance](../CODE_PROVENANCE.md) and source notices remain intact.
No third-party implementation, coefficient or new dependency was imported.
