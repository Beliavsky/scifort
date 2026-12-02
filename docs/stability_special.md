# Stable elementary probability interfaces

This page documents 17 stable elementary functions in `api.special`.
The full group contains 140 methods and 420 C symbols; see also the
[19 gamma/probability special methods](gamma_probability_special.md).
All mathematical arguments are required binary64 values. Each method has scalar,
uniform-parameter bulk and elementwise C entry points, plus Python broadcasting
and optional caller-owned output arrays.

See also [zeta and exponential-integral interfaces](zeta_integral_special.md).

See also [25 error/Bessel methods and normalizer helpers](bessel_probability_special.md).

| Signature, in interface argument order | Computes |
| --- | --- |
| `erf(x)` | Error function. |
| `erfc(x)` | Complementary error function, evaluated directly. |
| `erfinv(y_arg)` | Inverse error function on [-1,1]. |
| `erfcinv(y_arg)` | Inverse complementary error function on [0,2]. |
| `i0e(x)` | Exponentially scaled modified Bessel I0. |
| `i1e(x)` | Exponentially scaled modified Bessel I1. |
| `expm1(x)` | Exponential minus one with small-argument accuracy. |
| `log1p(x)` | Logarithm of one plus the argument. |
| `exprel(x)` | Relative exponential (exp(x)-1)/x, continued at zero. |
| `powm1(x, exponent_arg)` | Real power minus one with cancellation control. |
| `softplus(x)` | Stable log(1+exp(x)). |
| `xlogy(x, y_arg)` | Product x*log(y), with a zero-multiplier convention. |
| `xlog1py(x, y_arg)` | Product x*log(1+y), with a zero-multiplier convention. |
| `boxcox(x, lmbda)` | Box-Cox power transform. |
| `boxcox1p(x, lmbda)` | Box-Cox transform of one plus the input. |
| `inv_boxcox(y_arg, lmbda)` | Inverse Box-Cox power transform. |
| `inv_boxcox1p(y_arg, lmbda)` | Inverse shifted Box-Cox power transform. |

## Domains, endpoints and native limits

These wrappers call [the existing elementary module](../src/special/elementary.f90)
without changing its algorithms. They retain native endpoint, NaN and overflow
behavior. No blanket finite/positive input filter is added.

- `erf` and `erfc` accept the extended real line. At negative/positive infinity
  they give -1/1 and 2/0 respectively. `erfinv` requires [-1,1] and gives
  negative/positive infinity at its endpoints; `erfcinv` requires [0,2] and
  gives positive/negative infinity. Out-of-domain inverse inputs give NaN.
- `i0e(x)` and `i1e(x)` compute exp(-abs(x))*I0(x) and exp(-abs(x))*I1(x).
  They remain finite at large ordinary arguments, unlike the unscaled Bessel
  functions. Infinite inputs give zero (negative zero for `i1e(-infinity)`).
  The native asymptotic denominator can overflow for extremely large finite
  inputs, so no relative-accuracy guarantee is made across the full binary64
  range. Reference tests span the series/asymptotic boundary at abs(x)=100,
  values through 1e6, and both signs.
- `expm1` and `log1p` retain accuracy near zero. `log1p(-1)` is negative
  infinity; values below -1 give NaN. `exprel(0)=1`, with limits zero and
  infinity at negative and positive infinity. The native `exprel` returns
  infinity once x>log(huge(binary64)), even when exp(x)/x would still fit;
  this interface does not extend that numerical range.
- `powm1` accepts negative bases for integer exponents; other negative-base
  cases give NaN. Zero to a positive exponent minus one is -1; a negative
  exponent at zero gives positive infinity. A zero exponent or base exactly
  one gives zero even if the other input is NaN, matching the native shortcut.
  This is a real-valued interface, not complex exponentiation.
- [`softplus`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.softplus.html)
  is stable log(1+exp(x)), with limits zero and positive infinity.
  Tests use NumPy `logaddexp(0,x)` as an independent reference.
- `xlogy` and `xlog1py` return zero for a zero multiplier even if the second
  argument is outside its logarithm's domain; a NaN input still gives NaN.
  Otherwise the logarithm argument must be nonnegative for `xlogy` or at least
  -1 for `xlog1py`. At a logarithmic zero, positive/negative multipliers give
  negative/positive infinity.
- `boxcox` requires x>=0; `boxcox1p` requires x>=-1. At zero power they reduce
  to log(x) and log1p(x). At the lower input endpoint a positive power gives
  -1/power, while nonpositive powers give negative infinity.
- The inverse Box-Cox methods use exp or expm1 at zero power. For nonzero power,
  t=power*input must be >=-1. At t=-1 a positive power gives zero or -1 for
  the shifted inverse; a negative power gives positive infinity. Inputs below
  this boundary give NaN. Extreme products/exponents retain the native
  binary64 overflow and cancellation limits.

The native Box-Cox argument is named `lambda`. The wrappers use `lmbda`, which
is valid Python syntax and matches SciPy's spelling, without changing argument
order or native Fortran names. Other argument names preserve the native API.

## Arrays and memory

C symbols are `scifort_NAME_f64`, `scifort_NAME_vec_f64`, and
`scifort_NAME_elementwise_f64`; see the
[generated header](../include/scifort_generated_distribution_special.h).
Bulk calls vary the first mathematical argument; remaining arguments are
uniform scalars. Elementwise calls take a contiguous length-n input array for
each argument and a separate length-n output. Buffers must not overlap.
Length errors return status 1 without writing output; numerical NaNs/infinities
leave status zero. Pointer-bulk calls also reject nonempty NULL buffers.
Explicit-shape elementwise calls require valid nonempty buffers and cannot
check NULL pointers. Empty calls permit NULL buffers and return status zero.

Python broadcasts every input, returns floats for scalar calls, and preserves
array broadcast shapes. `out` must be writable contiguous binary64 storage with
exactly that shape and no input overlap. Strided/read-only/endian-converted
inputs and empty arrays work. Complex/text inputs and invalid output buffers
are rejected before calling C.

```python
z = api.special.erfcinv([1e-100, 0.5, 1.5])
y = api.special.xlog1py([0.0, 0.5, 1.0], 1e-20)
t = api.special.boxcox([0.5, 1.0, 2.0], lmbda=0.3)
x = api.special.inv_boxcox(t, lmbda=0.3)
```

## Documentation and provenance

The [distribution shape audit](distribution_shape_audit.md) records the native
array review and the 23 clarified declarations in private integration/normal
helpers. The elementary module itself has no assumed-shape dummy arguments.
Explicit-shape generated comments do not duplicate declared dimensions.

Forwarders, configuration and interface tests are original MIT SciFort code.
Existing [kernel provenance and notices](../CODE_PROVENANCE.md) remain in place.
No third-party implementation, numerical coefficients or dependency was imported.
