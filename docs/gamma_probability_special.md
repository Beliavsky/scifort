# Real gamma and probability special-function interfaces

This batch adds 19 existing real-valued functions to `api.special`: 140 methods
and 420 C symbols in total. Every method has scalar, uniform-parameter bulk
and elementwise C forms, plus Python broadcasting and optional output buffers.
All interface arguments are required binary64 values, including integer-valued
orders/dimensions described below. Native Fortran APIs are unchanged.

See also [zeta and exponential-integral interfaces](zeta_integral_special.md).

See also [25 error/Bessel methods and normalizer helpers](bessel_probability_special.md).

| Signature, in interface/native argument order | Computes |
| --- | --- |
| `gamma(x)` | Real gamma function. |
| `gammasgn(x)` | Sign of the real gamma function. |
| `loggamma(x)` | Real log-gamma branch; negative inputs give NaN. |
| `multigammaln(a, d)` | Logarithm of the multivariate gamma function. |
| `rgamma(x)` | Real reciprocal gamma function. |
| `beta(a, b)` | Real beta function, including native pole conventions. |
| `binom(n, k)` | Generalized real binomial coefficient. |
| `poch(a, m)` | Pochhammer rising factorial of real order. |
| `polygamma(n, x)` | Integer-order polygamma on the real axis. |
| `comb(n, k)` | Floating combinations without repetition. |
| `factorial(n)` | Floating real-axis factorial with zero negative extension. |
| `factorial2(n)` | Integer double factorial returned in binary64. |
| `factorialk(n, k)` | Integer multifactorial returned in binary64. |
| `perm(n, k)` | Floating permutations without repetition. |
| `hyp0f1(v, z)` | Real hypergeometric 0F1. |
| `hyp1f1(a, b, z)` | Real Kummer hypergeometric 1F1. |
| `hyp2f1(a, b, c, z)` | Real Gauss hypergeometric 2F1. |
| `hyperu(a, b, x)` | Real Tricomi confluent hypergeometric U. |
| `owens_t(h, a)` | Owen T function of a threshold and slope. |

## Native contracts and intentional limits

The wrappers call the existing [gamma-family](../src/special/gamma_family.f90),
[gamma-combinatorics](../src/special/gamma_combinatorics.f90),
[factorial](../src/special/factorials.f90),
[hypergeometric](../src/special/hypergeometric.f90), and
[Owen T](../src/special/owens_t.f90) modules. No numerical algorithm was changed.
Only real overloads are exposed here; native complex overloads are not part of
these binary64 symbols.

- `gamma` has signed infinite limits at positive/negative zero, gives NaN at
  negative integer poles and negative infinity, and positive infinity at
  positive infinity. `gammasgn` gives +1/-1 at signed zero and NaN at negative
  integer poles. `loggamma` uses the real branch: zero gives positive infinity;
  negative inputs give NaN. `rgamma` gives signed zero at signed zero, zero at
  negative integer poles, and zero at either infinity.
- `multigammaln` requires positive integer d and a>(d-1)/2. Invalid mathematical
  parameters return NaN rather than raising a Python exception. Positive
  infinite a with valid d returns positive infinity.
- `beta` retains the native real continuation and pole-cancellation cases.
  `binom` is the generalized real binomial function, not a count-only operation;
  negative integer upper arguments give NaN. `poch` supports real increments,
  including negative increments, and gives one for zero increment even if its
  first argument is NaN.
- `polygamma` requires a nonnegative integer derivative order; order zero is
  digamma. At nonpositive integer poles, positive odd/even orders give
  positive/negative infinity. Positive infinite x gives signed zero for
  positive orders. Large orders and negative arguments may require substantial
  native reflection work/storage; the interface adds no accuracy or resource
  guarantee for that regime.
- `factorial` selects the real floating overload: negative arguments give zero,
  zero gives one, and overflow gives infinity. `factorial2` and `factorialk`
  select native integer overloads and return binary64, not arbitrary-precision
  integers. They give zero for negative integer n and one for n=0, provided
  the multifactorial step is positive. Nonpositive k gives NaN.
- `comb` selects the floating overload with repetition absent/default false;
  exact-integer and repetition options are not exposed by this symbol. `perm`
  likewise uses the floating real overload. Negative/out-of-range selections
  and NaN inputs give zero under these native contracts.
- `hyp0f1` accepts real v and z, with nonpositive-integer v treated as a pole.
  The native z=0 shortcut returns one for NaN v. `hyp1f1` retains its denominator
  poles, terminating-polynomial exceptions and real asymptotic branches.
- `hyp2f1` returns one if z=0 or either numerator parameter is zero, before
  checking other NaNs. Nonpositive-integer denominator poles and terminating
  cases follow the native implementation. For z>1 it uses its real-returning
  convention (typically infinity when continuation has a nonzero imaginary
  part); use the native complex API when complex values are required.
- `hyperu` requires finite a and b and a nonnegative real coordinate. Negative
  coordinates give NaN. Native finite/divergent limits at zero and polynomial
  exceptions are retained. At positive infinity it gives zero, one or infinity
  for positive, zero or negative a respectively.
- `owens_t` accepts extended-real threshold h and slope a. It is even in h and
  odd in a; at h=0 it equals atan(a)/(2*pi), and infinite abs(h) gives zero.
  Infinite slope gives sign(a)*normal_sf(abs(h))/2.

NaNs follow the individual rules above. No global finite/positive filter
replaces the native pole, zero or infinity behavior. Numerical accuracy budgets
remain those of the existing kernels. In particular, small-x Tricomi U near
integer b has looser native budgets than ordinary points; no uniform ulp or
relative-error guarantee over the entire parameter plane is implied.

## Integer conversion contract

Integer-valued arguments are `multigammaln.d`, `polygamma.n`, `factorial2.n`,
and both `factorialk` arguments. They must be finite and exactly integral.
The permitted conversion range is bounded by both the native default-integer
range and the stable symmetric range [-2147483647,2147483647]. For polygamma
orders and multivariate-gamma dimensions, the upper conversion limit is one
less (2147483646 on a 32-bit default integer), reserving space for native n+1
or a loop increment. Mathematical checks still reject negative orders and
nonpositive dimensions/steps after safe conversion. Fractional, nonfinite or
out-of-conversion-range values return NaN without converting them to integer.
This does not change the original native integer signatures.

## C arrays and Python calls

C symbols are `scifort_NAME_f64`, `scifort_NAME_vec_f64` and
`scifort_NAME_elementwise_f64`; see the
[generated header](../include/scifort_generated_distribution_special.h).
The bulk form varies the first mathematical argument and holds the others
scalar. The elementwise form takes one length-n input array per argument and
a separate length-n output. All buffers must be valid contiguous binary64
storage with no overlap. Invalid lengths produce status 1 without output writes;
pointer-bulk calls also reject nonempty NULL buffers. Explicit-shape elementwise
calls cannot validate NULL buffers and require valid nonempty storage. Empty
calls accept NULL buffers and return status zero. Numerical NaNs/infinities,
including invalid integer-argument results, leave call status zero.

Python broadcasts every argument. Scalars return floats; arrays retain the
broadcast shape. Optional `out` must be writable contiguous binary64 storage
with exactly that shape and no input overlap. Empty, strided, read-only and
nonnative-endian inputs work. Complex/text inputs, incompatible shapes and
invalid output buffers are rejected before entering C.

```python
p = api.special.polygamma([0.0, 1.0, 2.0], 1.5)
y = api.special.multigammaln([3.0, 4.0], d=3.0)
c = api.special.comb([10.0, 20.0], k=3.0)
t = api.special.owens_t([0.0, 1.0, 2.0], a=0.5)
```

## Independent references and provenance

Ordinary checks use installed SciPy public APIs and algebraic identities.
Six fixed `hyperu` references were computed independently using mpmath 1.3.0
at 70 decimal digits, with exact binary64 input values. Installed SciPy 1.15.3
has relative differences up to about 1.34e-11 from those ordinary references;
SciFort differs by less than 5e-15. Tests save the independent constants rather
than relaxing their ordinary native budget. The near-overflow double-factorial
reference is the exactly computed Python integer 2**150*150!, rounded to binary64.
Neither mpmath nor an exact-integer library is a new runtime/test dependency.

These required-argument bridges, policies and interface tests are original MIT
SciFort code. Existing [kernel provenance](../CODE_PROVENANCE.md) and notices
remain applicable; no third-party implementation or coefficients were imported.
All five native modules were screened for assumed-shape dummy arguments; none
were found. The separate [power-transform shape review](power_transform_shapes.md)
is comments only and does not introduce foreign interfaces to terminating
native fitting/error paths.
