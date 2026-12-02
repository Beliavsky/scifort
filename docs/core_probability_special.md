# Core probability special-function interfaces

This page documents 24 existing core kernels in `api.special`. The full group
has 140 methods and 420 C symbols, including
[47 distribution helpers](distribution_special.md),
[17 stable elementary functions](stability_special.md) and
[19 gamma/probability special methods](gamma_probability_special.md).
Every method has scalar, uniform-parameter bulk and elementwise forms.
All mathematical arguments are required binary64 values.

See also [zeta and exponential-integral interfaces](zeta_integral_special.md).

See also [25 error/Bessel methods and normalizer helpers](bessel_probability_special.md).

| Signature, in native argument order | Computes |
| --- | --- |
| `betainc(a, b, x)` | Regularized lower incomplete beta I_x(a,b). |
| `betaincc(a, b, x)` | Regularized upper incomplete beta, evaluated directly. |
| `betaincinv(a, b, p)` | Inverse of the lower incomplete beta with respect to x. |
| `betainccinv(a, b, q)` | Inverse of the upper incomplete beta with respect to x. |
| `gammainc(a, x)` | Regularized lower incomplete gamma P(a,x). |
| `gammaincc(a, x)` | Regularized upper incomplete gamma Q(a,x). |
| `gammaincinv(a, p)` | Inverse of P(a,x) with respect to x. |
| `gammainccinv(a, q)` | Inverse of Q(a,x) with respect to x. |
| `log_gammainc(a, x)` | Logarithm of P(a,x); SciFort extension. |
| `log_gammaincc(a, x)` | Logarithm of Q(a,x); SciFort extension. |
| `betaln(a, b)` | Logarithm of the absolute beta function. |
| `gammaln(x)` | Logarithm of the absolute gamma function. |
| `digamma(x)` | Logarithmic derivative of the gamma function. |
| `psi(x)` | Alias of digamma. |
| `ndtr(x)` | Standard-normal cumulative probability. |
| `ndtri(p)` | Standard-normal lower-tail quantile. |
| `log_ndtr(x)` | Logarithm of the standard-normal CDF. |
| `ndtri_exp(y)` | Standard-normal quantile from a log probability. |
| `expit(x)` | Logistic sigmoid, evaluated without overflow. |
| `logit(p)` | Inverse logistic sigmoid on [0,1]. |
| `log_expit(x)` | Logarithm of the logistic sigmoid. |
| `entr(x)` | Entropy contribution -x*log(x), with endpoint conventions. |
| `rel_entr(x, y_arg)` | Relative entropy contribution x*log(x/y), with endpoint conventions. |
| `kl_div(x, y_arg)` | Generalized KL contribution x*log(x/y)-x+y. |

## Numerical contracts

The interfaces forward to [incomplete beta](../src/special/incomplete_beta.f90),
[incomplete gamma](../src/special/incomplete_gamma.f90), and
[elementary kernels](../src/special/elementary.f90). Their native algorithms,
accuracy limits and argument order are unchanged.

- Incomplete beta requires finite positive shapes and an integration coordinate
  or target probability in [0,1]. Lower/upper forward endpoints are 0/1 and
  1/0 respectively; inverse endpoints follow the same orientation.
- Forward incomplete gamma accepts nonnegative shapes and coordinates.
  Shape zero with positive coordinate gives P=1 and Q=0; (0,0) is NaN.
  Infinite shape with finite coordinate gives P=0 and Q=1; both infinite is
  NaN. Positive finite shape at zero/infinity gives P=0/1 and Q=1/0.
  Inverses require finite positive shape and probability in [0,1]; their
  endpoints are 0/infinity for the lower inverse and infinity/0 for the upper.
- `log_gammainc` and `log_gammaincc` are **SciFort extensions**. They evaluate
  the logarithmic tails directly, including when the corresponding probability
  underflows. Logarithms of zero and one are negative infinity and zero.
  Forward gamma endpoint/domain conventions apply to these methods too.
- `ndtr` and `log_ndtr` are the standard-normal CDF and its stable logarithm.
  `ndtri` accepts probabilities in [0,1], giving negative/positive infinity at
  the endpoints. `ndtri_exp` accepts log probabilities in [-infinity,0], with
  the same quantile endpoints; it avoids exponentiating very small probabilities. The interface test budget
  for log-probability inversion down to -1e6 is 1e-12 relative in the quantile
  and 2e-12 relative for its log-CDF residual, rather than an ulp guarantee.
- `expit` and `log_expit` accept all real arguments including infinities.
  `logit` accepts [0,1] and returns negative/positive infinity at its endpoints.
- `betaln` and `gammaln` return logarithms of absolute beta/gamma values,
  including supported negative noninteger arguments. Gamma poles give positive
  infinity. The preserved native `gammaln(-infinity) = -infinity` differs from
  SciPy. `digamma` and its alias `psi` give NaN at negative integer poles;
  positive/negative zero give negative/positive infinity respectively.
- `entr(0)=0`; negative arguments and positive infinity give negative infinity.
  `rel_entr(0,y)=0` for y>=0; otherwise nonpositive arguments give positive
  infinity. For positive arguments it computes x*log(x/y). `kl_div` adds -x+y,
  with `kl_div(0,y)=y` for y>=0 and positive infinity for other nonpositive
  arguments. With positive infinite operands, `rel_entr` follows its native
  limits (infinity, negative infinity, or NaN when both are infinite), while
  `kl_div` returns NaN. No cross-library identity involving infinities is assumed.

NaNs propagate. Domain errors use the native NaN/infinity conventions rather
than a call-level error status. The wrappers add no blanket finite/positive
filters that would discard valid endpoints or alter entropy conventions.

## C buffers and Python arrays

For each name, the symbols are `scifort_NAME_f64`,
`scifort_NAME_vec_f64`, and `scifort_NAME_elementwise_f64`; see the
[generated header](../include/scifort_generated_distribution_special.h).
Bulk calls vary the first mathematical argument while keeping the others
scalar. Elementwise calls take one length-n array per argument, in argument
order, and write a length-n output. Buffers must be valid contiguous binary64
storage and must not overlap. Lengths above the default-integer indexing limit,
produce status 1 without writing the output. Pointer-bulk calls also reject
nonempty NULL input/output buffers with status 1. Nonempty elementwise calls
require valid buffers; their explicit-shape arguments do not check NULL.
Empty calls permit NULL buffers and return status 0. Numerical domain
results, including NaNs, leave call status zero.

Python broadcasts every argument and preserves the broadcast shape. Scalars
return a float; `out` accepts a writable contiguous binary64 array of exactly
that shape without input aliasing. Strided, read-only and nonnative-endian
inputs are copied when needed. Empty shapes work. Complex/text inputs,
incompatible shapes and invalid outputs are rejected before entering C.

```python
p = api.special.betainc(2.5, 3.5, [0.1, 0.5, 0.9])
x = api.special.gammainccinv(2.5, [1e-20, 0.5])
logq = api.special.log_gammaincc(1.0, [1000.0, 10000.0])
z = api.special.ndtri_exp([-1000.0, -1000000.0])
```

## Documentation review and provenance

All public and private procedures in the three native modules were reviewed;
none has assumed-shape dummy arrays requiring shape annotations. Generated
array adapters use explicit shapes or reviewed pointer buffers; their comments
do not repeat explicit extents. No native numerical code changed.

Forwarders, configuration and interface tests are original MIT SciFort code.
Existing [kernel provenance](../CODE_PROVENANCE.md) remains applicable.
Independent tests call installed SciPy APIs and mathematical identities; no
third-party implementation or coefficients were imported.
