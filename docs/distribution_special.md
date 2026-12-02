# Distribution special-function interfaces

`api.special` contains 140 methods and 420 C symbols. This page documents its
47 central/noncentral distribution helpers, using SciPy's argument ordering.
Related pages cover [24 core probability kernels](core_probability_special.md),
[17 stable elementary functions](stability_special.md), and
[19 gamma/probability special methods](gamma_probability_special.md).
All mathematical arguments are required. Each method has scalar,
uniform-parameter bulk and elementwise C entry points, with Python broadcasting
and caller-owned output buffers.

See also [zeta and exponential-integral interfaces](zeta_integral_special.md).

See also [25 error/Bessel methods and normalizer helpers](bessel_probability_special.md).

The [central native helpers](../src/special/distribution_helpers.f90) and
[noncentral native helpers](../src/special/noncentral_distribution_helpers.f90)
retain their mathematical contracts and accuracy limits. These interfaces do
not replace the distribution-family methods in `api.normal`, `api.ncf`, etc.

| Signature, in argument order | Computes |
| --- | --- |
| `bdtr(k, n, p)` | Binomial CDF at floor(k) |
| `bdtrc(k, n, p)` | Binomial survival probability beyond floor(k) |
| `bdtri(k, n, y)` | Bernoulli probability giving binomial CDF y |
| `bdtrik(y, n, p)` | Continuous binomial count threshold giving CDF y |
| `bdtrin(k, y, p)` | Continuous binomial trial count giving CDF y |
| `chdtr(v, x)` | Chi-square CDF |
| `chdtrc(v, x)` | Chi-square survival probability |
| `btdtria(p, b, x)` | First beta shape giving regularized beta value p |
| `btdtrib(a, p, x)` | Second beta shape giving regularized beta value p |
| `chdtri(v, p)` | Chi-square variate giving survival probability p |
| `chdtriv(p, x)` | Chi-square degrees of freedom giving CDF p |
| `fdtr(dfn, dfd, x)` | F CDF |
| `fdtrc(dfn, dfd, x)` | F survival probability |
| `fdtri(dfn, dfd, p)` | F lower-tail quantile |
| `fdtridfd(dfn, p, x)` | F denominator degrees of freedom giving CDF p |
| `gdtr(a, b, x)` | Gamma CDF with rate a and shape b |
| `gdtrc(a, b, x)` | Gamma survival probability with rate a and shape b |
| `gdtria(p, b, x)` | Gamma rate giving CDF p |
| `gdtrib(a, p, x)` | Gamma shape giving CDF p |
| `gdtrix(a, b, p)` | Gamma lower-tail quantile |
| `nbdtr(k, n, p)` | Negative-binomial CDF at k failures before n successes |
| `nbdtrc(k, n, p)` | Negative-binomial survival probability beyond k failures |
| `nbdtri(k, n, y)` | Success probability giving negative-binomial CDF y |
| `nbdtrik(y, n, p)` | Continuous negative-binomial failure threshold giving CDF y |
| `nbdtrin(k, y, p)` | Continuous negative-binomial success shape giving CDF y |
| `pdtr(k, m)` | Poisson CDF at floor(k) |
| `pdtrc(k, m)` | Poisson survival probability beyond floor(k) |
| `pdtri(k, y)` | Poisson mean giving CDF y |
| `pdtrik(p, m)` | Continuous Poisson threshold giving CDF p |
| `nrdtrimn(p, std, x)` | Normal mean from CDF p, standard deviation std and quantile x |
| `nrdtrisd(mn, p, x)` | Normal standard deviation from mean mn, CDF p and quantile x |
| `stdtr(df, t)` | Student-t CDF |
| `stdtridf(p, t)` | Student-t degrees of freedom giving CDF p |
| `stdtrit(df, p)` | Student-t lower-tail quantile |
| `chndtr(x, df, nc)` | Noncentral chi-square CDF |
| `chndtridf(x, p, nc)` | Noncentral chi-square degrees of freedom giving CDF p |
| `chndtrinc(x, df, p)` | Noncentral chi-square noncentrality giving CDF p |
| `chndtrix(p, df, nc)` | Noncentral chi-square lower-tail quantile |
| `ncfdtr(dfn, dfd, nc, f)` | Noncentral F CDF |
| `ncfdtri(dfn, dfd, nc, p)` | Noncentral F lower-tail quantile |
| `ncfdtridfd(dfn, p, nc, f)` | Noncentral F denominator degrees of freedom giving CDF p |
| `ncfdtridfn(p, dfd, nc, f)` | Noncentral F numerator degrees of freedom giving CDF p |
| `ncfdtrinc(dfn, dfd, p, f)` | Noncentral F noncentrality giving CDF p |
| `nctdtr(df, nc, t)` | Noncentral t CDF |
| `nctdtridf(p, nc, t)` | Noncentral t degrees of freedom giving CDF p |
| `nctdtrinc(df, p, t)` | Noncentral t noncentrality giving CDF p |
| `nctdtrit(df, nc, p)` | Noncentral t lower-tail quantile |

## Count and parameter domains

Shape/rate/degrees-of-freedom arguments generally must be positive; consult
the native declarations for method-specific finite and endpoint constraints.
Probabilities are in `[0,1]` unless an inverse requires the open interval.
Gamma parameter `a` is a **rate**, not a scale. Normal inversion uses a
standard deviation, not a variance; `nrdtrisd` requires `(x-mn)/ndtri(p) > 0`
and rejects the indeterminate `p=0.5` case.

The native integer arguments are `n` in `bdtr`, `bdtrc`, `bdtri`, and both
`k` and `n` in `nbdtr`, `nbdtrc`, `nbdtri`. At the C/Python boundary these
are integer-valued binary64 counts in `[0,2147483647]`, further limited by
the compiler's default integer range. Fractions, nonfinite values and counts
outside that range return NaN before any integer conversion. Native domain
rules still apply: negative-binomial success count is strictly positive;
forward binomial `n=0` is permitted, whereas `bdtri` requires positive `n`.
The native Fortran signatures retain their integer types.

This count rule applies only to those six methods. Binomial/Poisson real
thresholds `k` are floored where documented, while parameter inverses such as
`bdtrik`, `bdtrin`, `nbdtrik`, `nbdtrin` and `pdtrik` use continuous extensions;
they are not discrete quantile functions. Fractional continuous parameters
remain supported. The six native floor operations now use real-valued
truncation after checking nonnegative inputs, avoiding default-integer
overflow without imposing an artificial integer cap on real thresholds.

## Endpoints, inverse branches and reference limitations

- `chdtri` inverts the survival function; `fdtri`, `gdtrix`, `stdtrit`,
  `chndtrix`, `ncfdtri` and `nctdtrit` invert lower-tail probabilities.
- `pdtri(k,1)=0`; Student/noncentral-t quantiles at probability zero are
  negative infinity, and at one are positive infinity. These native
  mathematical endpoints are retained where legacy SciPy versions differ.
- `pdtr(+infinity,m)=1` and `pdtrc(+infinity,m)=0` for finite valid `m`.
  Both count and mean infinite is indeterminate and returns NaN.
- `stdtr` and `stdtrit` accept infinite positive degrees of freedom as the
  normal limit. The noncentral helpers require finite positive input degrees
  of freedom. A parameter inverse can nevertheless return infinity for a
  limiting solution; it is not necessarily a valid forward-helper input.
- Parameter inverses retain native boundary/attainability rules and branch
  choices. F degrees-of-freedom inverses and noncentral-t degrees-of-freedom
  inversion use the native smallest-positive-root convention. Searches retain
  their finite bracketing ranges and stopping tolerances; these wrappers add
  no global uniqueness guarantee. Invalid/indeterminate equations retain
  native NaN results rather than a new C call-level error.
- In the reviewed SciPy 1.15.3 noncentral-F fixtures, legacy parameter inverses
  have errors around 1e-5 to 1e-4 relative to independently evaluated CDF roots.
  Focused tests use bracketed roots of `scipy.stats.ncf.cdf` for those fixtures
  and check inverse residuals and native branch choices separately. The legacy
  noncentral-t degrees-of-freedom inverse differs by about 1e-6 at its fixture;
  noncentral-t inverse references use bracketed `stats.nct.cdf` roots and
  `stats.nct.ppf`. Other ordinary references use public `scipy.special` functions.
  Finite normal
  limits allow binary64 rounding differences across implementations.

## C and Python calling contracts

Include [scifort.h](../include/scifort.h). For example:

```c
double scifort_bdtr_f64(double k, double n, double p);
void scifort_bdtr_vec_f64(size_t count, const double *k,
    double n, double p, double *out, int *status);
void scifort_bdtr_elementwise_f64(size_t count, const double *k,
    const double *n, const double *p, double *out, int *status);
```

Every method uses this naming pattern. Bulk calls vary the **first** native
argument and hold the others uniform; all elementwise inputs have `count`
elements. Native argument order is preserved, including shape-first methods
such as `chdtr(v,x)`. All real scalars/elements are binary64.

Buffers are contiguous, aligned caller-owned vectors. Output must not overlap
an input. Status storage is always required. Pointer bulk arrays may be NULL
only for an empty call; explicit-shape elementwise arrays require valid buffers
even for empty calls. Lengths must fit the default Fortran indexing range
(2147483647 in reviewed builds). Rejected lengths or nonempty NULL bulk buffers
return status 1 without changing output. Status 0 accepts the calling contract;
numerically invalid parameters still yield NaN independently per element.

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
p = api.special.bdtr([1.2, 2.2], n=5, p=0.3)
x = api.special.gdtrix(a=2.0, b=3.0, p=[0.1, 0.9])
y = api.special.ncfdtr(dfn=[[3.0], [5.0]], dfd=10.0, nc=2.0, f=[0.5, 1.5])
```

Python broadcasts every input. Scalar inputs return a float; array inputs
retain the broadcast shape. Optional `out` must have exactly that shape,
be writable/aligned/contiguous binary64 and not overlap an input. Strided,
read-only and nonnative-endian inputs and empty broadcast shapes are supported.
Complex/textual inputs, incompatible shapes and invalid outputs are rejected
before calling C.

## Array review and provenance

Review of both native modules, including private root/bracketing helpers,
found no assumed-shape array dummy arguments. No shape constraints need
adding to these scalar procedures. Generated elementwise wrappers use
explicit shapes without redundant shape annotations in comments.

The bridges, policies, interface tests and localized count-floor correction
are original MIT SciFort code. Existing [numerical provenance](../CODE_PROVENANCE.md)
applies. No algorithm, coefficient, dependency or third-party implementation
was imported; there is no generator/runtime extension.
