# Discrete probability interfaces

All 20 scalar-parameter native discrete families expose `pmf`, `logpmf`, `cdf`,
`sf`, `logcdf`, `logsf`, `ppf` and `isf` through C and Python: 160 methods with
480 available C entry points (scalar, uniform-parameter bulk and elementwise
forms), preserving 60 existing scalar symbols and adding 420 symbols.
The separate [Poisson-binomial interface](poisson_binom_shapes.md) handles its
vector of Bernoulli probabilities. Sampling, likelihoods and fits remain under
their [sampling](sampling_shapes.md), [likelihood](discrete_likelihood_shapes.md)
and [fitting](fit_shapes.md) interfaces.

## Python

```python
api.binomial.pmf([0, 1, 2], n=5, p=0.4)
api.poisson.sf([1, 2, 3], mu=2.0)
api.hypergeom.cdf([0, 1, 2], M=12, n=5, N=4)
api.boltzmann.ppf([0.2, 0.5, 0.8], lambda_=0.7, N=5)
# Parameter arrays broadcast with the observations.
api.binomial.pmf([[0, 1, 2]], n=5, p=[[0.2], [0.7]])
```

Evaluation inputs are `k` for masses and tails, or `q` for quantiles. All
methods accept real inputs and broadcastable parameter arrays. `loc` defaults
to zero. Shape parameters are required, with the order below. The Python API
uses SciPy's `M`/`N` spelling; `lambda_` escapes Python's reserved `lambda`.
Native family names are retained (`geometric`, `binomial`, `negative_binomial`
correspond to SciPy's `geom`, `binom`, `nbinom`).

Results are binary64, including quantiles. Scalar calls return a scalar; array
calls preserve the input or broadcast shape. `out=` may be a writable, aligned,
C-contiguous, native-endian float64 array of that exact shape, disjoint from
every input. Read-only, strided and non-native-endian inputs are converted as
needed. Empty arrays are accepted, including empty broadcasts. Complex and
text inputs, incompatible shapes and invalid output buffers raise before a
native call. Language-specific broadcasting is handled only in Python.

## C

Include [scifort.h](../include/scifort.h). Each family has a generated header
named `scifort_generated_<family>.h` in [include](../include/). Symbols are:

- `scifort_<family>_<method>_f64`: scalar inputs and binary64 return value.
- `scifort_<family>_<method>_vec_f64`: `size_t n`, an input pointer, scalar
  parameters, output pointer and integer status pointer.
- `scifort_<family>_<method>_elementwise_f64`: `size_t n`, one pointer per input
  in native order, output pointer and integer status pointer.

All observations, probabilities, counts, shapes, locations and results are
binary64. Integer-valued native parameters are still checked by the native
routine; this interface does not round fractional values into valid integers.
The C names follow the lower-case bridge/native column below.

Uniform-parameter bulk calls accept NULL input/output pointers only when `n=0`.
Elementwise calls require valid aligned input/output storage even when empty;
all input arrays have shape `(n)`. Output must not overlap any input. Inputs
may overlap each other. Uniform bulk input/output buffers must also be disjoint.
Caller-owned buffers must hold at least `n` doubles; C cannot inspect capacity.
Lengths greater than the native default-integer maximum (including an encoded
negative length) return status 1 without changing output. NULL nonempty bulk
buffers also return status 1. Successful calls, including empty calls, return
status 0. Scalar functions have no call-level status output.

Numerical validation belongs to the native distribution: invalid parameters
return native NaNs, with bulk/elementwise status 0. Uniform bulk calls apply no
extra finite/positive-parameter filter, so the scalar, uniform and elementwise
forms have the same numerical contract. Empty calls have no elements to
validate. Use `isnan`/`isfinite` when interpreting numerical results.

## Numerical contracts and source documentation

The adapters call existing public native procedures directly. Masses at
non-lattice observations are zero (log mass is negative infinity); CDF/SF
methods follow native flooring rules. Invalid parameters, probability inputs,
NaNs, infinities and support/probability endpoints retain native results.
Direct native survival/log-tail routines are called without subtraction from
CDFs. Existing support, search, count-range and tail-accuracy limitations apply;
adding a wrapper does not enlarge a native numerical domain.

Hypergeometric PPF and ISF searches compare the smaller computed tail at each
candidate count. The tail choice depends on the candidate, rather than on
whether the input probability exceeds one half. This keeps the comparison
consistent for nearby probabilities and away from computed values near one,
where rounding of a
finite log-gamma sum can change the selected integer. Quantiles remain exact
integer-valued binary64 results; there is no tolerance allowing an off-by-one
answer. Scalar, bulk and elementwise interfaces share this behavior. See the
[portability validation](../validation/macos_probability_2026-12-04.md) for
extreme-tail bracketing and exact-combinatorial references.
The underlying finite-tail sums retain their existing accuracy limits;
probabilities within numerical error of a CDF jump remain sensitive to rounding.

Binary64 argument storage does not guarantee arbitrary-size count support.
Unless a family documents a broader domain, finite count thresholds are reviewed
only within the native default-integer range; large-count evaluation remains
subject to each native algorithm's limits.

At infinite observations SciFort returns zero mass and negative-infinite log
mass. This mathematical limit differs from some SciPy implementations: the
installed SciPy 1.15.3 Poisson PMF returns NaN at positive infinity. Tests use
the mathematical limits for these endpoints and SciPy for ordinary references.

Each reviewed [bridge source](../src/c_api/) copies the corresponding native
argument meanings/domains into trailing FORD comments. The scalar native
procedures have no assumed-shape dummy arrays. The only array dummies found in
the reviewed native modules are Wallenius's allocated work outputs; their
`(draws+1)` sizes and `0:draws` bounds are now documented in
[nchypergeom_wallenius.f90](../src/stats/nchypergeom_wallenius.f90). Native
generic interfaces and public names are unchanged. Existing
[provenance](../CODE_PROVENANCE.md) and third-party notices apply.

The interface checks exposed premature integer flooring of NaN/infinity in
beta-negative-binomial, Yule-Simon, Zipfian and Skellam tails. These now use the
existing real-valued floor helper, preserving nonfinite values until validation.
For beta-negative-binomial tails, finite nonnegative shifted counts greater
than `huge(0)` return NaN instead of overflowing the summation index. Skellam
tails reject finite shifted counts outside `[-huge(0)-1,huge(0)-1]` before
converting to an integer order. Infinity remains a valid observation with the
usual support limits. Invalid nonfinite locations are rejected in the changed
beta-negative-binomial and Skellam tail paths. Ordinary formulas are unchanged.

## Parameter order

The table lists parameters after `k`/`q`, excluding output/status arguments.
`loc` is required in C and defaults to zero in Python. Full meanings, valid
ranges and native numerical limits are documented in each native source.

| Family | Bridge/C parameters | Python parameters | Native source |
| --- | --- | --- | --- |
| `bernoulli` | `p, loc` | `p, loc` | [bernoulli.f90](../src/stats/bernoulli.f90) |
| `poisson` | `mu, loc` | `mu, loc` | [poisson.f90](../src/stats/poisson.f90) |
| `geometric` | `p, loc` | `p, loc` | [geometric.f90](../src/stats/geometric.f90) |
| `binomial` | `n, p, loc` | `n, p, loc` | [binomial.f90](../src/stats/binomial.f90) |
| `negative_binomial` | `n, p, loc` | `n, p, loc` | [negative_binomial.f90](../src/stats/negative_binomial.f90) |
| `randint` | `low, high, loc` | `low, high, loc` | [randint.f90](../src/stats/randint.f90) |
| `planck` | `lambda_, loc` | `lambda_, loc` | [planck.f90](../src/stats/planck.f90) |
| `dlaplace` | `a, loc` | `a, loc` | [dlaplace.f90](../src/stats/dlaplace.f90) |
| `logser` | `p, loc` | `p, loc` | [logser.f90](../src/stats/logser.f90) |
| `betabinom` | `n, a, b, loc` | `n, a, b, loc` | [betabinom.f90](../src/stats/betabinom.f90) |
| `hypergeom` | `m, n, draws, loc` | `M, n, N, loc` | [hypergeom.f90](../src/stats/hypergeom.f90) |
| `nhypergeom` | `m, n, r, loc` | `M, n, r, loc` | [nhypergeom.f90](../src/stats/nhypergeom.f90) |
| `boltzmann` | `lambda_, n, loc` | `lambda_, N, loc` | [boltzmann.f90](../src/stats/boltzmann.f90) |
| `betanbinom` | `n, a, b, loc` | `n, a, b, loc` | [betanbinom.f90](../src/stats/betanbinom.f90) |
| `yulesimon` | `alpha, loc` | `alpha, loc` | [yulesimon.f90](../src/stats/yulesimon.f90) |
| `zipf` | `a, loc` | `a, loc` | [zipf.f90](../src/stats/zipf.f90) |
| `zipfian` | `a, n, loc` | `a, n, loc` | [zipfian.f90](../src/stats/zipfian.f90) |
| `skellam` | `mu1, mu2, loc` | `mu1, mu2, loc` | [skellam.f90](../src/stats/skellam.f90) |
| `nchypergeom_fisher` | `m, n, draws, odds, loc` | `M, n, N, odds, loc` | [nchypergeom_fisher.f90](../src/stats/nchypergeom_fisher.f90) |
| `nchypergeom_wallenius` | `m, n, draws, odds, loc` | `M, n, N, odds, loc` | [nchypergeom_wallenius.f90](../src/stats/nchypergeom_wallenius.f90) |
