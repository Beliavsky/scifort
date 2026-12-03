# Bounded fitting interfaces and array contracts

The C/Python fitting interface exposes 109 native continuous families with ordinary and
censored methods (218 entry points), plus 21 discrete families with real and
integer observation methods (42 entry points): 260 C entry points in total. It calls the existing deterministic bounded
optimizer in [fit.f90](../src/fit.f90), through its public overloaded fit names.
The censored specifics remain private. No optimizer, stopping rule, likelihood,
or native public name is changed. This is SciFort's bounded fitting contract;
SciPy's choice of optimizer and its unrestricted `fit` conventions are not
implied by the interface.

Independent column fits are described in [Batched bounded fitting](fit_batch_c_api.md).

## Families and parameter order

Each bound, starting guess and returned parameter vector uses this order.
Equality of lower and upper bounds fixes that parameter.

| Families | Count | Parameter order |
| --- | ---: | --- |
| `normal` | 2 | mean (`loc`), standard deviation (`scale`) |
| `exponential`, `logistic`, `laplace`, `cauchy`, `rayleigh`, `halfnorm`, `halfcauchy`, `halflogistic`, `gumbel_r`, `gumbel_l`, `uniform` | 2 | `loc, scale` |
| `weibull` | 3 | `c, loc, scale` |
| `lognormal` | 3 | `s, loc, scale` |
| `gamma`, `invgamma` | 3 | `a, loc, scale` |
| `beta`, `betaprime` | 4 | `a, b, loc, scale` |
| `burr`, `burr12` | 4 | `c, d, loc, scale` |
| `chi2` | 3 | `df, loc, scale` |
| `t` | 3 | `df, loc, scale` |
| `pareto` | 3 | `b, loc, scale` |
| `f` | 4 | `dfn, dfd, loc, scale` |
| `powerlaw` | 3 | `a, loc, scale` |
| `triang` | 3 | `c, loc, scale` |
| `genpareto` | 3 | `c, loc, scale` |
| `arcsine` | 2 | `loc, scale` |
| `lomax` | 3 | `c, loc, scale` |
| `chi` | 3 | `df, loc, scale` |
| `maxwell` | 2 | `loc, scale` |
| `cosine` | 2 | `loc, scale` |
| `semicircular` | 2 | `loc, scale` |
| `anglit` | 2 | `loc, scale` |
| `moyal` | 2 | `loc, scale` |
| `hypsecant` | 2 | `loc, scale` |
| `invgauss` | 3 | `mu, loc, scale` |
| `levy` | 2 | `loc, scale` |
| `loglaplace` | 3 | `c, loc, scale` |
| `bradford` | 3 | `c, loc, scale` |
| `truncexpon` | 3 | `b, loc, scale` |
| `fisk` | 3 | `c, loc, scale` |
| `dweibull` | 3 | `c, loc, scale` |
| `alpha` | 3 | `a, loc, scale` |
| `fatiguelife` | 3 | `c, loc, scale` |
| `genlogistic` | 3 | `c, loc, scale` |
| `gennorm` | 3 | `beta, loc, scale` |
| `nakagami` | 3 | `nu, loc, scale` |
| `powernorm` | 3 | `c, loc, scale` |
| `loggamma` | 3 | `c, loc, scale` |
| `wald` | 2 | `loc, scale` |
| `gompertz` | 3 | `c, loc, scale` |
| `invweibull` | 3 | `c, loc, scale` |
| `genhalflogistic` | 3 | `c, loc, scale` |
| `exponpow` | 3 | `b, loc, scale` |
| `exponweib` | 4 | `a, c, loc, scale` |
| `powerlognorm` | 4 | `c, s, loc, scale` |
| `levy_l` | 2 | `loc, scale` |
| `weibull_max` | 3 | `c, loc, scale` |
| `rdist` | 3 | `c, loc, scale` |
| `skewcauchy` | 3 | `a, loc, scale` |
| `dgamma` | 3 | `a, loc, scale` |
| `laplace_asymmetric` | 3 | `kappa, loc, scale` |
| `truncnorm` | 4 | `a, b, loc, scale` |
| `loguniform` | 4 | `a, b, loc, scale` |
| `foldnorm` | 3 | `c, loc, scale` |
| `foldcauchy` | 3 | `c, loc, scale` |
| `recipinvgauss` | 3 | `mu, loc, scale` |
| `truncpareto` | 4 | `b, c, loc, scale` |
| `exponnorm` | 3 | `K, loc, scale` |
| `johnsonsb` | 4 | `a, b, loc, scale` |
| `johnsonsu` | 4 | `a, b, loc, scale` |
| `trapezoid` | 4 | `c, d, loc, scale` |
| `mielke` | 4 | `k, s, loc, scale` |
| `gibrat` | 2 | `loc, scale` |
| `wrapcauchy` | 3 | `c, loc, scale` |
| `genextreme` | 3 | `c, loc, scale` |
| `kappa3` | 3 | `a, loc, scale` |
| `kappa4` | 4 | `h, k, loc, scale` |
| `truncweibull_min` | 5 | `c, a, b, loc, scale` |
| `gengamma` | 4 | `a, c, loc, scale` |
| `halfgennorm` | 3 | `beta, loc, scale` |
| `argus` | 3 | `chi, loc, scale` |
| `erlang` | 3 | `a, loc, scale` |
| `crystalball` | 4 | `beta, m, loc, scale` |
| `jf_skew_t` | 4 | `a, b, loc, scale` |
| `pearson3` | 3 | `skew, loc, scale` |
| `rel_breitwigner` | 3 | `rho, loc, scale` |
| `genexpon` | 5 | `a, b, c, loc, scale` |
| `skewnorm` | 3 | `a, loc, scale` |
| `tukeylambda` | 3 | `lambda, loc, scale` |
| `rice` | 3 | `b, loc, scale` |
| `dpareto_lognorm` | 6 | `u, s, a, b, loc, scale` |
| `vonmises` | 3 | `kappa, loc, scale` |
| `vonmises_line` | 3 | `kappa, loc, scale` |
| `kstwobign` | 2 | `loc, scale` |
| `irwinhall` | 3 | `n, loc, scale` |
| `ksone` | 3 | `n, loc, scale` |
| `kstwo` | 3 | `n, loc, scale` |
| `levy_stable` | 4 | `alpha, beta, loc, scale` |
| `studentized_range` | 4 | `k, df, loc, scale` |
| `ncx2` | 4 | `df, nc, loc, scale` |
| `ncf` | 5 | `dfn, dfd, nc, loc, scale` |
| `geninvgauss` | 4 | `p, b, loc, scale` |
| `norminvgauss` | 4 | `a, b, loc, scale` |
| `genhyperbolic` | 5 | `p, a, b, loc, scale` |
| `nct` | 4 | `df, nc, loc, scale` |
| `gausshyper` | 6 | `a, b, c, z, loc, scale` |
| `landau` | 2 | `loc, scale` |

Parameterizations and supports are those of the native likelihoods. For example,
gamma scale is its inverse rate, lognormal scale is `exp(mean(log(x-loc)))`, and
beta/uniform scale is support width. See [censored likelihood contracts](censored_shapes.md).

Bounds must be finite and ordered componentwise. A supplied guess must be finite;
the native optimizer clips it to the bounds. When absent, the native optimizer
uses its existing midpoint rule. A caller should choose representable bounds
and starting values: the wrapper does not replace native midpoint, step-size or
likelihood arithmetic for extreme finite bounds. Positive scale and valid shape
domains are enforced by the native family objective. A box containing no finite
objective returns native status 3 rather than a fabricated estimate.

Existing restrictions on **censored** fits remain:

- Lognormal, Gibrat and gamma require fixed location. Exact observations at the fixed
  lower endpoint are rejected by the censored gamma routine.
- Beta requires fixed location and width, a finite upper support edge, and no
  exact observations at either endpoint. Equal finite interval endpoints count
  as exact observations for this restriction.
- Other family-specific numerical limitations remain those of their native
  likelihood. Bounds do not expand the supported numerical domains.

## Coupled shape parameters

The expanded interface includes five-parameter vectors:
`truncweibull_min(c,a,b,loc,scale)` and `genexpon(a,b,c,loc,scale)`.
Each component has its own lower/upper bound; those independent bounds do not
express a relationship between different shape parameters. Choose boxes with a
valid region or fix shapes with equal bounds. Invalid trial parameters retain
the native objective behavior; a box with no finite objective returns status 3.

| Family | Relationships between shape parameters |
| --- | --- |
| `truncnorm` | `a<b`; standardized truncation bounds |
| `loguniform` | `0<a<b`; standardized support cutoffs |
| `truncpareto` | `b!=0`, `c>1`; negative power is a SciFort extension |
| `trapezoid` | `0<=c<=d<=1`; plateau endpoints in standardized support |
| `truncweibull_min` | `c>0`, `0<=a<b`; Weibull shape followed by standardized cutoffs |
| `johnsonsb`, `johnsonsu` | finite signed `a`, positive `b` |
| `crystalball` | `beta>0`, `m>1` |
| `genexpon` | `a,b,c>0` |

These relationships are necessary, with additional representability and
numerical-domain restrictions inherited from the likelihoods. In particular,
Kappa4, generalized gamma, Crystal Ball and truncated families retain their
[documented native limits](censored_shapes.md#multi-shape-batch-limits).
The adapters do not widen those domains. Censored Gibrat requires fixed
location, just as its native fit overload does.

## Specialist fitting contracts

All 109 native continuous families now have ordinary and censored fitting
interfaces. The six-parameter vectors are `dpareto_lognorm(u,s,a,b,loc,scale)`
and `gausshyper(a,b,c,z,loc,scale)`; their output buffers must hold exactly six
parameters. These interfaces retain native parameterization and domain limits.

| Families | Contract retained by the interface |
| --- | --- |
| `irwinhall`, `ksone`, `kstwo` | First parameter `n` is integer-valued. Lower bounds are rounded up, upper bounds down; guesses are clipped, rounded with native `anint`, then clipped again. An interval containing no integer is invalid input (status 2). |
| `levy_stable` | S1 parameterization; supported alpha/beta subsets remain those of the native likelihood. No conversion to S0 is performed. |
| `studentized_range` | Real-valued `k`; supported finite degrees are `[1,100]` and `>=1e5`. The intermediate range is unsupported. Bounds/guesses remain finite even though likelihood evaluation also accepts infinite degrees. |
| `vonmises`, `vonmises_line` | Censored fits use the fixed affine `[-pi,pi]` branch, without wrapping observations or limits. Censored `vonmises` fitting is a **SciFort extension**. |
| Noncentral and generalized-hyperbolic families | Existing coupled shape bounds, finite-precision and representability limits apply. |

Censored `irwinhall` and `kstwo` support `n` in `[1,32]`; `ksone` supports
`n` in `[1,100]`. Integer projection does not widen these numerical domains.
See the [one-shape limits](censored_shapes.md#remaining-one-shape-batch-limits) and
[multi-shape limits](censored_shapes.md#multi-shape-batch-limits) for full native
restrictions, including stable, noncentral and generalized-hyperbolic subsets.
A finite box wholly outside a supported likelihood domain yields no finite
objective (native status 3), rather than an extrapolated fit.

## Array contracts

| Path | Required arrays and relationships |
| --- | --- |
| Ordinary bridge | `data(n)`; `lower(np)`, `upper(np)`, `guess(np)`, `params(np)` |
| Censored bridge | `uncensored(nu)`, `left(nl)`, `right(nr)`, `interval_lower(ni)`, `interval_upper(ni)`; the same four parameter vectors `(np)` |
| Native ordinary family procedures | `data(n_obs)`; explicit-shape bounds/guess of the family count in the table, except variable-length Poisson-binomial vectors |
| Shared native `bounded_fit` | `n_params=size(lower)>=1`; `upper`, optional `guess`, and `integral` all `(n_params)`; `data(n_obs)` may be empty when censored data is supplied |
| Native `evaluate_family` | `params(n_params)` in the selected family's canonical order; `data(n_obs)` ignored when censored data is supplied |
| Native `project_point` | `n_params=size(point)`; `point`, `lower`, `upper`, `integral` all `(n_params)`; empty vectors give an empty projection |
| Private result copier | `params(np)` must match the native allocated parameter result exactly |

The generated C adapters use explicit lengths and explicit-shape interoperable
arrays. See the [generated contracts](fit_bridge_shapes.md),
[bridge](../src/c_api/fit_bridge.f90), and [C header](../include/scifort_generated_fit.h).
For fixed-count families, the family count must equal `np`, not merely fit
inside a larger buffer. Poisson-binomial uses all `np-1` probability entries.
The native ordinary API's empty-data behavior is unchanged; these foreign
adapters deliberately require at least one observation for fitting.

All input/output buffers must be valid and disjoint, including a valid address
for zero-length groups. No null-pointer checks are provided. Parameter outputs
are caller-owned and no memory, derived type, logical value or descriptor crosses
the C ABI. Nothing is retained after the call. The Python facade accepts
read-only, strided and aliased inputs and supplies disjoint C buffers.

Ordinary observations and exact/left/right censored observations must be finite.
The bridge rejects empty samples. Censored group lengths are independent and may
be zero; their total must be nonzero and fit a native default integer. Intervals
must be ordered and have no NaNs. Equal finite endpoints represent exact data;
one infinite endpoint represents one-sided censoring. Two infinite endpoints
are invalid. Data outside a family's support can produce no finite objective.

The C boundary takes `has_guess` as integer 0 or 1. A guess vector of length `np`
is always required; it is ignored, including its values, when `has_guess=0`.
`max_iter` and `tolerance` are passed to the native optimizer. The Python defaults
are 1000 sweeps and `sqrt(epsilon(binary64))`, respectively. Invalid iteration
limits or tolerances retain native invalid-input status.

## Results and errors

Adapter `status` is independent of native `fit_status`:

| Adapter status | Meaning |
| ---: | --- |
| 0 | A native fit result was copied, including unsuccessful optimization |
| 1 | Invalid count, array relationship or family parameter count |
| 2 | Invalid/empty observations or an invalid guess-presence flag |
| 3 | Internal native result missing or not sized as expected |

The generated wrapper rejects negative observation counts or `np<1` before
calling Fortran bridge code; it sets only adapter status 1, preserving the other
output buffers. Once the bridge is entered, it initializes parameter/objective
outputs to NaNs, counters and success to zero, and native status to 2. Native
results then replace those initial values. On adapter status 3 the available
native scalar diagnostics are retained, while parameters remain NaN.

| Native fit status | Meaning |
| ---: | --- |
| 0 | Success |
| 1 | Iteration limit; returned candidate and diagnostics remain available |
| 2 | Invalid bounds, guess, controls or family-specific fit restrictions |
| 3 | No finite objective |
| 4 | No finite MLE, when identified by the native routine |

Outputs are `params`, `nllf`, `iterations`, `evaluations`, `fit_status`, and integer
`success` (0 or 1). The wrapper copies native counters, statuses, NaNs and
infinities without reinterpreting convergence. The native success flag is not a
claim of global optimality or an uncertainty estimate.

## Python use

```python
from scifort import Scifort

api = Scifort(library_path)
ordinary = api.fit.normal([0.2, 0.4, 0.7, 0.9],
                          lower=[-1.0, 0.01], upper=[2.0, 2.0])
censored = api.fit.exponential_censored([0.2, 0.4, 0.7], right=[1.0],
                                        lower=[0.0, 0.01], upper=[0.0, 3.0])
print(ordinary.params, ordinary.success, censored.status)
```

Every continuous family listed above has `api.fit.<family>` and
`api.fit.<family>_censored`. The discrete families below have ordinary fits only.
Censored methods accept optional `uncensored`, `left`, `right`, and
`interval(ni,2)` groups. Each method requires keyword vectors `lower` and `upper`;
`guess`, `max_iter`, and `tolerance` are optional. Omitted groups are empty.

The returned `FitResult` contains an independent writable NumPy `params` array,
`nllf`, `iterations`, `evaluations`, native integer `status`, and Boolean
`success`. Adapter failures and native invalid input (status 2) raise `ValueError`;
numeric type errors may raise `TypeError`. Native statuses 1, 3 and 4 return a
result so callers can inspect failure diagnostics.

The low-level `api.fit_bridge` group returns `ArrayResult`: its `status` is the
adapter code and `outputs['fit_status']` is the native code. Its optional
`out={'params': buffer}` supplies the parameter output buffer directly. Python
high-level results do not share input storage and do not require cleanup.


## Discrete families and lattice contracts

All 21 native discrete fitting families are available as `api.fit.<family>`.
Together with the 109 continuous families, this covers all 130 named native
bounded-fit families; censored discrete fits are not provided by the native API.
Parameter bounds, guesses and results are binary64 vectors, including coordinates
constrained to integers. There is no `scale` parameter for discrete fits.

| Family | Parameter count | Parameter order | Integer coordinates |
| --- | ---: | --- | --- |
| `bernoulli` | 2 | `p, loc` | `loc` |
| `poisson` | 2 | `mu, loc` | `loc` |
| `geometric` | 2 | `p, loc` | `loc` |
| `binomial` | 3 | `n, p, loc` | `n, loc` |
| `negative_binomial` | 3 | `n, p, loc` | `n, loc` |
| `randint` | 3 | `low, high, loc` | `low, high, loc` |
| `planck` | 2 | `lambda, loc` | `loc` |
| `dlaplace` | 2 | `a, loc` | `loc` |
| `logser` | 2 | `p, loc` | `loc` |
| `betabinom` | 4 | `n, a, b, loc` | `n, loc` |
| `hypergeom` | 4 | `M, n, N, loc` | `M, n, N, loc` |
| `nhypergeom` | 4 | `M, n, r, loc` | `M, n, r, loc` |
| `boltzmann` | 3 | `lambda, N, loc` | `N, loc` |
| `betanbinom` | 4 | `n, a, b, loc` | `n, loc` |
| `yulesimon` | 2 | `alpha, loc` | `loc` |
| `zipf` | 2 | `a, loc` | `loc` |
| `zipfian` | 3 | `a, n, loc` | `n, loc` |
| `skellam` | 3 | `mu1, mu2, loc` | `loc` |
| `nchypergeom_fisher` | 5 | `M, n, N, odds, loc` | `M, n, N, loc` |
| `nchypergeom_wallenius` | 5 | `M, n, N, odds, loc` | `M, n, N, loc` |
| `poisson_binom` | len(p)+1 | `p(:), loc` | `loc` |


All integer coordinates use the existing native projection: lower bounds round
up, upper bounds round down, and guesses are clipped, rounded with `anint`, then
clipped again. A bound interval containing no integer is native invalid input
(status 2, raised as `ValueError` by Python). In particular, the existing native
negative-binomial and beta-negative-binomial bounded fits constrain `n` to
integers; this does not extend to every SciPy parameter domain. Hypergeometric
population/sample relationships and all other likelihood domain restrictions
remain in force. Choose a box with a valid region; an entirely invalid objective
returns native status 3. Integer `loc` moves the entire observation lattice.

`poisson_binom` accepts variable-length bounds/guess/output vectors of equal
length `np`. The first `np-1` entries are Bernoulli probabilities; the final
entry is integer `loc`. At least one probability (`np>=2`) is required for a
finite native fitting objective. `np=1` reaches the native no-finite-objective
status 3; `np=0` fails the interface dimension guard. Individual probabilities
may equal zero or one when the observations remain supported. The number of
trials is fixed by vector length, rather than optimized.

The C symbols are `scifort_<family>_fit_f64` for real observations and
`scifort_<family>_fit_int_f64` for C `int` observations. Both use dimensions
`n,np`, followed by `data(n),lower(np),upper(np),guess(np)`, controls, and the
same outputs/status contract as continuous fits. The generated Fortran versions
use explicit shapes. Real observations must be finite; fractional observations
are passed to the native lattice likelihood without truncation, generally
yielding status 3. Both adapters require a nonempty observation vector.

Python chooses the integer overload for integer arrays/lists and the real
overload for real arrays/lists. Integer observations must fit the reviewed
signed C integer range; out-of-range integers raise `ValueError` before calling
C. Floating input is not silently converted to integers. Strided/read-only
inputs and aliases are accepted by the high-level facade, which supplies
disjoint input buffers. Returned parameter arrays own their storage.

```python
poisson = api.fit.poisson([0, 1, 2, 3], lower=[0.01, 0], upper=[8, 0])
binomial = api.fit.binomial([0, 1, 2],
                            lower=[5, 0.01, 0], upper=[5, 0.99, 0])
poisson_binom = api.fit.poisson_binom([0, 1, 2],
                                    lower=[0.01, 0.01, 0.01, 0],
                                    upper=[0.99, 0.99, 0.99, 0])
```
