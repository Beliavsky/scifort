# Censored likelihood array contracts

The C/Python interface exposes 218 methods across 109 native censored families.
Each family has log-likelihood and negative log-likelihood (`nnlf`) methods.
This covers all 109 currently implemented native censored families. It does not
imply unrestricted numerical domains or C/Python wrappers for native fit methods.

| Group | Families (C/Python spelling) |
| --- | --- |
| Initial location-scale families | `normal`, `exponential`, `logistic`, `laplace`, `cauchy`, `rayleigh` |
| Families with shape arguments | `weibull`, `lognormal`, `gamma`, `beta` |
| Half distributions | `halfnorm`, `halfcauchy`, `halflogistic` |
| Extreme-value and heavy-tail | `gumbel_r`, `gumbel_l`, `levy`, `levy_l`, `landau` |
| Bounded | `uniform`, `arcsine`, `cosine`, `anglit`, `semicircular` |
| Other location-scale families | `maxwell`, `moyal`, `hypsecant`, `gibrat`, `wald`, `kstwobign` |
| Positive shape: gamma/inverse-Gaussian | `erlang`, `invgamma`, `invgauss`, `recipinvgauss` |
| Positive shape: symmetric/generalized | `dgamma`, `dweibull`, `loggamma`, `gennorm`, `halfgennorm`, `laplace_asymmetric` |
| Positive shape: hazard/lifetime | `genlogistic`, `gompertz`, `invweibull`, `weibull_max`, `fatiguelife` |
| Positive shape: power/heavy-tail | `powerlaw`, `fisk`, `lomax`, `pareto`, `loglaplace` |
| Positive shape: other | `kappa3`, `exponpow`, `powernorm` |
| Positive shape: bounded/truncated | `genhalflogistic`, `truncexpon`, `bradford` |
| Student and radial | `t`, `chi2`, `chi`, `nakagami`, `rdist` |
| Signed/skewed/folded shapes | `skewnorm`, `pearson3`, `genextreme`, `genpareto`, `skewcauchy`, `foldnorm`, `foldcauchy`, `tukeylambda` |
| Integer and bounded shapes | `kstwo`, `ksone`, `irwinhall`, `triang` |
| Circular | `vonmises`, `vonmises_line`, `wrapcauchy` |
| Other one-shape families | `rice`, `exponnorm`, `rel_breitwigner`, `argus`, `alpha` |
| Remaining shape/transform families | `f`, `jf_skew_t`, `betaprime`, `burr`, `burr12`, `johnsonsb`, `johnsonsu`, `genexpon`, `exponweib`, `mielke`, `powerlognorm` |
| Remaining bounded/truncated | `loguniform`, `truncpareto`, `trapezoid`, `truncnorm`, `truncweibull_min` |
| Other generalized families | `gengamma`, `kappa4`, `crystalball`, `dpareto_lognorm`, `gausshyper` |
| Specialist families | `levy_stable`, `studentized_range`, `nct`, `ncx2`, `ncf`, `geninvgauss`, `norminvgauss`, `genhyperbolic` |

The adapters call the existing native log-likelihood and negative log-likelihood
(`nnlf`) procedures in [censored.f90](../src/censored.f90); their algorithms,
public names and endpoint behavior are unchanged.

## Array shapes

| Procedure | Array constraints | Empty behavior |
| --- | --- | --- |
| Native `make_censored_data` | optional `uncensored(nu)`, `left(nl)`, `right(nr)`, `interval(ni,2)`; independent group lengths | absent or zero-length groups contribute no observations |
| 218 public procedures in `scifort_censored_bridge` | `uncensored(nu)`, `left(nl)`, `right(nr)`, `lower(ni)`, `upper(ni)`; endpoint vectors have equal lengths | all lengths may be zero; valid parameters give log-likelihood and NNLF zero |
| Private `pack_censored_samples` | the same five vector shapes; total `nu+nl+nr+ni` must fit the native default integer | copied groups, including empty groups, are local to the call |
| Native normal/exponential/logistic/Laplace/Cauchy/Rayleigh density, tail and interval callbacks, plus shared `location_scale_z` and Cauchy/Rayleigh distance/hazard helpers | `params(2)` contains location and positive scale | length must be exactly two |
| Native Weibull PDF, CDF, SF, interval and log-hazard helpers | `params(3)` contains positive shape, location and positive scale | length must be exactly three |
| Native lognormal PDF/CDF/SF, interval, standardization and log-coordinate helpers | `params(3)` contains positive log standard deviation, location and positive scale | length must be exactly three |
| Native gamma PDF/CDF/SF, interval and scaled-coordinate helpers | `params(3)` contains positive shape, location and positive inverse rate | length must be exactly three |
| Native beta parameter, distance/coordinate, density, tail and interval helpers | `params(4)` contains positive first/second shapes, location and positive support width | length must be exactly four |
| Native Maxwell, Moyal, Levy/reflected Levy, hypsecant and half-distribution helpers | `params(2)` contains location and positive scale | length must be exactly two |
| Native Kolmogorov limiting-law `kt_*` helpers | `p(2)` contains location and positive scale | length must be exactly two |
| Native shared Gumbel helpers | `params(3)` contains location, positive scale, direction (+1 or -1) | length must be exactly three |
| Native compact-family helpers | `params(3)` contains family code (1 cosine, 2 anglit, 3 semicircular), center, rounded half-width | length must be exactly three |
| Native inverse-Gaussian `ig_*` helpers used by Wald | `params(4)` contains positive shape, location, scale, reciprocal direction; Wald fixes shape and direction to 1 | length must be exactly four |
| Native power-law helpers used by uniform, and arcsine interval helper | `params(4)` contains beta shapes, location and width; uniform fixes shapes to 1, arcsine fixes both to 0.5 | length must be exactly four |
| Native specialist `sp_*`, `ld_left`, `nt_integral` helpers used by Landau | `p(38)` contains family, location, scale, shapes (4:6), nodes (7:22), weights (23:38) | length must be exactly 38 |
| Native positive-shape density/tail/interval helpers, including reflected Weibull, inverse gamma, double gamma/Weibull, log gamma, asymmetric Laplace, hazards and lifetime transforms | `params(3)` contains positive shape, location and scale, except generalized half-logistic where slot 3 is the rounded support width | length must be exactly three |
| Native generalized-normal helpers | `params(6)` contains power, location, scale, reciprocal power, log normalizer, overflow flag | length must be exactly six |
| Native truncated-exponential helpers | `params(4)` contains positive shape, location, rate scale and rounded width | length must be exactly four |
| Native Bradford helpers | `params(4)` contains positive shape, unused slot, location and support width | length must be exactly four |
| Native Burr-XII helpers used by Fisk | `params(4)` contains shapes `c,d`, location and scale; Fisk fixes `d=1` | length must be exactly four |
| Generic native `censored_loglikelihood` and `tail_interval` | `params(:)` has the length required by the supplied callbacks | no universal parameter-vector length |

See the [generated bridge contracts](censored_bridge_shapes.md) and
[bridge source](../src/c_api/censored_bridge.f90). The native constructor copies
its inputs. No pointers, observations or derived-type objects are retained by the
new stateless adapters.

## Data and numerical conventions

Exact observations and left/right censoring limits must be finite. Interval
endpoints must be ordered and cannot contain NaNs. Equal finite endpoints
represent an exact observation, using a density rather than zero interval mass.
One endpoint may be infinite: `(-inf,b)` means left censoring and `(a,+inf)` means
right censoring. Both endpoints infinite are invalid. Observations below a
family's support are valid data and retain native zero-density/probability rules.

Location is finite; scale is finite and strictly positive. Weibull shape `c` is
finite and strictly positive. Normal scale is its standard deviation; exponential
scale is its inverse rate. Weibull uses `((x-loc)/scale)**c` as cumulative hazard
on its support. Lognormal `s` is the standard deviation of `log(x-loc)` and
`scale` is `exp(mean(log(x-loc)))`. Gamma `a` is its shape and `scale` its inverse
rate. Beta `a,b` are its shapes and `scale` is its support width. The Weibull,
lognormal, gamma and beta shape parameters are finite and positive.
Other families have the distinct shape domains listed below.
Logistic uses its standard location/scale convention; Laplace scale is the mean
absolute deviation about `loc`; Cauchy scale is its half width at half maximum.
Rayleigh support starts at `loc` and its cumulative hazard is
`0.5*((x-loc)/scale)**2`. None of these four families takes a shape parameter.
Beta additionally requires a finite rounded upper support edge: when `loc > 0`,
`scale <= huge(1.0_dp)-loc`. Violating this native limit returns status 2 even
for empty observations. No additional upper-edge representability requirement
is introduced by the wrappers. Uniform and arcsine use this same finite-upper-edge
rule; they retain the native acceptance of a rounded upper edge equal to `loc`
for valid empty samples.

Cosine, anglit and semicircular instead use a rounded half-width `h`:
`pi*scale`, `(pi/4)*scale` and `scale`, respectively, using the native rounded
constants and multiplication. Both edges must be finite and distinguishable from
the center: `h <= huge(1.0_dp)-abs(loc)`, `loc+h > loc`, `loc-h < loc`.
Cosine first rejects scales whose multiplication by pi would overflow.
Their adapters validate parameters by evaluating the native empty-data likelihood,
which is zero for valid parameters. This reuses the native support guards without
reimplementing endpoint arithmetic. Invalid bounded parameters return status 2
and NaN even for empty input. Other calls retain the native numerical result.

Gibrat fixes the lognormal shape to one; Wald fixes the inverse-Gaussian shape to
one. Levy_L and Gumbel_L reflect their corresponding right-sided families.
The remaining additions have the existing native location/positive-scale
parameterization and no shape argument at the boundary.

Impossible observations can give log-likelihood `-inf` and NNLF `+inf`. Infinite
endpoint densities and indeterminate sums retain the native `+inf` or NaN result
with status 0. Status reports call validity, not finiteness of the answer.
Native numerical limitations also remain: for example, unsupported beta
scaled-underflow expansions can yield NaN with status 0. These are not reclassified
as invalid calls. Stable native interval algorithms are reused, including intervals whose rounded
CDF values coincide and far-tail intervals.

## Positive-shape batch limits

All 26 newly added shape arguments are finite and strictly positive. Their
adapters first validate the scalar shape/location/scale, then evaluate the native
empty-sample log-likelihood to retain every additional native restriction. Valid
empty samples contribute zero. Rejected native parameter sets give status 2 and
NaN; a valid call's numerical NaN or infinity retains status 0.

- Generalized-normal powers require a representable finite reciprocal. A native
  overflow flag for the normalization remains a valid parameter state; it is not
  converted into a new parameter rejection.
- Generalized half-logistic stores rounded physical width `scale/c`; it must be
  finite and yield a finite, distinguishable upper support edge.
- Truncated exponential stores rounded width `b*scale`; it must be positive,
  finite and yield a finite, distinguishable upper support edge.
- Power-law and Bradford retain the native beta-style finite-upper-edge rule,
  including its existing behavior for a rounded edge equal to `loc`.
- Erlang retains the native acceptance of positive noninteger `a`; the adapter
  introduces no integer-only restriction. Its likelihood agrees with gamma.
- Inverse-Gaussian methods keep the native parameter name `mu_shape`, which is
  SciPy's `mu` shape parameter. It is a required Python keyword.
- Pareto's `loc` is a support shift; its lower support edge is `loc+scale`.
  Maximum Weibull uses `loc` as its upper support endpoint.

Native numerical limitations and endpoint conventions are unchanged. The
[bridge source](../src/c_api/censored_bridge.f90) delegates these checks to the
native routines; it does not reimplement their support arithmetic or expand their
supported numerical regimes.

## C ABI

Each symbol is named `scifort_<family>_censored_<method>_f64`, with family spellings
listed above and methods `loglikelihood`, `nnlf`.
Argument order is:

```text
nu, nl, nr, ni, uncensored, left, right, lower, upper,
[family shape parameters], loc, scale, value, status
```

| Family | Shape parameters in C order | Required Python keywords |
| --- | --- | --- |
| The 25 location-scale-only families | none | none |
| Minimum Weibull | `c` | `c` |
| Lognormal | `s` | `s` |
| Gamma | `a` | `a` |
| Beta | `a, b` | `a`, `b` |
| Erlang, inverse gamma, double gamma, power-law, kappa3 | `a` | `a` |
| Inverse Gaussian, reciprocal inverse Gaussian | `mu_shape` | `mu_shape` |
| Generalized normal, half generalized normal | `beta` | `beta` |
| Asymmetric Laplace | `kappa` | `kappa` |
| Pareto, exponential-power, truncated exponential | `b` | `b` |
| Other families in the 26-family positive-shape batch | `c` | `c` |

Counts are nonnegative C `int` values; scalar parameters are `double` values.
Inputs are explicit-length contiguous binary64 vectors. `value` and `status` are
caller-owned output pointers. All pointers must be valid, including zero-length
inputs; buffers are disjoint and output pointers non-null. No null-pointer checks
are supplied. The C ABI uses separate endpoint vectors, avoiding a matrix layout
convention for C callers. The generated Fortran wrappers use explicit shapes;
native numerical procedures retain assumed shapes and derived types.

| Status | Meaning and outputs |
| --- | --- |
| 0 | valid call evaluated; result may be finite, infinite or NaN |
| 1 | negative C extent, or native count/shape error; negative C extents preserve `value`; native errors set it to NaN |
| 2 | invalid distribution parameters or censored data; `value` is NaN |

The C caller supplies the same `ni` for both endpoint buffers; insufficient
storage cannot be detected. Native adapter calls additionally check equal endpoint
lengths. Python checks vector ranks and matching shapes before C entry.

## Python

`api.censored.<family>_loglikelihood` and `api.censored.<family>_nnlf` return
Python floats for each family listed above.
The first argument is optional `uncensored`; keywords are `left`, `right`,
`interval`, `loc=0.0`, `scale=1.0`, plus the family shape keywords listed above.
Omitted groups are empty. `interval` has shape `(ni,2)` with lower/upper columns;
`[]` is also accepted as an empty interval group. Strided, read-only and overlapping
inputs are accepted through conversion/copying; inputs are not modified. No NumPy
broadcasting of parameters is provided. Invalid calls raise `ValueError` (invalid
numeric types may raise `TypeError`).

The lower-level `api.censored_bridge.<family>_<method>` methods take five input
vectors and return an `ArrayResult` containing `status` and scalar `value`.

## Remaining one-shape batch limits

These 25 families add 50 methods. Shape arguments are scalar keywords in Python;
the C ABI passes them by value before `loc,scale`. Native empty-data validation
preserves every existing parameter and support-representability restriction.
No numerical domain was expanded by adding these interfaces.

| Family | Python keyword | Existing native shape domain |
| --- | --- | --- |
| `t` | `df` | `[2*tiny,1e6]`, or positive infinity (normal limit) |
| `chi2`, `chi` | `df` | `(0,2e6]`, with rounded `df/2 > 0` |
| `nakagami` | `nu` | `(0,1e6]`; flat bridge/C scalar is named `nu_shape` to distinguish it from observation count `nu` |
| `rdist` | `c` | `(0,1e6]`, with rounded `c/2 > 0` |
| `skewnorm` | `a` | `[-10,10]` |
| `pearson3` | `skew` | `abs(skew)<1.6e-5` uses normal; otherwise `0.002<=abs(skew)<=2000`; the intervening gap is unsupported |
| `genextreme` | `c` | `[-100,100]`; zero or `abs(c)>=1e-6` |
| `genpareto` | `c` | any finite value, including zero |
| `skewcauchy` | `a` | `(-1,1)` |
| `foldnorm`, `foldcauchy` | `c` | finite and nonnegative |
| `tukeylambda` | `lam` | `[-5,5]`; zero or `abs(lam)>=1e-6` |
| `kstwo`, `irwinhall` | `n` | integer-valued binary64 in `[1,32]` |
| `ksone` | `n` | integer-valued binary64 in `[1,100]` |
| `triang` | `c` | `[0,1]`, including endpoint modes |
| `vonmises`, `vonmises_line` | `kappa` | `[0,100]` |
| `wrapcauchy` | `c` | `(0,0.99]` |
| `rice` | `b` | `[0,10]` |
| `exponnorm` | `k` | `[0.01,100]` |
| `rel_breitwigner` | `rho` | `[0.1,100]` |
| `argus` | `chi` | `[1e-6,100]` |
| `alpha` | `a` | `[1e-6,100]` |

Except for the positive-infinity `t` limit, shape values must be finite.
`tiny` and `huge` refer to binary64 model bounds. All families require finite
location and finite positive scale. Additional native restrictions remain:

- `rdist` requires scale at most `huge/2`, finite beta-transformed support,
  and rounded edges distinguishable from the center.
- Negative `genpareto` requires a finite positive rounded width `scale/(-c)`
  and a finite upper edge strictly above `loc`.
- Positive `tukeylambda` requires normal scale, `abs(loc)/scale<=10`,
  rounded half-width `scale/lam<=huge/4`, and finite edges distinct from `loc`.
- `kstwo` requires normal scale at most `huge/2`, `abs(loc)/100<=scale`,
  a finite upper edge and distinct rounded lower edge/interior knot.
- `ksone` requires normal scale at most `huge/4`, `abs(loc)/scale<=10`,
  and a finite upper edge strictly above `loc`.
- `irwinhall` and the two von Mises names require normal scale and
  `abs(loc)/scale<=1e4`. With extent `n` or `pi`, respectively, scale is at
  most `huge/(2*extent)` and `abs(loc)<=huge-scale*extent`.
- `wrapcauchy` requires normal scale, `abs(loc)/scale<=10`, scale at most
  `huge/(4*pi)`, and a finite upper edge `loc+2*pi*scale > loc`.
- `triang` retains the native trapezoid finite-upper-edge restriction.

Censored `vonmises` is a **SciFort extension**: it uses ordinary censoring on
the fixed affine `[-pi,pi]` branch, exactly as `vonmises_line`, rather than
wrapping observations or censoring limits. Both names return zero density
outside that branch. Wrapped Cauchy retains its fixed affine `[0,2*pi]` support.

### Additional native helper shapes

All lengths below are exact. These are private callback contracts, not C buffers.
Their trailing FORD comments record the required vector sizes.

| Helpers | Parameter layout |
| --- | --- |
| `skew_t_*` | `(4)`: shapes `a,b`, location, scale; Student t fixes both shapes to `df/2` |
| `betaprime_*` | `(np)`: `np=4` for beta prime, `np=5` for F; shapes, location, scale, optional fifth log ratio `log(dfn/dfd)` |
| `gamma_power_*` | `(5)`: gamma shape, location, scale, log rate, power |
| `rdist_*` | `(4)`: two half-shapes, rounded lower edge, full width |
| Folded, skew-Cauchy, generalized-extreme-value, alpha | `(3)`: shape, location, scale |
| `pe_*` | `(5)`: skew, location, scale, signed `2/skew`, gamma shape; final two zero in normal branch |
| `genpareto_*` | `(4)`: shape, location, scale, bounded width (zero for nonnegative shape) |
| `tl_*` | `(5)`: lambda, location, scale, finite lower/upper edges when lambda is positive |
| `kw_*` | `(38)`: sample size, location, scale, lower edge, upper edge, interior knot, nodes `(7:22)`, weights `(23:38)` |
| `ko_*`, `wc_*`, `rb_*` | `(4)`: shape, location, scale, upper edge (KS/wrapped Cauchy) or log density normalizer (Breit-Wigner) |
| `nm_*` | `(39)`: family, location, scale, shapes `(4:7)`, nodes `(8:23)`, weights `(24:39)`; family 1 is exponnorm, 2 skewnorm, 3 double-Pareto lognormal |
| `bd_*` | `(40)`: family, location, scale, shapes `(4:7)`, log normalizer `(8)`, nodes `(9:24)`, weights `(25:40)`; family 1 gausshyper, 2 Irwin-Hall, 3 von Mises |
| `pm_*` | `(7)`: family, location, scale, two component shapes, Poisson mean, transform ratio; Rice fixes family 2, first shape 1, unused second shape 0, mean `b*b/2`, ratio 1 |
| `ag_*` | `(5)`: chi, location, scale, log half-squared shape, log gamma normalizer |
| `trapezoid_*` | `(4)`: plateau start/end, location, width; triangular distribution sets both plateau endpoints to `c` |
| `tt_small_mass` | `(np)`: `np=2` for family 1 (Kolmogorov limit), `np=4` for families 2/3 (wrapped Cauchy/Breit-Wigner) |

## Multi-shape batch limits

The final 29-family batch adds 58 methods through the existing reviewed policy.
Shapes are required keyword arguments in high-level Python and binary64 values
passed before `loc,scale` in the C ABI. Order is the order shown below, matching
the native API. All shapes must be finite except studentized-range `df`, which
also accepts positive infinity. Signed and zero values are accepted only where
specified. The adapters reuse native empty-data validation; they do not expand
supported parameter domains.

| Family | Ordered shape keywords | Existing native domain |
| --- | --- | --- |
| `levy_stable` | `alpha,beta` | S1 convention; `alpha` in `[1.25,1.75]` with `abs(beta)<=0.9`, plus special cases `alpha=2, abs(beta)<=1`; `alpha=1,beta=0`; `alpha=0.5,beta=+1` or `-1` |
| `studentized_range` | `k,df` | real `k` in `[2,100]`; `df` in `[1,100]` or `>=1e5` (asymptotic, including positive infinity); intermediate degrees unsupported |
| `nct` | `df,nc` | `df` in `[0.5,100]`, `nc` in `[-10,10]` |
| `ncx2` | `df,nc` | `df` in `[0.1,2000]`, `nc` in `[0,100]` |
| `ncf` | `dfn,dfd,nc` | each degree in `[0.1,2000]`, `nc` in `[0,100]` |
| `geninvgauss` | `p,b` | `p` in `[-5,5]`, `b` in `[0.5,10]` |
| `norminvgauss` | `a,b` | `a` in `[0.5,10]`, `abs(b)<=0.8*a` |
| `genhyperbolic` | `p,a,b` | `p` in `[-5,5]`, `a` in `[0.5,10]`, `abs(b)<=0.8*a` |
| `dpareto_lognorm` | `u,s,a,b` | `u` in `[-100,100]`, `s` in `[0.01,10]`, `a,b` in `[0.01,100]` |
| `gausshyper` | `a,b,c,z` | `a,b` in `[0.1,20]`, `c` in `[-10,10]`, `z` in `[-0.5,10]` |
| `kappa4` | `h,k` | both in `[-10,10]`; each is zero or has magnitude at least `1e-6`; when `h>0`, `k*log(h)<=log(10)` and finite support bounds must be ordered |
| `crystalball` | `beta,m` | `beta` in `[1e-6,100]`, `m` in `(1,1e6]` |
| `gengamma` | `a,c` | `a` in `[tiny,1e6]`, `1e-6<=abs(c)<=1e6` |
| `truncnorm` | `a,b` | finite standardized bounds `-100<=a<b<=100`; finite normal interval normalizer |
| `truncweibull_min` | `c,a,b` | `c` in `[1e-6,1e6]`, finite standardized bounds `0<=a<b` |
| `f` | `dfn,dfd` | each at least `2*tiny`, half-shape sum at most `1e6` |
| `jf_skew_t` | `a,b` | each at least `tiny`, sum at most `1e6` |
| `loguniform` | `a,b` | `0<a<b`, with representable scaled cutoffs |
| `truncpareto` | `b,c` | nonzero `b` of either sign; `c>1`, with representable scaled cutoffs |
| `johnsonsb`, `johnsonsu` | `a,b` | finite signed `a`, positive `b` |
| `genexpon` | `a,b,c` | all positive |
| `exponweib` | `a,c` | both positive |
| `mielke` | `k,s` | both positive |
| `powerlognorm` | `c,s` | both positive |
| `betaprime` | `a,b` | both positive; the native half-sum guard rejects overflow of their sum |
| `trapezoid` | `c,d` | `0<=c<=d<=1`, including triangular and uniform limits |
| `burr`, `burr12` | `c,d` | both positive |

The negative-power option `truncpareto(b<0)` is a **SciFort extension** to SciPy's
positive-power domain. The existing native option is preserved; tests compare it
with an independent finite-interval power-density calculation. Positive powers
are compared with SciPy. Generalized gamma's negative power is shared with SciPy.

All families require finite location and finite positive scale. Existing
representability guards remain part of the contract:

- Stable and studentized-range likelihoods require normal scale at most
  `huge/100`, with `abs(loc)/1e4<=scale`.
- Noncentral F requires its transformed scale `scale*dfd/dfn` to remain within
  the native overflow/normal-underflow guards.
- Gauss-hypergeometric uses the shared bounded-family checks: normal scale,
  `abs(loc)/scale<=1e4`, scale at most `huge/2`, and
  `abs(loc)<=huge-scale`.
- Johnson SB requires finite, distinct rounded support edges. Trapezoid retains
  the shared beta finite-upper-edge rule, including its existing rounding behavior.
- Loguniform and truncated Pareto require positive ordered rounded physical
  cutoffs, finite upper support and distinguishable shifted lower/upper edges.
  Their scaled cutoff products must remain finite.
- Truncated normal/Weibull require `abs(loc)<=huge/4`. Each nonzero rounded
  `scale*a` and `scale*b` must be normal and at most `huge/4` in magnitude;
  zero products are allowed only for zero standardized bounds. Physical endpoints
  must be ordered and each nonzero endpoint normal. The native location-to-window
  bound is `abs(loc)/(scale*(b-a))<=1e4`, evaluated logarithmically.
  For windows narrower than `1e-4*max(1,abs(a),abs(b))`, location must be zero
  and scale an exact power of two. These constraints preserve narrow-window
  normalization without introducing a new numerical approximation.

### Final native helper shapes

| Helpers | Exact parameter-vector layout |
| --- | --- |
| `ls_*` | `(36)`: alpha, location, scale, beta, nodes `(5:20)`, weights `(21:36)` |
| `sr_*` | `(36)`: k, location, scale, encoded df (zero for asymptotic), nodes `(5:20)`, weights `(21:36)` |
| `integrated_censored_interval` | `(36)`: the caller's stable/range vector, paired with its callbacks |
| `bk_*` | `(39)`: family, location, scale, order p, tail shape, skew shape, log normalizer, nodes `(8:23)`, weights `(24:39)` |
| `sp_*` for nct | `(38)`: family 1, location, scale, df, nc, log integration normalizer, nodes `(7:22)`, weights `(23:38)` |
| `pm_*` for ncx2/ncf | `(7)`: family, location, scale, half-degrees, second half-degree or unused slot, half noncentrality, transform ratio |
| `cb_*` | `(6)`: beta, location, scale, m, log denominator, log tail weight |
| `k4_*` | `(6)`: h, location, scale, k, standardized lower/upper bounds (zero sentinel when absent) |
| `gg_*` | `(5)`: gamma shape, location, scale, zero log rate, signed power |
| `trunc_setup`, `tn_*`, `tw_*` | `(8)`: power (unused for normal), standardized a/b, location, scale, physical lower/upper endpoints, log normalizer or log Weibull hazard span |
| `f_interval` | `(5)`: half-degrees, location, scale, log numerator/denominator ratio |
| `bounded_power_*` | `(4)`: power, location, positive ordered physical cutoffs; loguniform fixes power to zero |
| Johnson, exponentiated-Weibull, Mielke, power-lognormal and Burr helpers | `(4)`: two shapes, location, scale |
| `genexpon_*` | `(5)`: positive a/b/c, location, scale |

The previously documented `(39)` normal-mixture and `(40)` bounded-family
vectors also cover double-Pareto lognormal and Gauss-hypergeometric. Shared
beta-prime helpers accept `(4)` for beta prime and `(5)` for F, whose fifth slot
is `log(dfn/dfd)`. All native algorithms, endpoints, successful NaN/infinity
results and numerical limitations remain unchanged.
