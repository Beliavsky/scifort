# Probability-plot argument and shape contracts

The [native probability-plot module](../src/stats/probability_plot.f90) now has
procedure summaries and trailing FORD dummy comments throughout its 23
procedures, including its abstract quantile callback and private helpers.
The review covers 33 colon-bound array declarations, including allocated
outputs. Only comments changed; executable source and numerical behavior match
the previous committed version.

## Public entry points

| Procedure | Array relationships and empty behavior |
| --- | --- |
| `probplot` | m=size(x)>=0; allocated theoretical quantiles osm and sorted responses osr each have shape (m). Empty input gives empty arrays, NaN slope/intercept and correlation zero. |
| `ppcc_max` | Requires a nonempty sample. Optional bracket has b=2 or 3 strictly increasing entries. Two entries seed an expanding search; three fix the outer interval. |
| `ppcc_plot` | g is optional n, default 80, with g>=0. Shape grid and correlation outputs both have length g; an empty sample gives zero correlations at those grid points. |
| `boxcox_normplot` | For nonempty x, both outputs have length g=n (default 80), g>=0; input observations must be positive. Empty x returns two empty arrays before checking grid settings. |
| `yeojohnson_normplot` | Uses the same grid/output lengths and empty behavior without a positive-input requirement. |

The normality-plot bounds must be increasing for nonempty samples; PPCC plot
bounds must always increase. Allocatable outputs are allocated by Fortran;
callers do not supply capacities to these native routines. An empty sample in
`probplot` is handled before fitting and distribution/callback evaluation.

## Distribution parameter vectors and callbacks

For named quantile calls, pcount is the number of supplied parameters, with
zero when sparams is absent. Zero-shape families accept 0 through 2 entries
(loc and scale), while one-shape families require 1 through 3 entries
(shape, optional loc, optional scale). The parser defaults to loc=0 and scale=1
and checks counts before indexing. The generic helper documents
nshapes<=pcount<=nshapes+2 for nonnegative nshapes.

The abstract callback defines its own parameter-vector contents and length;
no universal fixed length is imposed. `probplot` forwards supplied sparams
unchanged or passes an empty vector. Shape-correlation/PPCC calls pass a
one-entry vector containing the current shape. Named-family parameter
requirements must not be imposed on arbitrary callbacks.

## Private helper contracts

The linear-fit helper requires matching finite shape-(m) samples with m>=2
for a valid fit. Arbitrary candidate lengths are safe to pass: unequal,
short or nonfinite samples return NaN coefficients/correlation before paired
indexing. Constant x gives NaN coefficients and correlation; constant y gives
NaN correlation. The correlation wrapper inherits these guards.

Filliben-probability and linspace outputs are allocated with length n>=0;
zero gives an empty array. A one-entry linspace grid contains the lower
endpoint. Sorting accepts any length, including zero, and places NaNs after
other observations. Sample lengths are independent of parameter-vector and
search-bracket lengths. Helpers that accept unrestricted lengths keep that
contract rather than acquiring invented size restrictions.

## Existing error and interface limits

Empty `ppcc_max` samples, invalid brackets/grids, wrong named parameter counts,
unsupported named families and nonpositive Box-Cox normality-plot inputs can
execute the existing `error stop` paths. Those paths were documented, not
changed. The [named-distribution C/Python bridge](probability_plot_c_api.md)
now validates
these input paths and returns status with caller-owned buffers. Native callback
adapters remain deferred.
The earlier [25 error/Bessel interfaces](bessel_probability_special.md) call
scalar special-function kernels instead.

## Verification and remaining review

Comment-stripped source matches the previous committed executable source.
Every dummy declaration, array relationship, allocation, empty branch and
parameter-count guard was checked against its comments. ASCII, Fortran line
limits, Markdown tables and local links were checked. No numerical suite was
run solely for these documentation edits.

This completes the probability-plot file deferred by the earlier
[distribution shape screen](distribution_shape_audit.md). The three power-
transform files also have their [own completed review](power_transform_shapes.md).
The broader QMC, sample-distance and sensitivity files remain outside this pass.
