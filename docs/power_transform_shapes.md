# Probability-transform array shape contracts

This review documents the existing Box-Cox/Yeo-Johnson likelihood and fitting
helpers, without changing executable source. It covers 90 rank-specific
procedures and 23 engine procedures, including private helpers.

| Source | Procedures documented | Scope |
| --- | ---: | --- |
| [power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | 48 | Both families, ranks 1 through 8, axis/all/keepdims forms |
| [power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | 42 | Both families, ranks 9 through 15, axis/all/keepdims forms |
| [power_transform_engine.f90](../src/stats/power_transform_engine.f90) | 23 | Reduction, sample preparation, fitting/search, correlation, sorting and flattening |

## Rank-specific likelihood functions

The declarations now have trailing FORD argument comments and procedure
summaries. For a rank-r input, ni=size(data,i) for i=1,...,r. Input extents may
be zero; the notation `shape (n1,...,nr)` describes those extents without
imposing equality between axes or requiring positive extents.

- Axis reduction defaults to Fortran axis 1 and requires axis in [1,r] for a
  valid result. It removes that dimension, yielding a scalar at rank one.
- Keepdims reduction returns rank r with reduced extent one; every other
  extent equals the corresponding input extent.
- All-elements reduction flattens observations in column-major order and
  returns one scalar.
- An empty reduction slice gives NaN. Empty retained dimensions give an
  empty result. An empty all-elements sample gives NaN.
- An invalid axis gives NaN for the scalar rank-one axis reducer; array-returning
  axis/keepdims adapters allocate a result with every extent zero.

The comments do not repeat explicit-shape result bounds as if they were new
input restrictions. Structured shape annotations were not extended beyond the
existing opt-in prototype.

## Engine relationships and capacities

For a supported rank r in [1,15], successful axis reduction requires
`size(out_shape)=r-1` and axis in [1,r]. The engine writes retained input extents
to out_shape in their original order. The allocated reduced vector has length
product(out_shape), with the empty product interpreted as one for r=1.
Unsupported rank, invalid axis or wrong output capacity sets ok false,
allocates an empty reduced vector, and zeroes the caller-supplied out_shape
without resizing it. These candidate-capacity checks precede indexing.

Flattening accepts supported input ranks with arbitrary extents, allocates
size(x) values in Fortran order and rank(x) extent entries. Unsupported ranks
produce two empty outputs. NaN preparation allocates m observations with
0<=m<=n=size(data); omission removes NaNs, while propagation of any NaN yields
empty prepared data and a NaN sentinel. Unrestricted helper lengths remain
unrestricted; an empty population-variance sample gives NaN.

The correlation helper requires paired shape-(n) vectors, n=size(x)=size(y)>=1;
constant samples give NaN. In-place sorting accepts arbitrary lengths,
including zero, while its private quicksort requires a valid nonempty active
index range before selecting its pivot.

Fit routines allocate output y with length n=size(x). Empty input gives empty
y and NaN lmbda. Box-Cox fitting requires finite, positive, nonconstant nonempty
samples; Yeo-Johnson fitting requires finite nonempty samples. Public normmax
entry points require nonempty valid samples and increasing search brackets.
Private search comments distinguish validated callers from likelihood helpers
that accept empty input and return nonfinite objectives.

## Existing termination and interface limits

These are documentation edits, not new C wrappers. Existing fit/normmax input
errors and `nan_policy='raise'` paths can execute `error stop`; unsupported NaN
policy names also terminate. That behavior is documented rather than silently
changed here. Exposing those paths safely to foreign callers needs a separate
nonterminating error contract and validation work. This batch's
[19 new C/Python special methods](gamma_probability_special.md) call scalar
kernels rather than these fitting/reduction procedures.

## Verification

Comment-stripped versions of all three files match the previous committed
executable source. All 90 rank-specific signatures and result branches were
checked against their documentation; the engine's shape/capacity guards and
allocations were reviewed. FORD dummy comments, ASCII, standard line lengths,
Markdown and local links were checked. No numerical tests were rerun solely
for these comments. The concurrent special-function ABI additions have their
own checked/optimized interface and independent numerical tests.

This completes the three probability-transform files deferred by the earlier
[distribution shape screen](distribution_shape_audit.md); the broader plotting,
QMC, sample-distance and sensitivity files remain outside this review.


The [C/Python transform bridge](power_transform_c_api.md) now exposes eleven
vector/matrix fitting, optimization and likelihood calls with status returns.
Its [generated shape tables](power_transform_bridge_shapes.md) cover public
contracts; all 24 bridge array declarations, including private helpers, are
documented. The native files and their higher-rank APIs remain unchanged.


The [multidimensional likelihood bridge](power_transform_nd_c_api.md) additionally
exposes ranks 1 through 15 through checked flat buffers, with one-axis, keepdims
and all-elements reductions. Its [generated tables](power_transform_nd_bridge_shapes.md)
check two public contracts; all 14 public/private array declarations are
documented. Native rank/engine procedures are unchanged.
