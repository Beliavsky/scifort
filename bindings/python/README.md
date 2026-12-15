# SciFort Python interface

[Dense linear optimization interfaces](../../docs/linear_optimization_c_api.md)
cover native/BVLS least squares, isotonic regression, linear/quadratic assignment,
LP and MILP through `api.optimize.linear`, retaining native diagnostics and using
zero-based Python indices.

[Nonlinear least-squares interfaces](../../docs/least_squares_c_api.md) cover both
`least_squares` overloads, `leastsq` and `curve_fit`, with all native options,
callbacks and copied result fields through `api.optimize.least_squares`.

[Vector nonlinear solver policies](../../docs/vector_root_c_api.md) add generated
interfaces for `root`, `newton_krylov`, `fsolve`, Broyden 1/2, Anderson and three
mixing methods, with complete copied diagnostics, all native optional controls
and call-scoped custom inner-solver operators. Full SDK
publication and final native-suite integration are separate validation gates.

[Scalar solver interfaces](../../docs/scalar_solvers_c_api.md) expose root finding,
minimization and bracket search through `api.optimize`, preserving native failure
diagnostics and accepting Python objective/derivative callbacks.

[Elementwise bracketing](../../docs/elementwise_bracketing_c_api.md) adds
`api.optimize.elementwise`, with native broadcasting and shaped lane diagnostics.

Owned [regular-grid interfaces](../../docs/interpolate_regular_grid_c_api.md) cover
real/complex models, scalar/channel queries, derivatives, bounds and `interpn`.

Owned [AAA rational approximation interfaces](../../docs/interpolate_aaa_c_api.md)
cover real/complex construction, queries, spectra, cleanup and native diagnostics.

Owned [bivariate and spherical spline interfaces](../../docs/interpolate_bivariate_c_api.md)
cover supplied tuples, rectangular fitting, calculus, scattered spherical fits,
pole options and rank diagnostics through 30 generated entry points.

Owned [FITPACK/TCK interfaces](../../docs/interpolate_fitpack_c_api.md) cover
scalar/parametric fitting, supplied tuples, explicit continuation history,
evaluation, scalar calculus and modern B-spline results with parameter sites.

Owned [legacy interpolation, smoothing and root callback interfaces](../../docs/interpolate_legacy_smoothing_c_api.md)
cover all nine native real/complex `interp1d` modes, smoothing with selected
penalties, and snapshot-safe caller-supplied real-polynomial root solvers.

Owned [global interpolation interfaces](../../docs/interpolate_global_c_api.md)
cover real/complex barycentric, Krogh and Floater-Hormann fits, scalar/tensor
queries, derivatives, conveniences and transactional barycentric data updates.

Owned [B-spline interfaces](../../docs/interpolate_bspline_c_api.md) cover explicit
coefficients, interpolation, complete/interior-knot least squares, all scalar and
channel methods, dense design matrices and PPoly conversion. `BSpline` objects
preserve query/data-channel shapes and expose owned calculus and knot insertion.

Owned [cubic and piecewise-polynomial interfaces](../../docs/interpolate_polynomial_c_api.md)
provide PCHIP, Akima/MAKIMA, Hermite, CubicSpline and real/complex PPoly/BPoly
objects, including calculus, conversion, extension and native real-root solving.

Owned [scattered interpolation and triangulation](../../docs/interpolate_scattered_c_api.md)
interfaces cover real/complex nearest, linear and Clough-Tocher fits, supplied
simplices, native Delaunay triangulation and nearest/linear/cubic griddata.
`lib.interpolate` preserves query/channel shapes and exposes nonconverged
Clough-Tocher completion diagnostics.

`lib.interpolate.rbf_interpolator(sites, data, **options)` creates an owned
real or complex native RBF fit. The facade preserves trailing data-channel and
query-batch shapes; generated groups expose scalar and batched evaluation with
explicit buffer capacities. See the [RBF C/Python guide](../../docs/interpolate_rbf_c_api.md)
for kernels, options, ownership, shapes and native limitations.

[Spatial, symmetric-IIR and Whittaker-Henderson interfaces](../../docs/spatial_filter_c_api.md)
cover 39 raw methods and five Python conveniences, including logical footprints,
mixed real/complex FIR filters, convergence statuses and weighted/REML smoothing.

The [signal-spline interfaces](../../docs/signal_spline_c_api.md) add all 36
native real/complex coefficient, evaluation/grid, filtering and symmetric-IIR
methods, with 13 conveniences and explicit 1D/2D coordinate conventions.

The [relative-extrema and FIR-design interfaces](../../docs/extrema_design_c_api.md)
add nine raw methods and eight conveniences, including pure comparisons,
rank-one through rank-fifteen masks, 2D FIR design and Remez diagnostics.

The [wavelet and ridge-peak interfaces](../../docs/wavelet_c_api.md) provide all
12 native numerical entry points, nine conveniences, scalar kernel callbacks
and peak-capacity handling, including complex-magnitude SciFort extensions.

The [CZT and zoom-FFT interfaces](../../docs/czt_c_api.md) provide 36 generated
numerical methods, four plan lifecycle methods and Python array/axis conveniences
with reusable caller-owned plans.

The [control, peak and waveform interfaces](../../docs/signal_tools_c_api.md)
add 27 generated raw methods and 17 `api.signal` conveniences for pole placement,
partial fractions, root grouping, peaks, chirps, Gaussian/periodic waves and impulses.

The [standalone LTI simulation interfaces](../../docs/lti_simulation_c_api.md)
provide all 70 native continuous/discrete SS, TF, ZPK and SOS overloads, including
mixed real/complex inputs and shared/independent multichannel SOS banks.

The [continuous/discrete model interfaces](../../docs/lti_models_c_api.md) add
88 generated raw methods for owned LTI models, cross-provider discretization,
simulation, frequency responses, interconnections, reduction and Gramians.

The [filter-design interfaces](../../docs/filter_design_c_api.md) provide 121
generated raw methods and `api.signal` convenience methods for FIR/IIR design,
prototypes, frequency transforms, responses and TF/ZPK/SOS conversion. The facade
chooses capacities and crops results; ZPK design preserves roots directly.
The [analog-response methods](../../docs/analog_response_c_api.md) add automatic
frequency grids, bilinear TF/ZPK maps, elliptic prototypes and a root helper
whose numerical success flag remains distinct from transport status.

The [resampling and signal utility interfaces](../../docs/signal_utilities_c_api.md)
provide 86 generated entry points and Python methods for upfirdn, polyphase and
Fourier resampling, decimation, Hilbert transforms, detrending and polynomial
filtering. The guide describes ranks, axes, windows, timestamps and native
compatibility limits.

The [digital-filter interfaces](../../docs/filtering_c_api.md) provide 82 generated
entry points and `api.signal.lfilter`, `sosfilt`, `lfilter_zi`, `sosfilt_zi`,
`lfiltic`, `filtfilt` and `sosfiltfilt`. The guide covers ranks 1 through 15,
Python axes, initial/final states, packed SOS transport and Gustafsson options.
The generator owns the adapters; the Python facade supplies array-layout and
return-value conventions.

The [owned ShortTimeFFT interface](../../docs/short_time_fft_c_api.md) adds
38 generated methods, one-dimensional Python transforms and callback-safe
plan snapshots, alongside support/coordinate queries and inverse reconstruction.

The [streaming signal interfaces](../../docs/signal_stream_c_api.md) provide
36 generated methods and owned Python STFT, PSD spectrogram and inverse-STFT
streams, including fixed multichannel layouts and transactional buffer retries.

The [transform interfaces](../../docs/fft_c_api.md) provide generated Fourier,
cosine/sine, Hankel and frequency/shift methods, multidimensional rank 1-15
dispatch, and owned reusable complex FFT plans.

The [matrix-free interfaces](../../docs/matrixfree_c_api.md) add 20 generated
real/complex methods for operator ID/SVD, dense/operator spectral norms and
randomized rank estimates. Callbacks carry explicit lengths and local contexts.

The [dense interpolative interfaces](../../docs/interpolative_c_api.md) add 24
generated real/complex methods for fixed/adaptive ID, reconstruction helpers
and deterministic/randomized interpolative SVD, with native local-seed behavior.

The [structural inspection and solve interfaces](../../docs/structure_solves_c_api.md)
add 34 generated methods for exact typed matrix inspection, compact band
reduction and indefinite solves with reusable native LDL factors.

The [factor application and conversion interfaces](../../docs/factor_maps_c_api.md)
add 30 generated methods for compact/mixed QR products, cosine-sine factors,
real eigenbasis conversion and exact typed rectangular diagonal construction.

The [LDL/RQ and QR edit interfaces](../../docs/factor_edits_c_api.md) add 20
generated real/complex methods, native RQ batches and rank-one/rank-k QR edits.
Python converts permutations and edit positions to zero-based indexing.

The [Khatri-Rao and block assembly interfaces](../../docs/matrix_products_c_api.md)
add 78 generated methods, exact signed-integer channels, leading-batch products
and heterogeneous block-diagonal assembly with explicit native object ownership.

The [structured matrix interfaces](../../docs/structured_matrices_c_api.md)
add 86 generated native methods for matrix constructors, circulant solves and
FFT-based Toeplitz, Hankel and convolution products. Use `api.linalg`; integer
widths, leading batch layouts and optional row/axis behavior are documented there.

The [analytic matrix and subspace interfaces](../../docs/analytic_linalg_c_api.md)
provide matrix balancing, real/complex Procrustes alignment, owning orthonormal
range/null bases, principal angles and analytic matrix functions with optional
derivative callbacks. Rank-dependent storage and callback transport stay native.

The [Schur/QZ interfaces](../../docs/schur_qz_c_api.md) provide real/complex
decompositions, homogeneous eigenvalues, built-in/custom ordering and independent
copies for reordering existing factors. Predicate callbacks preserve native
optional absence and transport portable complex components and C integer decisions.

The [matrix trigonometric and equation-solver interfaces](../../docs/matrix_solvers_c_api.md)
add sine/cosine/tangent and hyperbolic matrix functions, Sylvester/Lyapunov solves,
and generalized algebraic Riccati solves with native options and diagnostics.
`api.matrix_limits` now reads eight compiled native limits through generated getters.

The [matrix-analysis interfaces](../../docs/matrix_analysis_c_api.md) add principal
roots/logarithms/powers, matrix signs, exponential condition numbers and public
dense helpers, with their compiled native limits available through `api.matrix_limits`.

The [matrix-method interfaces](../../docs/matrix_methods_c_api.md) add real/complex
Hessenberg and polar decompositions, Hermitian pseudoinverses, matrix exponentials
and Frechet derivatives to `api.linalg`, including native batches and diagnostics.

The [structured linear-algebra interfaces](../../docs/structured_linalg_c_api.md)
add rectangular Toeplitz matrices, mixed real/complex Toeplitz solves with fallback
diagnostics, and full/selected tridiagonal and packed-band spectra to `api.linalg`.

Packed-band solvers and reusable real/complex LU and Cholesky factors are
available through `api.linalg`; see [storage conventions, examples and validation](../../docs/banded_c_api.md).

The [dense solver interfaces](../../docs/dense_c_api.md) add triangular solves,
reusable LU/Cholesky factors, determinants and inverses to `api.linalg`.
They support real/complex vector or matrix right-hand sides, transpose/adjoint
modes and caller-owned factors. Complex determinants use generated scalar codecs.

The [symmetric/Hermitian eigenvalue interface](../../docs/hermitian_c_api.md)
adds `api.linalg.eigh` and `eigvalsh`, with generalized definite problems,
zero-based index selection and `(low,high]` value selection. Raw generated
groups retain independent capacities and native selected-count failure metadata.

The [LU and general eigenvalue interfaces](../../docs/lu_eigen_c_api.md) expose
rectangular real/complex LU and ordinary/generalized eigenproblems through
`api.linalg.lu`, `eig` and `eigvals`. Generalized problems support mixed input
categories, homogeneous eigenvalues and independently selected left/right vectors.
Native general eigenvalue solvers currently support matrix orders 0 through 40.

The [SVD and QR interfaces](../../docs/svd_qr_c_api.md) add real/complex
decompositions, pseudoinverses, numerical rank, condition numbers and vector/matrix
least squares to `api.linalg`. Compact QR arrays are caller-owned; Python pivots
are zero-based. Earlier linear-algebra helpers retain their result/status API.

`api.plots` supports [custom PPF callbacks](../../docs/probability_plot_callbacks_c_api.md)
for probability plots and PPCC searches/grids. Pass `ppf(probability, params)`;
the parameter vector is an owned read-only copy, with one candidate shape during
PPCC evaluation. Existing named plotting methods retain their interface/results.

The [binned-statistic interface](../../docs/binned_statistic_c_api.md) provides
`api.binned.binned_statistic`, `binned_statistic_2d` and `binned_statistic_dd`.
Built-ins and Python callable statistics use six generated C entry points.
Coordinate geometry is shared across value batches; outputs include edge
counts, padded edges, flat and expanded bin numbers, and native status.
The result properties expose SciPy-style statistic/edge/bin-number access.
See the contract for native NaN/right-edge differences, callback exceptions,
empty bins/batches, value axes and caller-owned output buffers.

The [multiple-comparison interface](../../docs/multiple_comparisons_c_api.md)
provides Alexander-Govern, Tukey/Games-Howell, Dunnett and Poisson means tests
through `api.multiple_comparisons`. Tukey/Dunnett results expose an independent
`confidence_interval()` method using saved summaries without repeating tests.

The [contingency and meta-analysis interface](../../docs/contingency_c_api.md)
provides `api.contingency` exact tests, effect estimates and confidence intervals,
association, margins, combined p-values and FDR adjustment, with array batches.

The [association and regression interface](../../docs/association_c_api.md)
provides `api.association` methods for Kendall/weighted tau, Spearman rho,
Chatterjee xi, Somers' D, point-biserial correlation, ordinary/robust line fits,
Brunner-Munzel and Page tests, with reviewed array shapes and result fields.

The [resampling interface](../../docs/resampling_c_api.md) provides
`api.resampling.bootstrap`, `permutation_test`, `monte_carlo_test` and `power`.
These use built-in statistics, fixed normal/exponential/uniform generators and
explicit caller-owned RNG state; the native Fortran callback API remains available.
Bootstrap and permutation methods also accept scalar Python callables through
[four generated callback entry points](../../docs/resampling_callbacks_c_api.md).
`bootstrap_percentile` and one-sample `allow_singleton` expose singleton
compatibility as SciFort extensions. Callback exceptions preserve the original
RNG snapshot and supplied outputs; active RNG owners cannot be reused.
The lower-level `api.resampling_simulation_callbacks` group exposes custom
Monte Carlo generators/statistics and power generators/tests through
[four generated methods](../../docs/resampling_simulation_c_api.md).
Generators fill owned serialized-state and output arrays; no hidden RNG is used.
The higher-level `api.resampling.monte_carlo_test` and `power` also accept custom
generators as `rvs(state, size)` (plus `*args` for Monte Carlo), scalar statistics
and p-value tests. Built-ins and callables may be mixed. Power broadcasts sample
sizes with generator parameters and rolls back the entire grid on callback errors.

Additional reviewed groups expose elementary functions and historical statistical
helpers (`api.elementary`, `api.statistical_legacy`) and paired incomplete-beta
values/inverses (`api.beta_pairs`). See the
[method, shape and buffer contracts](../../docs/elementary_statistical_c_api.md).

This development interface exposes PDF, log-PDF, CDF, SF, log-CDF, log-SF, PPF,
and ISF for `normal`, `exponential`, `logistic`, `laplace`, `cauchy`, `weibull`,
`lognormal`, `gamma`, `beta`, Student `t`, and `chi2`. It uses NumPy arrays and the stable
binary64 C calling convention. Eight matrix methods are available under `api.linalg`,
and multivariate normal/Student-t PDF/log-PDF, entropy and marginal parameters under `api.multivariate_normal`
and `api.multivariate_t`. `api.dirichlet` provides PDF, log-PDF, entropy, mean,
variance and covariance. Multinomial and multivariate hypergeometric methods are
available under `api.multinomial` and `api.multivariate_hypergeom`.
`api.dirichlet_multinomial` provides PMF, log-PMF, mean, variance and covariance.
`api.wishart` and `api.invwishart` provide densities, entropy and matrix moments.
`api.matrix_normal` provides PDF, log-PDF and entropy; `api.matrix_t` provides
PDF and log-PDF for rectangular matrix variates.
`api.poisson_binom` provides eight mass, tail and quantile methods for a vector
of Bernoulli probabilities.
Its numerical calculations run in Fortran. Python 3.10+ and NumPy 1.24+ are
required; SciPy is needed only for comparisons/tests. The generated package does
not depend on fparser at runtime.

## Try it from the repository

In CMD, with gfortran on PATH and NumPy installed:

```text
python bindings\python\example.py
```

The example builds a cached, optimized, eleven-family development shared library,
loads it, and demonstrates scalar calls, arrays, required shapes and reusable
output memory. Compilation is outside all timings.

For installation into your chosen Python environment:

```text
python -m pip install .\bindings\python
python bindings\python\build_library.py --directory build\python-bindings\release
```

Installation packages the Python layer; it does not compile or bundle a shared
library or Fortran runtime. Build and installation are separate steps. To load
the development library from the repository root:

```python
import json
from pathlib import Path
import numpy as np
from scifort import Scifort

metadata = json.loads(Path("build/python-bindings/release/build.json").read_text())
api = Scifort(metadata["library"], dll_directories=metadata["dll_directories"])
print(api.normal.cdf(np.array([-1., 0., 1.])))
print(api.normal.ppf(.975))
print(api.lognormal.sf([.1, 1., 10.], s=.8))
out = np.empty(3)
api.normal.logpdf([-1., 0., 1.], loc=.5, scale=2., out=out)
```

`Scifort` requires an explicit library path and validates all configured symbols
when loading it. On Windows, `dll_directories` supplies directories containing
Fortran runtime DLLs; the development builder records the compiler directory.
Keep that runtime installed. The Python layer can also load a full SciFort shared
library exporting these symbols; FPM's ordinary library build is not itself a
Python extension or a shared-library packaging step.

## Distribution contract

- All-scalar arguments return a Python float. Zero-dimensional NumPy arguments are scalar.
- Array-like real numeric input returns a native-endian float64 ndarray with the
  same shape. Lists, integer/float32 arrays, noncontiguous views, unaligned arrays
  and nonnative-endian arrays are converted when needed. Complex, string and
  object arrays are rejected. Empty arrays are supported and still validate
  uniform parameters.
- Location and scale default explicitly to 0 and 1 in the Python configuration.
  Weibull `c`, lognormal `s`, gamma `a`, beta `a, b`, and Student t/chi-square
  `df` are required. All eleven configured families accept array-valued parameters
  with NumPy broadcasting: `api.normal.cdf(0., loc=[-1., 0., 1.])` and
  `api.gamma.cdf([[.5], [2.]], a=[1., 2., 3.])` return shapes `(3,)` and `(2, 3)`.
  If any parameter is an array, every parameter is evaluated per element;
  invalid parameter elements return the native result (usually NaN) rather than
  raising a uniform-parameter error. Empty broadcasts evaluate no elements.
  Student t allows positive infinite `df` per element and returns the normal
  limit; chi-square requires finite positive `df`. Other shape parameters must
  also be finite and positive. Shapes, location and scale may broadcast together.
- Optional `out=` accepts a writable, aligned, C-contiguous, native float64 NumPy
  array of exactly the input or broadcast result shape. It is returned by identity. Wrong dtype,
  shape, layout, read-only storage and possible overlap with any input or parameter are
  rejected before the C call. All-scalar calls do not accept `out`.
- Scalar parameter errors retain native NaN results. Bulk call-level errors
  (invalid uniform parameters or rejected lengths) raise `ValueError`; output
  remains unchanged. These uniform-parameter checks apply when all parameters
  are scalar. Invalid individual points/probabilities retain native
  NaN/infinity/support behavior. An unknown ABI status raises `RuntimeError`.
- No numerical method is reimplemented in Python. Native behavior and intentional
  SciPy differences remain applicable. In particular SciPy 1.15.3 returns NaN
  for gamma/Weibull PDF/log-PDF at positive infinity, whereas SciFort returns the
  mathematical limits 0 and negative infinity.

## Matrix procedures

`api.linalg` exposes eight existing C adapters. Each returns an
`ArrayResult(status, outputs)`, exported from `scifort`. `status` is the native
integer status; `outputs` is a dictionary with the following keys:

| Method | Inputs | Output keys |
| --- | --- | --- |
| `cholesky_lower` | A(n,n) | `l` |
| `symmetric_eigen_jacobi` | A(n,n) | `eigenvalues`, `eigenvectors` |
| `psd_decompose` | A(n,n), `allow_singular=True` | `eigenvalues`, `eigenvectors`, `rank`, `log_pdet`, `cutoff` |
| `solve_lower` | L(n,n), b(n) | `x` |
| `spd_factor` | A(n,n) | `l`, `logdet` |
| `invert_lower` | L(n,n) | `linv` |
| `solve_lower_matrix` | L(n,n), B(n,k) | `x` |
| `solve_spd_matrix` | L(n,n), B(n,k) | `x` |

n >= 1; k >= 0. Eigenvectors and RHS vectors occupy columns. The SPD solve uses
a supplied lower Cholesky factor and solves `(L L^T) X = B`. Each call handles one
matrix, with exact shape relationships and no matrix-batch broadcasting.
See [linalg shape tables](../../docs/linalg_shapes.md) and
[matrix-helper shape tables](../../docs/matrix_helper_shapes.md).

```python
a = np.array([[4., 1.], [1., 3.]])
factorization = api.linalg.cholesky_lower(a)
if factorization.status:
    raise RuntimeError(f"Cholesky failed: {factorization.status}")
lower = factorization.outputs["l"]
solution = api.linalg.solve_spd_matrix(lower, np.array([[1.], [2.]]))
if solution.status:
    raise RuntimeError(f"Solve failed: {solution.status}")
print(solution.outputs["x"])
```

Inputs accept real numeric array-like data. Row-major, noncontiguous, unaligned,
integer/float32 and nonnative-endian arrays are converted to aligned,
Fortran-contiguous binary64 buffers as needed. Read-only inputs are accepted.
Complex/string/object inputs are rejected. Input buffers must not overlap each
other, matching the existing C adapter contracts; possible overlap is checked
against original arrays even when a conversion could make a copy.

By default array outputs are newly allocated Fortran-contiguous float64 arrays.
Pass `out={"l": buffer}` or another dictionary of array-output names to reuse
buffers; supplying only some outputs is permitted. Every supplied buffer must
have the exact shape, native-endian float64 dtype, Fortran-contiguous storage,
alignment and write permission. Outputs must not overlap inputs or other outputs.
The returned dictionary contains the supplied arrays by identity. Scalar outputs
are returned as Python float/int values and do not accept caller buffers.

Shape/type/layout/overlap errors raise before the C call and leave caller buffers
untouched. Native numerical failures return a nonzero `status` with the native
zeroed/partial/complete outputs, including changes to caller buffers. Always
check status before using a factorization or solution. All C statuses are returned
unchanged; the first four methods use `linalg_status_*`, while the last four use
`matrix_status_*`. See the [C status and failure contracts](../cabi_config/README.md).

`psd_decompose` explicitly defaults to allowing singular matrices, matching its
native procedure. `allow_singular` must be a Python bool or NumPy boolean scalar;
numeric flag values are rejected in Python. Allowed rank deficiency returns
status 0; disallowed rank deficiency returns status 5 with computed rank/cutoff,
complete eigenpairs and log_pdet=0. No Fortran logical representation crosses C.
Empty RHS batches return shape (n,0); helper routines skip diagonal evaluation
for those batches, even for otherwise-invalid diagonal values. Non-NULL scratch
buffers are supplied for all zero-size arrays.

The development library now includes both matrix modules/adapters and their
module dependencies through its generated build plan. Rebuild the library when
updating to this Python interface; older development DLLs may lack matrix symbols.

## Multivariate normal densities

```python
api.multivariate_normal.pdf([0., 0.])
api.multivariate_normal.logpdf([.5, -.2], mean=[0., 1.], cov=[[2., .3], [.3, 1.]])
api.multivariate_normal.pdf([1., 0.], cov=[[4., 0.], [0., 0.]], allow_singular=True)
```

Both methods accept one point `x(n)`, `mean(n)` and `cov(n,n)`, with n >= 1,
and return a Python float. `mean=None` explicitly supplies a zero vector;
`cov=None` explicitly supplies an identity matrix. `allow_singular=False` is
the default and accepts Python/NumPy boolean scalars only. These defaults are
reviewed Python policy; every input is required at the C boundary.

The matrix input conversion and nonoverlap rules above apply. Point and mean
must be vectors; covariance must be a square matrix. Scalar covariance, point
batches and NumPy broadcasting are not supported by these two methods. No `out`
argument is provided for scalar results. Shape/type/overlap errors raise before C.
See the [generated native shape tables](../../docs/multivariate_normal_shapes.md).

Numerical behavior follows the existing native procedures. Invalid covariance
or nonfinite mean returns NaN, as does singular covariance unless
`allow_singular=True`. A point outside a permitted singular covariance's support
has PDF 0 and log-PDF negative infinity. The lower covariance triangle is
authoritative, but **all entries must be finite**, including the upper triangle.
Native NaN/infinity handling and numerical limitations are retained; this wrapper
does not imply complete SciPy edge-case parity. Numerical NaN does not raise.

The C symbols `scifort_multivariate_normal_pdf_f64` and
`scifort_multivariate_normal_logpdf_f64` take dimension, point, mean, column-major
covariance, integer singularity flag, scalar output pointer and status pointer.
Status 1 rejects n < 1 or a flag other than 0/1, preserving the scalar output.
Status 0 means the call was valid, even when its numerical result is NaN.
All buffers/pointers must be valid, non-NULL, aligned and nonoverlapping.
Rebuild the development library to obtain the two new symbols.

## Multivariate Student-t densities

```python
api.multivariate_t.pdf([0., 0.])
api.multivariate_t.logpdf([.5, -.2], loc=[0., 1.], shape=[[2., .3], [.3, 1.]], df=5.)
api.multivariate_t.pdf([1., 0.], shape=[[4., 0.], [0., 0.]], df=5., allow_singular=True)
```

Both methods accept one point `x(n)`, `loc(n)` and `shape(n,n)`, with n >= 1,
and return a Python float. `loc=None` supplies zero location; `shape=None`
supplies identity shape; `df=1` is the default. Degrees of freedom must be a real
scalar greater than zero; positive infinity takes the native normal limit.
**Shape is not covariance**: for finite df > 2 the covariance is
`df/(df-2) * shape`. At infinite df the normal covariance is the supplied shape.

PDF defaults to `allow_singular=False`; a rejected singular matrix returns NaN.
Set `allow_singular=True` (Python/NumPy boolean scalar) to permit it. Log-PDF
always permits positive-semidefinite singular shape and has **no**
`allow_singular` argument, matching the existing native API. For finite df the
native density formula uses projected distances without rejecting points in
null-space directions. At infinite df it delegates to the native normal support
check, so points outside singular support return PDF 0/log-PDF negative infinity.
Both behaviors are retained by the wrappers.

All shape entries must be finite, including the unused upper triangle; the lower
triangle is authoritative. Invalid df, nonfinite location or invalid shape
returns native NaN without raising. Native numerical limitations are retained.
Input conversion, exact shape checking and nonoverlap rules match the multivariate
normal methods. No point batching, parameter broadcasting, scalar shape or `out`
argument is provided. See the [native shape tables](../../docs/multivariate_t_shapes.md).

The C symbols `scifort_multivariate_t_pdf_f64` and
`scifort_multivariate_t_logpdf_f64` require every native input. PDF takes the
integer 0/1 singularity flag; log-PDF has no flag. Status 1 rejects n < 1 or an
invalid PDF flag and preserves the scalar output. Otherwise status is 0, including
for numerical NaN. C buffer validity/storage rules match the normal adapters;
rebuild the development library to obtain these new symbols.

## Dirichlet distributions

```python
api.dirichlet.pdf([.2, .3, .5], alpha=[2., 3., 4.])
api.dirichlet.logpdf([.2, .3], alpha=[2., 3., 4.])  # infer final coordinate .5
api.dirichlet.entropy([2., 3., 4.])
api.dirichlet.mean([2., 3., 4.])
api.dirichlet.var([2., 3., 4.])
covariance = np.empty((3, 3), dtype=np.float64, order="F")
api.dirichlet.cov([2., 3., 4.], out=covariance)
```

`alpha(k)` contains finite positive concentrations, k >= 1. Density methods
accept a point `x(m)`, where m >= 1 and m is k or k-1. For m=k-1 the final
coordinate is `1-sum(x)`; this shortened representation requires k >= 2.
The full point must have finite coordinates in [0,1] and sum to 1 within the
unchanged native absolute tolerance 1e-9. Length/type/overlap errors raise before
C. Numerical parameter errors retain native NaN results without raising.
At a zero coordinate whose concentration is below 1, native PDF/log-PDF return
NaN; native boundary behavior is preserved. k=1 accepts only the full point [1].

PDF, log-PDF and entropy return Python floats. Mean and variance return arrays
of shape (k); covariance returns shape (k,k), with native-endian float64 and
Fortran-contiguous storage. The array methods accept `out=ndarray`, return that
same object, and use the matrix output rules above: exact shape, native float64,
alignment, write permission and no overlap with inputs. Scalar methods have no
`out` argument. Invalid concentrations fill native array outputs with NaN;
pre-call validation failures leave caller buffers untouched. There is no point
batching or parameter broadcasting. Inputs use the existing real-array conversion
rules. See the [native shape tables](../../docs/dirichlet_shapes.md).

The six `scifort_dirichlet_*_f64` C adapters require k, explicit density point
length m when applicable, native inputs, caller-owned result storage and status.
Array results need k or k*k doubles in column-major order. Status 1 rejects
invalid extents or point-length choices without changing result buffers;
status 0 retains native numerical values, including NaN. All C buffers must be
valid, aligned, contiguous, non-NULL and disjoint. These are call-level statuses,
not native `dirichlet_status_*` error values. Native numerical implementations
and their limitations are unchanged. Rebuild the development library for these
six symbols. The later [explicit RNG and Dirichlet sampling section](#explicit-rng-streams-and-dirichlet-sampling)
describes the added batch sampler and stream bridge.

## Multinomial and multivariate hypergeometric distributions

```python
api.multinomial.pmf([1., 3.], n=4, p=[.2, .8])
api.multinomial.logpmf([1., 3.], n=4, p=[.2, .8])
api.multinomial.entropy(n=4, p=[.2, .8])
api.multinomial.mean(n=4, p=[.2, .8])
api.multinomial.cov(n=4, p=[.2, .8])
api.multivariate_hypergeom.pmf([1, 3], m=[3, 5], n=4)
api.multivariate_hypergeom.logpmf([1, 3], m=[3, 5], n=4)
api.multivariate_hypergeom.mean(m=[3, 5], n=4)
api.multivariate_hypergeom.var(m=[3, 5], n=4)
api.multivariate_hypergeom.cov(m=[3, 5], n=4)
```

Both families use k >= 1 categories and return scalar floats or binary64 arrays.
Mean/variance return shape (k), covariance shape (k,k); array methods accept
`out=ndarray` with the same Fortran-contiguous storage, identity, alignment,
write-permission and nonoverlap rules as Dirichlet. There is no broadcasting or
point batching. See [multinomial shapes](../../docs/multinomial_shapes.md) and
[multivariate hypergeometric shapes](../../docs/multivariate_hypergeom_shapes.md).

Multinomial counts `x(k)` use the native real-array API, so floating-point input
is accepted. A valid count vector is finite, nonnegative, integer-valued and sums
to n; impossible counts return PMF 0/log-PMF negative infinity. Invalid n or
adjusted probabilities return native NaN. All input probabilities must be finite.
When their sum differs from 1 by more than `10*epsilon(binary64)`, native code
replaces the final probability with `1-sum(p[:-1])`, then checks the adjusted
vector lies in [0,1]. This can replace an originally negative/out-of-range final
entry. The wrapper retains this native behavior. Zero trials are supported;
entropy uses a native loop with work proportional to n times category count.

Trial/draw count n must be a Python/NumPy integer scalar. Hypergeometric `x(k)`
and population `m(k)` must contain integers; floating-point arrays (even integral
ones), booleans, strings and object arrays are rejected. Signed/unsigned and
nonnative-endian integer arrays are accepted after range checks and converted to
aligned native `np.intc` storage. Noncontiguous and read-only inputs are accepted.
No integer narrowing or float-to-integer truncation happens before validation.

The integer ABI uses C int, with Python values checked against signed 32-bit
bounds. These reviewed adapters further require n <= 2147483646, and the
hypergeometric arrays each satisfy `sum(abs(array)) <= 2147483646`, evaluated in
widened arithmetic. These call-level bounds prevent overflow in existing native
default-integer sums and count increments. Out-of-range values raise before C;
raw C guards return status 1 and preserve output. Smaller negative counts still
reach native numerical validation: invalid population/draw parameters yield NaN,
while impossible observations yield PMF 0/log-PMF negative infinity. Hypergeometric
zero population with n=0 retains native PMF 1 and zero moments.

Every C argument is required, with explicit category count k, native inputs,
caller-owned result buffers and status. Arrays must be valid, aligned, contiguous,
non-NULL and disjoint; real arrays/results use doubles, integer inputs use C int.
Status 1 denotes invalid extent or configured integer bounds; status 0 retains
native numerical results, including NaN. Numerical failures can write NaN into
caller buffers; Python validation failures leave them untouched. These call
statuses are separate from native sampling status constants. Rebuild the
development library for the ten new symbols. Native numerical limitations remain
unchanged; the source documents sampling and private-helper shape contracts.
The later [integer-count batch sampling section](#integer-count-batch-sampling)
describes the added samplers and their distinct status and integer-output contracts.

## Generation and shared-library boundary

[Python policy](../cabi_config/python.json) references the existing C manifests.
It provides explicit defaults and mappings for the three normal methods already
maintained outside the C generator. The reusable
[generator/runtime](../../tools/cabi_generator/README.md) emits method signatures,
ctypes metadata, a runtime copy and small supplementary Fortran adapters.

```text
python tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
python tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Generation requires the pinned fparser dependency in the generator requirements.
All outputs are checked in, so building the development library does not require
that parser. The supplementary adapters under `native/` supply the scalar symbols
normally defined in `src/c_api/api.f90` and the three original normal bulk methods.
They call the same native procedures; they do not copy numerical algorithms.
They are compiled **only** by the distribution-only development builder, never together
with `src/c_api/api.f90`, which would duplicate C symbols. The normal supplementary
bulk calls validate lengths and permit NULL buffers for empty calls. These
supplements are a development build choice, not replacements for the established
full-library implementations. The normal methods generated in `src/` remain
unchanged. Supplementary headers and coverage files are internal build records.

The development library excludes other distributions, the generated linear solver,
callbacks, random states, allocatable results, R/MATLAB/Octave wrappers and wheel
bundling of native binaries. Its cache hashes compiler, flags and all Fortran
sources. Use `--checked` for bounds/runtime checks; `--compiler` chooses a compiler.
Only GNU Fortran 17 on Windows has been validated for this initial build path.

## Tests and practical Python timing

```text
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
python benchmarks\compare_python_scipy.py --quick --check-only
python benchmarks\compare_python_scipy.py
```

The first command checks both runtime-checked and optimized native builds against
SciPy, plus scalar/bulk agreement, round trips, tails, parameters and memory layout.
The timing command compares Python calling the public `scipy.stats` distribution
methods with Python calling SciFort. Both allocate outputs; Python validation,
allocation, dispatch and FFI overhead are timed. Inputs, imports and builds are
excluded. It covers all 56 distribution-array workloads, validates both input
sets before timing, calibrates each backend, alternates sample order and consumes
checksums. It uses public `scipy.stats.norm.cdf/ppf`, rather than the direct special
kernels in the older native-throughput benchmark.

Results are saved to `build/python-scipy-speed/results.json` and `results.md`.
Markdown includes median, geometric mean, arithmetic mean, sample SD, minimum
and maximum of workload ratios. `--case NAME` selects workloads; `--list` lists
without compiling. `--quick` and short timing batches are smoke checks and should
not be published as representative speed measurements. Use a quiet machine for
comparison runs and preserve both JSON and Markdown when publishing results.

## Validation recorded for this change

On 2026-11-23, validation used Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3,
fparser 0.2.5 and GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental) on Windows.
The focused checks cover the new generator/runtime, package and development
library; numerical core implementations and the global FPM build are unchanged.
The full FPM suite was not rerun. Other compilers/platforms remain unverified.

Commands used (the isolated generator environment already contains fparser):

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/generate_python.py bindings/cabi_config/python.json --check
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/generate.py bindings/cabi_config/manifests.json --batch --check
python bindings/python/example.py
python bindings/python/build_library.py --directory build/python-bindings/release
python benchmarks/compare_python_scipy.py --quick --check-only
python benchmarks/compare_python_scipy.py --repeats 3 --target-seconds .01 --output build/python-scipy-speed/initial.json
python -m pip wheel --no-deps --no-build-isolation ./bindings/python -w build/python-wheel
```

The reusable suite passed 18 existing tests and four new Python-generator tests;
five Python integration tests and two benchmark tests also passed (29 total).
Compiled paths use both `-O0 -g -fcheck=all -fbacktrace` and `-O3`, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. All 56 benchmark workloads
passed validation and the short trial timing run. The wheel was unpacked under
`build/` and imported in an isolated Python process, which successfully called
the native normal CDF. Generated-file drift, local links, Fortran ASCII/line
lengths and whitespace checks passed. Trial timing output is not a publishable
performance baseline.

## Additional reviewed families (2026-11-24)

The interface now has 80 methods across ten families. For example:

```python
api.gamma.cdf([0., 1., 4.], a=2.3)
api.beta.ppf([.1, .5, .9], a=2.3, b=3.1)
api.t.sf([-2., 0., 2.], df=5.)
api.t.cdf([-1., 0., 1.], df=float("inf"))  # exact native normal limit
```

Gamma/beta shapes require finite positive values. Student t accepts any positive
`df`, including infinity. Tests check this explicitly in scalar, array and empty
array calls. The Python timing harness still measures its original 56 workloads;
adding interface methods does not change those saved comparisons.

SciPy 1.15.3 has small Student t(5) quantile errors at probabilities .1 and .9.
Those two test references use an independent 80-digit incomplete-beta inversion
instead of relaxing the common tolerances. Existing numerical implementations
and public C scalar symbols are unchanged.

Focused validation commands for this extension:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s bindings/cabi_config/tests -p test_generated_shape_families.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
```

The new C integration test compiles verbatim production PDF/CDF/PPF scalar bodies
and direct native oracles, then links real C clients and checks C++ headers. It
checks all 24 methods in runtime-checked and optimized profiles, invalid uniform
parameters, preservation of output, empty/oversized calls and infinite Student
degrees of freedom. The Python integration covers all 80 methods in both profiles.
Compiler, flags and environment remain those recorded above. The global FPM
suite is not needed for these isolated tooling/interface additions.

This extension passed 41 focused tests: 32 reusable generator/discovery tests,
one compiled C ABI integration test with 24 methods in both profiles, six Python
integration tests covering all 80 methods in both profiles, and two benchmark
harness tests. The original 56 benchmark workloads also passed validation with
the expanded development library. Generation drift checks covered 33 C artifacts
and 32 Python/supplement artifacts. The updated example, local links, generated
Fortran ASCII/line limits and whitespace checks passed. No full FPM run was made.

## Generated build plan and chi-square (2026-11-24)

The current interface has 88 methods across eleven families. `api.chi2.cdf(x, df)`
and its seven other methods require finite positive `df`. For example:

```python
api.chi2.cdf([0., 1., 4.], df=5.)
```

The development builder no longer contains distribution or source lists. It reads
[build_sources.json](build_sources.json), generated by the unified workflow above.
The plan records a deterministic module-dependency order and source hashes.
Changing any selected source (including a dependency body) requires running the
unified regeneration command before building this development library. A normal
build uses checked-in metadata and requires no parser. The FPM build is unchanged.

The unified `--check` also covers C wrappers, Python code, compatibility adapters,
aggregate headers and [combined coverage](../cabi_config/interface_coverage.md).
The original individual generators remain available, but alone do not refresh
the build plan. Supplemental adapters remain exclusive to the development build;
linking them with the full manual C API would duplicate symbols.

Validation commands for the unified workflow:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s bindings/cabi_config/tests -p test_generated_shape_families.py -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python benchmarks/compare_python_scipy.py --quick --check-only --output build/python-scipy-speed/pipeline-check.json
python bindings/python/example.py
```

These checks use the same Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3, fparser
0.2.5 and GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental) Windows environment
recorded above. The optional development build and generated ABI paths are the
changed scope; no numerical implementation or global FPM configuration changed.
No full FPM suite was run. Other compilers/platforms remain unverified.

This change passed 49 focused tests: 39 reusable generator/workflow tests,
seven Python integration tests, one compiled C integration test exercising
32 methods in two profiles, and two benchmark tests. The independent workflow
fixture compiles its generated source order under runtime checks and `-O3`.
The unified check covers 75 artifacts, and the original 56 benchmark workloads
passed validation with the new build plan. No timing baseline was refreshed.

## Array-valued parameters (2026-11-24)

Normal and gamma now expose 16 additional C elementwise entry points, used by
Python when any parameter is an array. Existing scalar and uniform-parameter
symbols and numerical implementations remain unchanged. This initial step covered two families; the expansion below covers the other nine. The Python contract above specifies broadcasting,
invalid-element behavior, output shape and overlap rules.

Validation used the first five commands in the preceding validation block:
41 generator/workflow tests, eight Python integration tests, one C integration
test and two benchmark tests (52 total), plus the 75-artifact read-only pipeline
check. Python and compiled C checks cover runtime-checked (`-O0 -g -fcheck=all
-fbacktrace`) and optimized (`-O3`) builds with GNU Fortran/GCC/G++ 17.0.0
20260510 (experimental) on Windows; Python/NumPy/SciPy/parser versions remain
those recorded above. New tests cover all eight normal/gamma methods with mixed
scalar/array parameters, multidimensional broadcasts, endpoints, invalid elements,
round trips, dtype/layout conversions, empty results and overlap with any input.
SciPy references explicitly use binary64 parameters to match this interface.
Changed local links, generated Fortran ASCII/line limits and whitespace passed.
No full FPM suite or timing-baseline refresh was run: changes are confined to
interface tooling/adapters and the optional development build's generated hashes.
Other compilers/platforms remain unverified.

## Broadcasting across all configured families (2026-11-24)

All 88 Python methods now accept array-valued parameters. The nine-family
expansion adds 72 elementwise C symbols through reviewed manifests, using the
existing generator/runtime without changes. Legacy scalar and uniform-bulk
wrapper bodies and parameter policies are unchanged. The current Python contract
above applies to every configured family.

Validation commands (CMD):

```text
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s bindings/cabi_config/tests -p test_generated_shape_families.py -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python bindings/python/example.py
```

The 14 focused tests passed: ten Python integration tests across all 88 methods,
two compiled C integration tests and two benchmark harness tests. Python and C
integration used checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`)
builds with GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental) on Windows. Python,
NumPy, SciPy and fparser versions remain those recorded above. C clients link the
elementwise gamma/beta/Student t/chi-square symbols and compile under C11 and
C++17. The updated beta-broadcast and varying-df examples ran successfully.

Coverage includes multidimensional and scalar-point broadcasts, both beta shapes,
invalid shapes/location/scale, support/probability endpoints, empty results,
round trips, output-buffer validation, and array-valued infinite Student t df.
SciPy's known inverse-t reference inaccuracies are handled by checking forward
probabilities and exact agreement with unchanged native scalar calls. No numerical
source, generator implementation or global build configuration changed, so the
full FPM suite and unchanged generator unit tests were not rerun. Other platforms
and compilers remain unverified; timing baselines were not refreshed.

The read-only pipeline check passed for all 75 artifacts. Changed local links,
Fortran ASCII/line limits, encoding and whitespace checks also passed.

## Matrix Python bindings and shape contracts (2026-11-24)

The matrix interface above is generated from two reviewed C manifests and eight
structured native shape contracts. The optional build plan includes both native
matrix modules, their dependencies and their existing C adapters. No numerical
implementation or existing C symbol changed.

Validation commands (CMD):

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python bindings/python/example.py
```

All 69 focused tests passed: 52 generator/workflow tests, 15 Python integration
tests and two benchmark harness tests. Matrix integration tests cover all eight
methods in checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) builds,
including native statuses and partial outputs, singular matrices, empty RHS
batches, shape constraints, conversions, caller buffers and overlap rejection.
Validation used GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5 on Windows. The example ran successfully.
The full FPM suite was not run because changes affect optional interface tooling
and documentation, with unchanged numerical implementations and global build
configuration. Other platforms and compilers remain unverified.

The read-only pipeline check passed for all 80 artifacts. Changed local Markdown
links, UTF-8/BOM, Fortran ASCII/line limits and whitespace checks passed. The
native `linalg.f90` diff contains only comments. Timing baselines were not refreshed.

## Multivariate normal density interface validation (2026-11-24)

Validation commands (CMD):

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s benchmarks -p test_compare_python_scipy.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python bindings/python/example.py
```

All 78 focused tests passed: 56 generator/workflow tests, 20 Python integration
tests and two benchmark harness tests. New independent fixtures cover function
result/status emission, required optional arguments, invalid policy rejection,
Python array defaults, method prefixes, build-plan/coverage integration, compiled
C11 clients and C++17 header checks. The five multivariate integration tests cover
reference values, default dimensions, singular support, invalid/nonfinite inputs,
layout conversions, shape/alias rejection, C output preservation and direct
native Fortran/C agreement. Numerical NaN/infinity values are retained.

Tests ran on Windows with GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. The development library
was exercised in checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`)
builds, also using `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C clients use `-std=c11 -Wall -Wextra -Werror`; headers also pass C++17 checks.
The example ran successfully. Other platforms/compilers remain unverified.

The development DLL now links with its final basename inside a temporary staging
directory before atomic publication. This preserves its embedded Windows import
name for C/Fortran clients; old cached builds are invalidated. Both client types
linked and ran successfully against the rebuilt DLLs.

Native numerical implementations and global FPM configuration are unchanged;
`multivariate_normal.f90` changes contain only documentation. Validation targets
the affected optional generator/build/runtime paths, so the full FPM suite was
not rerun. Timing baselines were not refreshed.

The read-only pipeline check passed for all 84 artifacts. Shape-policy agreement,
local Markdown links, encoding/BOM, Fortran ASCII/line limits and whitespace
checks passed. Reviewed coverage now includes 98 Python methods and ten C array
adapters; it remains a reviewed subset, not whole-project coverage.

## Multivariate Student t density interface validation (2026-11-24)

Validation commands (CMD):

```text
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python bindings/python/example.py
```

All 25 Python integration tests passed, including five new Student t tests.
Both checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries
were exercised, using `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The new tests cover 1D/2D/3D reference values, explicit and default parameters,
finite df through 100, exact infinite-df agreement with the normal methods,
singular PDF/log-PDF policies, invalid/nonfinite inputs, layout conversions,
shape/alias rejection, and C call-status/output preservation. Compiled Fortran
clients compare native and C results, including NaN/infinity cases. C clients
compile/run under `-std=c11 -Wall -Wextra -Werror`; headers pass C++17 checks.
The example ran successfully with both Student t methods.

Validation used GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5 on Windows. Other platforms/compilers
remain unverified. No generator implementation, Python runtime, numerical code
or global FPM configuration changed. The native module diff contains comments
only; tests target the expanded optional build plan and its interfaces. The full
FPM suite and unchanged generator unit tests were not rerun. Timing baselines
were not refreshed.

The read-only pipeline check passed for all 88 artifacts. Native shape-policy
agreement, Markdown local links, encoding/BOM, Fortran ASCII/line limits and
whitespace checks passed. Reviewed coverage now includes 100 Python methods and
12 C array adapters; whole-project coverage remains broader than this subset.

## Dirichlet and array-result validation (2026-11-25)

Validation commands (CMD):

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s bindings/python/tests -p test_dirichlet.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python bindings/python/example.py
```

All 60 generator/workflow tests passed, including independent compiled vector
and matrix result fixtures, C buffer preservation, length-choice guards, invalid
policies and source-contract drift. The 25 existing Python integration tests
passed, and all six new Dirichlet tests passed on the focused rerun after fixing
a ctypes scalar-output pointer type in the test. Together these cover 91 test
cases. The implementation required no correction from the numerical comparisons.
The example ran successfully with all six Dirichlet methods.

Dirichlet coverage includes full/shortened points, k=1, simplex boundaries and
sum tolerance, invalid/nonfinite concentrations, reference densities/entropy/
moments, covariance identities, dtype/layout conversions, shape/alias rejection,
caller-buffer identity and preservation, native NaN outputs and direct Fortran/C
agreement. C clients exercise all six methods under C11 with
`-Wall -Wextra -Werror`; headers also pass C++17 checks.

Tests used GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5 on Windows. The libraries were tested
in checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) builds, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. Other platforms and
compilers remain unverified.

All 92 artifacts passed the read-only pipeline check. Native shape-policy
agreement, local Markdown links, encoding/BOM, Fortran ASCII/line limits and
whitespace checks passed. Stripping comments confirms unchanged executable
Dirichlet/Student t code. Sampling and private validation now have readable
shape documentation, including the native empty-batch exception; RNG C handles
are outside this batch. No new external dependency or numerical formula was
introduced. The full FPM numerical suite was not rerun: the changed generator,
optional ABI/runtime and dependency build plan are covered by the focused checks.
Timing baselines were not refreshed.

## Integer-input distribution interface validation (2026-11-25)

Validation commands (CMD):

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s bindings/python/tests -p test_discrete_multivariate.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
python bindings/python/example.py
```

All 64 generator/workflow tests passed. Independent integer fixtures compile and
run in checked and optimized profiles, including `-ftrapv` for the checked integer
guards, INT_MIN/INT_MAX arrays, widened sum limits and unchanged rejected outputs.
All 31 existing Python integration tests passed; the six new discrete-multivariate
cases passed on their focused rerun after correcting a C test's bitwise covariance
symmetry assumption to a numerical check. The native entries differed by one
rounding unit; numerical implementations were not changed. These checks cover
101 distinct test cases. The example ran successfully with all ten new methods.

The new cases cover SciPy reference values, mass/support behavior, zero trials
and populations, final-probability adjustment, entropy and covariance identities,
integer dtype/endianness/alignment conversions, rejected floats/booleans/overflow,
shape/alias validation, caller-buffer identity/preservation and direct native/C
agreement. Compiled C clients call all ten symbols under C11 with
`-Wall -Wextra -Werror`; headers pass C++17 checks.

Validation used GNU Fortran 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5 on Windows, with GCC/G++ clients.
The shared libraries use checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized
(`-O3`) profiles, plus `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Other platforms/compilers remain unverified. Native numerical limitations and
probability-adjustment behavior are retained; explicit ABI bounds protect native
integer arithmetic without extending its precision.

The read-only pipeline check passed for all 100 artifacts. Native source diffs
contain documentation only after stripping comments. Shape-policy agreement,
Markdown local links, encoding/BOM, Fortran ASCII/line limits and whitespace
checks passed. Coverage now records 116 Python methods and 28 array C adapters
within the reviewed subset. No new dependency or numerical algorithm was added.
The full FPM numerical suite was not rerun: focused checks cover the changed
optional generator/runtime, C integration and dependency build plan. Timing
baselines were not refreshed.

## Dirichlet-multinomial distribution

`api.dirichlet_multinomial.pmf(x, alpha, n)` and `logpmf(x, alpha, n)`
return a Python float. `mean(alpha, n)`, `var(alpha, n)` and `cov(alpha, n)`
return NumPy arrays and accept an optional `out=` array. `alpha` and `x` have
shape `(k,)`, with `k >= 1`; covariance has shape `(k,k)`. Matrices and caller
buffers follow the existing column-major float64 contract. These are single
observations without broadcasting or batching. See the generated
[shape tables](../../docs/dirichlet_multinomial_shapes.md).

`alpha` must be finite and positive. Counts are real-valued inputs constrained
to finite nonnegative integers. Native invalid counts return NaN; finite integer
counts whose sum differs from `n` return zero mass and negative-infinite log mass.
This retains SciFort behavior, including NaN for negative or fractional counts,
which can differ from SciPy support handling. Invalid concentrations or negative
`n` produce native NaNs. Zero trials are supported, whereas the SciPy 1.15.3
reference used here requires positive `n`. Concentration sums and
intermediate moment products must remain finite; this batch adds no extended
range algorithm for extreme concentrations.

Python validates shapes, types, aliases, output buffers and the signed C integer
range before calling Fortran. The reviewed ABI caps `n` at 2147483646, consistently
with the other discrete multivariate adapters. Call-level errors raise in Python;
direct C calls return status 1 and preserve the output buffer. Valid calls return
status 0 even when the numerical result is NaN or infinity. The native Fortran
API retains its default-integer range, including `huge(0)` after the count-increment
fix. All C buffers must be valid, nonnull, aligned and nonoverlapping.

```python
mass = api.dirichlet_multinomial.pmf([1, 3], [2., 3.], 4)
mean = api.dirichlet_multinomial.mean([2., 3.], 4)
cov = api.dirichlet_multinomial.cov([2., 3.], 4)
```

### Validation: Dirichlet-multinomial batch (2026-11-25)

Windows validation used Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental). Commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python -m unittest discover -s bindings/python/tests -v
python bindings\python\example.py
```

All 42 Python binding integration tests passed on the final code/header state.
The five new cases cover reference masses and moments, zero trials, invalid
concentrations/counts, nonfinite/large counts, caller buffers, integer bounds,
output preservation and native/C agreement for all five methods. Each runs
against checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries;
both use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
The numerical module and count regression program are also compiled directly
with `-ftrapv -ffpe-trap=invalid` in the checked case, and `-ffpe-trap=invalid`
in the optimized case. C clients use `-std=c11 -Wall -Wextra -Werror`; C++17
header syntax checks also passed. The example demonstrates all five methods. The read-only pipeline check passed
for all 104 artifacts. Encoding/BOM, Fortran ASCII/line lengths, Markdown local
links and whitespace checks passed.

An initial comparison incorrectly asked SciPy to accept zero trials; this is now
a native-behavior check. The broader integration run also caught and corrected
a duplicate header guard in the new manifest. No generator/runtime implementation
changed. All 19 reviewed header guards are distinct. Coverage now records 121
Python methods and 33 array adapters in the reviewed subset.

The full FPM suite was not rerun: executable changes are confined to this
numerical module and its optional interfaces, covered by direct native tests and
the binding integration suite. Other platforms and extreme concentration ranges
remain unverified; benchmarks were not refreshed.

## Wishart and inverse-Wishart distributions

Both `api.wishart` and `api.invwishart` expose these methods:

| Python call | Result |
| --- | --- |
| `pdf(x, df, scale)` | Python float |
| `logpdf(x, df, scale)` | Python float |
| `entropy(df, scale)` | Python float |
| `mean(df, scale, out=None)` | float64 matrix of entrywise means |
| `mode(df, scale, out=None)` | float64 mode matrix |
| `var(df, scale, out=None)` | float64 matrix of entrywise variances, not a covariance tensor |

`p = scale.shape[0]`, with `p >= 1`; `scale`, `x` and matrix outputs have shape
`(p,p)`. Supply full, finite, symmetric positive-definite matrices. Degrees of
freedom are real and finite, with `df > p-1`. Inputs have no default scale or
batch/broadcast axis. Python accepts numeric matrix inputs in C or Fortran order
and converts them to aligned, column-major float64 storage when necessary.
`out=` must already be writable, aligned, Fortran-contiguous float64 of the exact
shape. It is returned by identity. Buffers may not overlap any input.

| Method | Additional existence condition | Native behavior when undefined |
| --- | --- | --- |
| Wishart mode | `df >= p+1` | matrix of NaNs; zero matrix at equality |
| Inverse-Wishart mean | `df > p+1` | matrix of NaNs |
| Inverse-Wishart variance | `df > p+3` | matrix of NaNs |

Invalid numerical parameters, singular/non-positive-definite matrices, and
nonfinite matrix entries produce native NaNs. In particular, singular evaluation
matrices produce NaN rather than a support-boundary density. This batch preserves
native behavior and does not add singular Wishart distributions. These choices
may differ from SciPy exceptions, zero densities or `None` for undefined moments.
A density may underflow to zero while `logpdf` remains finite.

Factorization uses lower triangles, but every matrix entry must be finite.
Densities and entropy use the scale's lower-triangle interpretation. The moment
formulas read the full scale entries; the Wishart density also reads the full
`x` matrix in its trace solve. Inverse-Wishart density factorization uses only
`x`'s lower triangle. No symmetry check or automatic symmetrization is performed:
supply symmetric, fully populated inputs for consistent results. These are
existing native conventions, retained by the adapters.

Python raises for invalid shapes, dtypes, aliasing and output buffers before
writing output. C uses explicit dimensions, column-major contiguous arrays and
caller-owned result buffers. All pointers must be valid, nonnull, aligned and
nonoverlapping. C status 1 means an invalid dimension and preserves the result
buffer. Status 0 means the call was valid, including numerical NaN/infinity
results. The later [batch sampling section](#wishart-and-inverse-wishart-batch-sampling)
describes the added samplers and their distinct status contracts.

See the generated [Wishart shapes](../../docs/wishart_shapes.md) and
[inverse-Wishart shapes](../../docs/invwishart_shapes.md). Native sampling and
private helper declarations also document dimensions and permitted empty batches.

```python
scale = [[2., .4], [.4, 1.]]
value = api.wishart.logpdf([[1.5, .2], [.2, 1.1]], 7., scale)
mean = api.invwishart.mean(7., scale)
variance = api.invwishart.var(7., scale)
```

### Validation: Wishart interface batch (2026-11-25)

Windows checks used GNU Fortran 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python -m unittest discover -s bindings/python/tests -v
python bindings\python\example.py
```

All 48 binding integration tests passed, including six new cases exercising
all twelve methods against SciPy, degrees-of-freedom thresholds, undefined
moments, finite log densities when PDFs underflow, matrix-triangle conventions,
invalid matrices, layout conversion, aliases, caller buffers, status/output
preservation, and native/C agreement. Tests use both checked
`-O0 -g -fcheck=all -fbacktrace` and optimized `-O3` libraries, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC` in both.
Native clients use the corresponding optimization/runtime-check flags; C clients
use `-std=c11 -Wall -Wextra -Werror`, with C++17 header syntax checks too.

The read-only consistency check passed for 112 generated artifacts, and the
example exercised all twelve new methods. All 21 reviewed header guards are
distinct. Encoding/BOM, ASCII Fortran, 132-column limits, Markdown local links
and whitespace checks passed. Reviewed coverage now includes 133 Python methods
and 45 array adapters.

After stripping comments, both native modules' executable code matches the
previous commit. The generator/runtime implementation is unchanged. Focused
native and complete binding integration checks cover the new manifests,
dependency build plan, aggregate header and output contracts; the full FPM
numerical suite was not rerun. Sampling remains native-only. Other platforms,
singular distribution extensions and extreme matrix/parameter ranges were not
newly validated; benchmark baselines were not refreshed.

## Matrix-normal and matrix-t distributions

| Python call | Result |
| --- | --- |
| `api.matrix_normal.pdf(x, mean=None, rowcov=None, colcov=None)` | Python float |
| `api.matrix_normal.logpdf(x, mean=None, rowcov=None, colcov=None)` | Python float |
| `api.matrix_normal.entropy(rowcov=None, colcov=None)` | Python float |
| `api.matrix_t.pdf(x, mean=None, row_spread=None, col_spread=None, df=1.0)` | Python float |
| `api.matrix_t.logpdf(x, mean=None, row_spread=None, col_spread=None, df=1.0)` | Python float |

For density calls, `m,n = x.shape`, with `m >= 1`, `n >= 1`. Evaluation and
mean matrices have shape `(m,n)`, the row covariance/spread `(m,m)`, and the column
covariance/spread `(n,n)`. Rectangular evaluation matrices are supported; there
is no batching or broadcasting. Missing mean becomes zero, and missing row or
column matrices become identities of the corresponding dimensions.

Entropy has no evaluation matrix: `m` comes from the supplied row covariance's
first extent, or is 1 when absent; `n` comes independently from the supplied
column covariance's first extent, or is 1 when absent. Thus `entropy()` is the
entropy of a 1-by-1 standard normal matrix. `entropy(colcov=np.eye(3))` uses a
1-by-3 matrix, while `entropy(np.eye(2), np.eye(3))` uses a 2-by-3 matrix.
These are explicit reviewed fallback dimensions in Python, matching native
Fortran defaults.

Every input entry must be finite. Covariance/spread matrices must be positive
definite; their lower triangles define the factorizations. Full upper triangles
must still contain finite values. Matrix-t `df` is finite and strictly positive;
its default is 1. Its spread matrices are not covariance matrices. For a 1-by-1
matrix with row spread `r` and column spread `c`, the ordinary Student-t scale is
`sqrt(r*c/df)`, preserving the native/SciPy matrix-t parameterization.

Numerical parameter errors retain native NaNs. Python rejects wrong ranks/shapes,
complex inputs and overlapping input buffers before the native call. Numeric
inputs are converted to aligned, column-major float64 storage when needed.
These scalar-result methods have no `out=` argument. Direct C adapters require
explicit dimensions and all arrays/scalars, including the promoted native
optional arguments. All pointers must be valid, nonnull, aligned and disjoint;
arrays use contiguous column-major storage. C status 1 rejects nonpositive
extents and preserves the scalar result. Status 0 retains numerical NaN/infinity
results. The later [batch sampling section](#matrix-normal-and-matrix-t-batch-sampling)
describes the added matrix samplers and their status contracts.

See the [matrix-normal shapes](../../docs/matrix_normal_shapes.md),
[matrix-t shapes](../../docs/matrix_t_shapes.md), and the generator's
[dimension-fallback policy](../../tools/cabi_generator/README.md#optional-array-dimension-defaults).
Shape comments also cover sampling and private helpers, including empty batches
and the covariance helper's permitted zero extent. The matrix-t sampler's existing
BSD-3-Clause notices and provenance are retained.

```python
x = [[.1, .2, .3], [.4, .5, .6]]
normal_logpdf = api.matrix_normal.logpdf(x)
t_logpdf = api.matrix_t.logpdf(x, df=3.)
entropy = api.matrix_normal.entropy(np.eye(2), np.eye(3))
```

### Validation: matrix-normal and matrix-t interface batch (2026-11-25)

Windows checks used GNU Fortran 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python -m unittest discover -s bindings/python/tests -v
python bindings\python\example.py
```

All 66 generator tests and 54 binding integration tests passed. The two new
independent generator tests validate fallback policy errors and compile/run an
unrelated numerical fixture with omitted/supplied dimension sources. The six
new integration cases cover rectangular matrix-normal references, the repository's
saved SciPy 1.17 matrix-t references, Student-t reductions, transpose identities,
optional arrays, independently omitted entropy covariances, invalid inputs,
layout conversion, aliases, scalar-output preservation, and native/C agreement
for all five methods. The native client also compares absent-argument entropy
calls directly with the corresponding explicit C inputs. Installed SciPy 1.15.3
has no `matrix_t`; a live comparison with that method was not run.

Integration tests use both checked `-O0 -g -fcheck=all -fbacktrace` and optimized
`-O3` libraries; both use `-std=f2018 -fimplicit-none -Werror=implicit-interface
-shared -fPIC`. Native clients use the corresponding checked/optimized flags.
C clients use `-std=c11 -Wall -Wextra -Werror`, with C++17 header syntax checks.
The independent fallback fixture also runs at `-O0 -g -fcheck=all` and `-O3`.

The example exercised all five new methods and entropy with absent covariances.
The read-only check passed for all 120 generated artifacts. All 23 reviewed
header guards are distinct. Encoding/BOM, ASCII Fortran, 132-column limits,
Markdown local links and whitespace checks passed. Reviewed coverage now records
138 Python methods and 50 array adapters.

Both native numerical implementations match the previous commit after stripping
comments; the matrix-t sampler's license notices are retained. The changes to
shared Python interface tooling are covered by its complete generator and binding
integration suites. The full FPM numerical suite was not rerun because the native
numerical code and overall FPM build/test process are unchanged. Sampling remains
native-only; other platforms and extreme parameter/matrix ranges were not newly
validated. Benchmark baselines were not refreshed.

## Poisson-binomial distribution

`api.poisson_binom` provides `pmf(k, p, loc=0.0)`, `logpmf`, `cdf`, `sf`,
`logcdf`, `logsf`, `ppf(probability, p, loc=0.0)` and `isf`. Each returns one
Python float. `p` is a rank-one vector of length `n >= 1`, containing finite
Bernoulli success probabilities in `[0,1]`; zeros and ones are permitted.
`loc` is a real support shift, defaulting to zero. These eight methods have no batching,
broadcasting or `out=` buffer argument.

Mass functions require an integer-valued `k-loc`; fractional or out-of-support
counts give zero mass and negative-infinite log mass. Tail functions floor
`k-loc`. Large finite observations are handled without converting them to default
integers; infinite observations yield the corresponding tail endpoints. NaN
observations or invalid probability vectors produce native NaNs. Quantile inputs
must be finite and in `[0,1]`; invalid probabilities produce NaN. Quantile
endpoints use the nominal support: PPF(0) and ISF(1) return `loc-1`, while PPF(1)
and ISF(0) return `loc+n`, including deterministic trial vectors.

Use finite `loc` for meaningful distribution calculations. Existing handling of
nonfinite shifts is retained: mass/tail methods evaluate the resulting shifted
observation, while quantile methods return NaN. Log tails are computed in the
log domain and can remain finite when their probabilities underflow to zero.

Python validates ranks and extents before calling C, and converts numeric inputs
to aligned, contiguous float64 as needed. Empty vectors or wrong ranks raise;
invalid probability values return native NaN. C adapters return status 1 for a
nonpositive trial count, preserving the scalar result; a valid call returns
status 0 even for numerical NaN/infinity. All C pointers must be valid, nonnull,
aligned and disjoint. Dimensions use C int, with valid buffers and sufficient
memory for native work arrays required.

The new status-returning symbols are named
`scifort_poisson_binom_<method>_explicit_f64`. Existing published scalar-returning
`scifort_poisson_binom_pmf_f64`, `scifort_poisson_binom_cdf_f64` and
`scifort_poisson_binom_ppf_f64` retain their original calling conventions.
The development Python library uses the new explicit adapters. The six mass/tail
public generics select the real-count native specifics; native integer overloads
remain available to Fortran callers. PPF/ISF use their direct native procedures.

See the [shape tables](../../docs/poisson_binom_shapes.md) and
[generic selection policy](../../tools/cabi_generator/README.md#reviewed-public-generic-selections).

### Poisson-binomial score

**SciFort extension:** `api.poisson_binom.logpmf_derivative_p(count, p, *, out=None)`
returns `ArrayResult(status, outputs)`. `outputs['logf']` is a float and
`outputs['dpvec']` is the length-`n` gradient of log mass with respect to `p`.
The observation is unshifted; this method has no `loc` argument.

```python
gradient = np.empty(3, dtype=np.float64)
result = api.poisson_binom.logpmf_derivative_p(
    1, [.2, .5, .8], out={'dpvec': gradient})
print(result.status, result.outputs['logf'], gradient)
```

`p` and the gradient have shape `(n,)`, `n >= 1`. Caller-owned outputs must be
writable, aligned, native float64 and contiguous, with no overlap with inputs.
C adds a final call-status pointer without changing the native procedure.
Nonpositive extents return status 1 with log mass and gradient unchanged;
valid extents return status 0, including numerical NaNs/infinities.

Invalid probabilities, nonfinite counts and fractional counts give NaN log
mass and gradients. Finite integer counts outside support and zero-mass
observations give negative-infinite log mass and NaN gradients. At probability
0 or 1, gradients are inward one-sided derivatives when the observed mass is
positive. Endpoint scores use closed forms; other scores use signed log-domain
leave-one-out masses, so finite gradients survive probability underflow.
A mathematically finite score beyond binary64 range can still overflow; small
scores near cancellation are limited by log-mass rounding. The general method
uses cubic work and linear workspace in the trial count; this change does not
add a faster score algorithm. Private allocation bounds are documented too.

Native probability tables use quadratic work in the number of trials; quantile
searches rebuild tables for their tail evaluations. This batch adds no caching
or bulk evaluation algorithm.

```python
p = [.2, .6, .8]
mass = api.poisson_binom.pmf(2, p)
log_tail = api.poisson_binom.logsf(2, p)
quantile = api.poisson_binom.ppf(.95, p)
```

### Validation: Poisson-binomial interface batch (2026-11-25)

Windows checks used GNU Fortran 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and FPM 0.12.0 alpha. Commands:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_generic_specifics.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python -m unittest discover -s bindings/python/tests -v
python bindings\python\example.py
```

All 69 generator tests passed; the three generic-selection cases were rerun after
adding the shape-table assertion. All 60 binding integration tests passed, with
six new cases covering eight SciPy methods, an equal-probability binomial
identity, independent outcome enumeration, quantile inequalities, endpoints,
invalid/nonfinite parameters, large observations, log-tail underflow, layout
conversion, shape guards, output preservation and native/C agreement.

Integration uses checked `-O0 -g -fcheck=all -fbacktrace` and optimized `-O3`
libraries, both with `-std=f2018 -fimplicit-none -Werror=implicit-interface
-shared -fPIC`. The changed numerical module and native client were also compiled
directly with `-ftrapv -ffpe-trap=invalid` in both configurations for the large
finite-count regressions. Native tests check integer/real overload agreement,
ordinary two-trial derivatives, a one-trial derivative and out-of-support large
positive/negative derivative counts. C11 clients use `-Wall -Wextra -Werror`;
C++17 header syntax checks also passed. The example exercised all eight methods.

Dependency inspection identified likelihood, score, random-variates and the
existing C API as native callers. The existing
`test_wallenius_poisson_binom` program passed after recompiling the changed
Poisson-binomial module and its test helpers and linking the cached native
library. This exercised the existing C ABI, likelihood scores, fitting and RNG
integration. The local cache-specific compile/run commands were:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\poisson-binom-regression ^
  src\stats\poisson_binom.f90 test\test_checks.f90 ^
  test\wallenius_poisson_binom_reference.f90 ^
  test\test_wallenius_poisson_binom.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\poisson-binom-regression\dependent.exe
build\poisson-binom-regression\dependent.exe
```

`fpm test --target test_wallenius_poisson_binom --profile debug` was started but
stopped when it triggered a broad rebuild of unrelated library/test targets.
The direct native check above passed; the FPM invocation did not finish and is
not counted as a passing run. The full FPM suite was not run. Cached native
dependencies were reused; the new-module direct tests additionally cover checked
and optimized builds from the current source.

The read-only consistency check passed for all 124 generated artifacts. All 24
reviewed header guards are distinct. Encoding/BOM, ASCII Fortran, 132-column
limits, Markdown links and whitespace checks passed. Coverage now records 146
Python methods and 58 array adapters in the reviewed subset. Existing published
C prototypes and symbols are unchanged. Native changes are limited to the two
conversion-safety fixes and documentation. Other platforms, very large trial
vectors and extended-range derivatives were not newly validated; benchmark
baselines were not refreshed.

## Poisson-binomial score validation (2026-11-25)

Validation used GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Commands from the repository root:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python bindings\python\example.py
```

All 72 generator tests and all 64 binding tests passed. The three independent
synthetic-status generator tests also passed separately after the final emitter
formatting change. Integration compiled checked `-O0 -g -fcheck=all -fbacktrace`
and optimized `-O3` libraries, with `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`. Native/C clients passed in both
configurations; the Poisson-binomial native module/client additionally passed
with `-ftrapv -ffpe-trap=invalid`. C11 and C++17 clients used
`-Wall -Wextra -Werror`.

New cases cover derivative enumeration, centered finite differences, binomial
score identities, an independent 80-digit Decimal reference for heterogeneous
underflow, deterministic probabilities, zero-mass observations, nonfinite and
fractional counts, caller-owned buffers, alias rejection and unchanged outputs
on invalid extents. Near-zero gradients use an absolute rounding tolerance.
The example exercised the score with a caller-owned gradient.

The existing `test_wallenius_poisson_binom` native dependency test passed after
recompiling the final numerical module with the exact cached-library compile/run
commands in the preceding validation section. This covers likelihood scores,
fitting, random sampling and the existing manual C ABI. The full FPM suite was
not run: the numerical change is confined to this module, while all generator
and configured binding integrations cover the shared adapter change. Cached
native dependencies were reused. A final declaration edit made an intermediate
binding run stale; the source-hash guard stopped it. The 64-test final run above
used regenerated metadata and completed successfully.

All 124 generated artifacts passed the read-only consistency check. Encoding,
BOM, ASCII Fortran, 132-column limits, local Markdown links and whitespace checks
passed. All previous Poisson-binomial C prototypes remain unchanged. Coverage is
147 Python methods and 59 array adapters in the reviewed subset. General scores
still require cubic work; cancellation accuracy and binary64 overflow limits
are described above. Other platforms and large-vector performance were not
newly validated.

## Multivariate entropy and marginal parameters

Both `api.multivariate_normal` and `api.multivariate_t` now expose `entropy`
and `marginal`. Native procedures retain their names and numerical behavior.

| Python call | Result |
| --- | --- |
| `multivariate_normal.entropy(mean=None, cov=None)` | Python float |
| `multivariate_t.entropy(loc=None, shape=None, df=1.0)` | Python float |
| `multivariate_normal.marginal(dimensions, mean, cov, *, out=None)` | `ArrayResult(status, outputs)` |
| `multivariate_t.marginal(dimensions, loc, shape, *, out=None)` | `ArrayResult(status, outputs)` |

Entropy dimension is inferred first from a supplied mean/location vector, then
from the supplied matrix's first axis, otherwise defaults to one. Supplied
vectors must have shape `(n,)` and matrices `(n,n)`, `n >= 1`; mismatches and
empty dimensions raise. Absent vectors become zeros and absent matrices become
identity. Provided location values must be finite even though entropy does not
depend on their values. This preserves native SciFort dimension inference.
Local SciPy 1.15.3 Student-t entropy uses a one-dimensional default when shape
is omitted, even with a longer loc; cross-library references therefore supply
an explicit identity shape for that case.
C always receives explicit arrays, n, and Student-t df.
Invalid numerical parameters return NaN with call status 0. Nonpositive C
extents return status 1 with the scalar output unchanged.

Both entropy functions permit PSD matrices and use the lower triangle, while
requiring every entry to be finite. Normal entropy uses numerical rank and the
pseudo-determinant, with rank-zero entropy zero. Finite-df Student-t entropy uses
the ambient dimension n and pseudo-determinant, including singular matrices;
this is a documented computational convention rather than a full-dimensional
density entropy for a degenerate law. Infinite df delegates to normal entropy,
including its rank convention. Invalid df gives NaN; the Python default is 1.

Marginal `dimensions` is a nonempty, rank-one **zero-based** integer vector in
Python. C and Fortran keep **one-based** indices. Let m be its length; n is the
input vector length. Vectors have shape `(n,)`, matrices `(n,n)`, selected
vectors `(m,)` and selected matrices `(m,m)`. Indices must be unique and in
range, implying `1 <= m <= n`; requested order is preserved. Floats and booleans
are rejected, and out-of-range Python indices raise before C conversion.
Duplicate indices return native status 2 and preserve caller-owned outputs.
Locations and all matrix entries must be finite. Selection symmetrizes from
the lower triangle; it does not require the input matrix to be positive definite.
Student-t marginal selection returns location/shape parameters; df is unchanged
and is not an argument or output of this native routine.

The normal output keys are `marginal_mean` and `marginal_cov`; Student-t uses
`marginal_loc` and `marginal_shape`. Pass buffers with these names in `out`.
They must be aligned, writable native float64, column-major, correctly shaped
and disjoint from each other and all inputs. Other buffers are converted as
needed; caller index arrays are never modified. Native statuses are 0 success,
1 invalid shape and 2 invalid parameters. Invalid C extents are rejected before
native execution; all failure paths preserve caller-owned outputs. All C array
and scalar output pointers must be valid, aligned, nonnull and have sufficient
storage; these adapters cannot verify addresses or buffer capacity.

```python
print(api.multivariate_normal.entropy(cov=np.eye(3)))
print(api.multivariate_t.entropy(shape=np.eye(3), df=5.0))
selected_mean = np.empty(2)
selected_cov = np.empty((2, 2), order='F')
result = api.multivariate_normal.marginal(
    [2, 0], [1., 2., 3.], np.eye(3),
    out={'marginal_mean': selected_mean, 'marginal_cov': selected_cov})
print(result.status, selected_mean, selected_cov)
```

See the [normal shape tables](../../docs/multivariate_normal_shapes.md) and
[Student-t shape tables](../../docs/multivariate_t_shapes.md). C symbols follow
`scifort_multivariate_normal_entropy_f64`, `scifort_multivariate_t_entropy_f64`,
`scifort_multivariate_normal_marginal_f64` and `scifort_multivariate_t_marginal_f64`.

## Multivariate parameter-interface validation (2026-11-25)

Validated on Windows with GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
python -m unittest discover -s bindings/python/tests -p test_multivariate_parameters.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python bindings\python\example.py
```

All 76 generator tests passed, including four new independent policy/compiled
fixture tests. The complete 70-test binding run passed all 64 existing tests;
two new assertions required correction: one expected SciPy's omitted-shape
Student-t dimension to match SciFort's, and one reused mutated C index test
storage across families. After those test-only fixes, all six new integration
tests passed in the focused rerun. No library behavior was changed to satisfy
those assertions.

Integration used checked `-O0 -g -fcheck=all -fbacktrace` and optimized `-O3`
libraries, both with `-std=f2018 -fimplicit-none -Werror=implicit-interface
-shared -fPIC`. Native clients compare all four adapters directly with native
procedures; C11 and C++17 clients use `-Wall -Wextra -Werror`. Tests cover entropy
references, independent defaults and dimension precedence, singular and normal
limits, invalid/nonfinite parameters, marginal ordering and lower triangles,
zero-/one-based conversion, read-only/endian/strided integer inputs, unsigned
range checks, unchanged inputs, output ownership/aliasing and failure preservation.
The updated example ran successfully. General Python-runtime changes justify
checking every existing configured interface; native numerical algorithms did
not change.

The existing native `test_multivariate` program also passed after compiling the
final native sources and linking cached dependencies:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\multivariate_normal.f90 src\stats\multivariate_t.f90 ^
  test\test_checks.f90 test\multivariate_reference.f90 test\test_multivariate.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\dependent.exe
build\multivariate-parameters-regression\dependent.exe
```

The cache paths above are local validation artifacts, not portable build paths.
This checks existing multivariate density/entropy/marginal, fitting and random
sampling paths without rebuilding unrelated modules. The full FPM suite was not
run. It remains required before release or merge under repository policy.

All 124 generated artifacts passed the read-only check. Previous published C
prototypes are unchanged. Encoding/BOM, ASCII Fortran, 132-column source limits,
Markdown links and whitespace were checked. Reviewed coverage is now 151 Python
methods and 63 array adapters. Other platforms and timing baselines were not
newly validated in that batch. Normal fitting is described below; see the later
[explicit RNG streams](#explicit-rng-streams-and-dirichlet-sampling) and
[CDF interfaces](#multivariate-box-cdf-and-normal-log-cdf) sections for their contracts.

## Multivariate normal fitting

`api.multivariate_normal.fit(data, fixed_mean=None, fixed_cov=None, *, out=None)`
returns `ArrayResult(status, outputs)` with `outputs['mean']` and `outputs['cov']`.
The input has shape `(n,k)`: n variables and k **observations by column**, both
positive. Outputs have shapes `(n,)` and `(n,n)`. This preserves native Fortran
orientation; SciPy fitting takes observations by row, so compare with `data.T`.
The native names `fixed_mean`/`fixed_cov` are retained in Python; SciPy calls
these parameters `fix_mean`/`fix_cov`.

With no constraints, the result is the sample mean and maximum-likelihood
covariance, divided by k rather than k-1. A supplied fixed mean is returned and
used for centering if covariance is estimated. A supplied fixed covariance is
returned after symmetrizing its lower triangle; an absent mean is still estimated
from the data. Either, both or neither parameter can be fixed. A single
observation is supported, yielding zero unconstrained covariance. Fixed
covariance may be PSD/singular; its lower triangle is authoritative, but every
entry must be finite. None remains genuinely absent in the native call, including
when the other fixed parameter is supplied.

Optional arrays must have the matching shapes when supplied. Python converts
numeric arrays to aligned column-major float64 as needed; complex inputs, shape
mismatches and empty extents raise. `out={'mean': mean_buffer, 'cov': cov_buffer}`
uses caller-owned, writable, aligned native float64 buffers with the exact shapes.
They must not overlap each other or any provided input, including fixed arrays.
The input data/fixed arrays remain unchanged. The wrapper allocates full-sized
ignored placeholders for absent arrays; present optional inputs are copied inside
the C adapter. Numerical fitting formulas and their arithmetic limits are unchanged.

```python
data = np.array([[1., 3., 5.], [2., 6., 4.]])
mean = np.empty(2)
cov = np.empty((2, 2), order='F')
result = api.multivariate_normal.fit(
    data, fixed_mean=[2., 3.], out={'mean': mean, 'cov': cov})
print(result.status, mean, cov)
```

C calls `scifort_multivariate_normal_fit_f64` with arguments in this order:
`(n, k, data, mean, cov, status, has_fixed_mean, fixed_mean, has_fixed_cov, fixed_cov)`.
Lengths and presence flags are by-value C int; status is an int pointer. Arrays
are double pointers to contiguous column-major storage; n,k must be positive.
Both fixed-array buffers must be valid, aligned, nonnull, disjoint and fully
sized even when their flags are 0. Flags are 0 absent or 1 present; other values
return status 1 with mean/cov unchanged. Invalid C extents likewise preserve
outputs. All flags are checked before any optional-array copy/native call.

Native numerical failures retain native outputs rather than promising
preservation: nonfinite data returns status 1 and NaNs in both outputs;
invalid fixed mean returns status 2 and NaNs in both; invalid fixed covariance
returns status 2, retains the computed/fixed mean, and writes NaN covariance.
Success returns status 0. Python exposes these statuses and partial outputs.
See the [native shape table](../../docs/multivariate_normal_shapes.md),
[manifest](../cabi_config/multivariate_normal.json) and
[optional-array generator policy](../../tools/cabi_generator/README.md#presence-controlled-optional-arrays).

## Normal-fitting interface validation (2026-11-25)

Validated on Windows with GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python bindings\python\example.py
```

All 79 generator tests and all 76 binding integration tests passed. Three new
independent generator tests validate policies, C/Python signatures and true
native presence/absence for all four combinations, including ignored NaN
placeholders. Six new fit integration cases compare SciPy and independently
computed centered cross-products, plus single observations, PSD/singular fixed
covariance, lower-triangle conventions, invalid/nonfinite inputs, optional shape
checks, layout conversion, input/output alias rejection, output ownership,
invalid flags/extents and native partial-output behavior.

Integration used checked `-O0 -g -fcheck=all -fbacktrace` and optimized `-O3`
libraries, both with `-std=f2018 -fimplicit-none -Werror=implicit-interface
-shared -fPIC`. Native and C11 clients exercise all four fitting combinations;
C11/C++17 checks use `-Wall -Wextra -Werror`. The updated example passed.
All existing binding tests ran because the validator, emitter and Python array
runtime are shared by configured interfaces. No native numerical algorithm was
changed.

The existing `test_multivariate` program passed with the final native source
and cached dependent modules/library, using:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\multivariate_normal.f90 src\stats\multivariate_t.f90 ^
  test\test_checks.f90 test\multivariate_reference.f90 test\test_multivariate.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\dependent.exe
build\multivariate-parameters-regression\dependent.exe
```

Those cache paths are local validation artifacts. The full FPM suite was not
run; the native edits are documentation and explicit implicit-none only, while
focused tests cover fitting and the generated interface/runtime changes. The
full suite remains required before release or merge under repository policy.

All 124 generated artifacts passed the read-only consistency check. All previous
multivariate-normal C prototypes are preserved. Encoding/BOM, Fortran ASCII and
132-column limits, local Markdown links and whitespace checks passed. Coverage
is 152 Python methods and 64 array adapters in the reviewed subset. Optional
input copies and ignored full-sized placeholders add memory overhead. Other
platforms, compiler-specific behavior and timing baselines were not newly
validated.

## Explicit RNG streams and Dirichlet sampling

**SciFort extension:** caller-owned MRG32k3a streams and snapshot/restore API.

```python
stream = api.rng(seed=12345)
snapshot = stream.state              # independent int64[6] copy
uniforms = stream.uniform(10)
stream.set_state(snapshot)           # validate and restore, preserving on error
samples = api.dirichlet.rvs_array(stream, [2., 3., 4.], n_samples=100)
print(samples.status, samples.outputs['samples'].shape)  # 0, (3, 100)
```

`RandomState(api, seed)` is also exported. Every stream owns its six-component
native MRG32k3a state and retains its library owner; no RNG is hidden in module
state. Seeds span the full signed int64 range; floats and booleans are rejected.
The serialized layout is the existing native `rng_get_state` order: first three
components in `[0,4294967087)`, last three in `[0,4294944443)`, with neither
triple all zero. Snapshots can be restored to reproduce the native stream.
`set_state` checks shape, integer range and recurrence validity before replacing
the live state. Snapshot mutations do not affect the stream. Independent stream
objects can be interleaved; do not mutate the same stream concurrently. These
are SciFort native streams, not NumPy/SciPy bit generators; equal seeds do not
promise equal sequences between libraries.

`stream.uniform(n, out=None)` returns a length-n float64 array in `(0,1)`.
A caller-owned output must be native float64, aligned, writable, contiguous,
correctly shaped and disjoint from state. n must be a nonnegative C-int extent.
An empty call validates state and leaves a valid stream unchanged. Invalid
states/counts raise without changing outputs or the live stream.

`api.dirichlet.rvs_array(state, alpha, *, n_samples=1, out=None)` returns
`ArrayResult(status, {'samples': array})`. For k concentrations the output shape
is `(k,n_samples)`, with independent simplex draws **by column**. Supply
`out={'samples': buffer}` for an aligned, writable, column-major native float64
buffer, disjoint from inputs/state. Integer n_samples is keyword-only; booleans
are rejected. It must fit nonnegative C int. A state from a different `Scifort`
instance is rejected, even when that instance loads the same library path.

Empty batches succeed without validating concentration values, including an
empty alpha vector, and do not advance a valid stream. Nonempty batches require
k >= 1 and finite positive concentrations. Invalid parameters return native
status 1, NaN output values where the shape has elements, and unchanged state.
A native numerical generation failure can advance state: completed columns are
retained and the failed/remaining columns are NaN. For example, very small
positive concentrations can underflow all inverse-Gamma draws to zero. This
behavior is preserved, not replaced by a new sampler. Typical successful draws
consume k native uniforms per column; numerical failures stop at the native
failure point. Both checked and optimized builds use the same native stream.

C includes [scifort_rng.h](../../include/scifort_rng.h) and calls:

```c
void scifort_rng_seed_i64(int64_t seed, int64_t values[6], int *status);
void scifort_rng_uniform_f64(int n, int64_t values[6], double *output, int *status);
void scifort_dirichlet_rvs_array_f64(int k, int n_samples, int64_t *state,
                                   double *samples, const double *alpha, int *status);
```

All C buffers and scalar output pointers must be valid, aligned, contiguous,
fully sized and disjoint, including for empty calls (use nonnull sentinels for
empty arrays). State is always validated, even when n/n_samples is zero. Seed
returns 0. Uniform statuses are 0 success, 1 invalid extent, 3 invalid state.
Dirichlet statuses are 0 success, 1 native parameter/numerical failure, 2 invalid
extent/shape, 3 invalid state. Extent/state errors preserve buffers and state;
native numerical errors retain native partial outputs and advanced state.
No Fortran descriptors, derived-type layout, opaque handles or mutable global
state cross this ABI. The six-component MRG32k3a format is an ABI commitment;
a future different RNG needs a separately documented format/interface.

See the [generated sampler shapes](../../docs/dirichlet_shapes.md) and
[reviewed codec policy](../../tools/cabi_generator/README.md#reviewed-serialized-state-codecs).
Multivariate CDFs are described in the later box-integration section; additional
distribution sampler bindings remain future work.

## RNG and sampling interface validation (2026-11-26)

Validated on Windows with GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6 and fparser 0.2.5. Commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -p test_random.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
python bindings\python\example.py
```

All 82 generator tests passed, including three independent two-component state
codec/output-dimension tests. All seven new RNG/sampler integration tests passed
in a focused run, then all 83 binding tests passed together. Integration builds
use checked `-O0 -g -fcheck=all -fbacktrace` and optimized `-O3`, both with
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C11 clients and C++17 header checks use `-Wall -Wextra -Werror`.

Native/C clients compare exact uniform draws, final recurrence components and
Dirichlet draws against the actual native procedures, including zero, negative,
large and signed-int64 endpoint seeds. Python checks stream splitting, snapshots,
restoration, independent ownership, open-interval uniforms, state/buffer validation,
empty batches and exact native uniform consumption. Dirichlet moments use analytic
means/variances with fixed-seed, six-standard-error mean bounds; simplex columns
sum to one. Tiny positive concentrations exercise native numerical underflow:
state is advanced through the failing draw and exported, while remaining output
columns become NaN. Invalid parameters do not advance state; invalid serialized
state preserves outputs. All configured bindings ran because the Python runtime
and generator are shared. The updated example also passed.

Existing native RNG reference-sequence/variates and multivariate sampling tests
passed using the updated Dirichlet source and cached native dependencies:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\rng-c-api-regression ^
  src\stats\dirichlet.f90 test\test_random.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\rng-c-api-regression\random.exe
build\rng-c-api-regression\random.exe
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\dirichlet.f90 test\test_checks.f90 test\multivariate_reference.f90 ^
  test\test_multivariate.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\dependent.exe
build\multivariate-parameters-regression\dependent.exe
```

These cache paths are local validation artifacts, not portable build paths.
The full FPM suite was not run: native RNG/sampling algorithms are unchanged,
while the bounded interface change is covered by native stream comparisons and
all configured binding integrations. The full suite remains required before
release or merge. Other platforms, RNG algorithms, concurrency of a shared
stream and timing baselines were not newly validated.

Final regeneration updated only generated argument comments; the sampler's
executable-source hash (excluding comments/blank lines) matches the tested
version. No numerical tests were repeated for those documentation-only edits.
Previous Dirichlet C prototypes remain unchanged. Coverage is now 153 generated
Python methods and 65 array adapters; two manual RNG C entry points and the
Python stream factory are additional interfaces outside that generated count.

The final read-only check passed for all 124 generated artifacts. Encoding/BOM,
Fortran ASCII and 132-column limits, local Markdown links and whitespace checks
also passed. The new manual RNG header is included by the public umbrella header;
C/C++ integration clients exercised all three new C entry points.

## Integer-count batch sampling

```python
state = api.rng(123)
counts = api.multinomial.rvs_array(state, 12, [0.2, 0.3, 0.5], n_samples=100)
draws = api.multivariate_hypergeom.rvs_array(state, [10, 20, 30], 12, n_samples=100)
assert counts.status == draws.status == 0
assert counts.outputs['samples'].shape == (3, 100)
```

Both methods return `ArrayResult(status, {'samples': array})`. Each column is
one count vector and sums to n on success. Counts are nonnegative; hypergeometric
counts also cannot exceed the corresponding population entry. Output arrays
have native-endian `np.intc` dtype (C int), shape `(k,n_samples)` and Fortran
column-major layout. Supply `out={'samples': buffer}` to reuse aligned, writable,
exactly shaped `np.intc` storage disjoint from all inputs and state. Float64 and
int64 output buffers are rejected when they do not match native C int.
`n_samples` defaults to 1, is keyword-only, and must be a nonnegative C integer;
booleans are rejected. Integer population inputs accept signed/unsigned integer
arrays after range checks; floats and booleans are rejected.

Both use the [explicit RNG stream](#explicit-rng-streams-and-dirichlet-sampling)
and preserve the native algorithm and sample order. Splitting a batch preserves
the stream. Uniform consumption depends on remaining counts and parameters;
do not assume a fixed number of uniforms per column. NumPy/SciPy seed streams
are not promised to match. Snapshot/restore, library ownership and alias rules
are the same as for Dirichlet. No state is hidden or shared globally.

For multinomial, k=size(p) may be zero for storage, but nonempty batches require
k>=1, n>=0 and valid adjusted probabilities. The native final-entry probability
adjustment is preserved. Empty batches succeed without validating n or p values.
Hypergeometric requires k=size(m)>=1, m>=0, and 0<=n<=sum(m), even when the batch
is empty. Valid empty batches and rejected parameters do not advance state.
A single category or zero draws also consumes no uniforms. Parameter failures
return status 1 and zero all sample entries. Empty multinomial p with a nonempty
batch returns status 1.

Additional ABI safety limits always apply, including empty batches: n must be
in [-2147483648,2147483646]; hypergeometric requires sum(abs(m))<=2147483646,
computed in widened arithmetic before native default-integer sums. Python rejects
violations before calling C. C returns status 2, preserving sample buffers and
state. Invalid extents also return 2; invalid state returns 3 unchanged. State is
validated even for empty calls, after extent/integer guards. Successful calls
return 0. Every native call exports its resulting state, including on failure.

```c
void scifort_multinomial_rvs_array_i32(int k, int n_samples, int64_t *state,
                                     int *samples, int n, const double *p, int *status);
void scifort_multivariate_hypergeom_rvs_array_i32(int k, int n_samples, int64_t *state,
                                               const int *m, int n, int *samples, int *status);
```

The `_i32` names identify the reviewed integer-count ABI. Buffers use C int and
require the native default integer kind to match `c_int`. All C pointers must be
valid, aligned, disjoint, nonnull and fully sized; empty arrays need nonnull
sentinels. C callers supply column-major storage. See the generated
[multinomial shapes](../../docs/multinomial_shapes.md#multinomial_rvs_array) and
[hypergeometric shapes](../../docs/multivariate_hypergeom_shapes.md#multivariate_hypergeom_rvs_array).

## Integer-output sampler validation (2026-11-26)

Validation uses GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and fparser 0.2.5 on Windows. Commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -p test_random.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The independent integer-output fixture compiles rank-one and rank-two outputs
for C11/Python clients, including empty arrays, preserved guard outputs and
invalid NumPy storage. Production integration checks exact native/C/Python
samples and final state, split-batch equivalence, signed seed endpoints,
nonnegative counts and totals, population bounds, analytic moments, invalid
parameters and output/state preservation. Checked builds use
`-O0 -g -fcheck=all -fbacktrace`; optimized builds use `-O3`. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C11 and C++17 checks use `-Wall -Wextra -Werror`.

The dependent native multivariate regression was compiled against the existing
local FPM archive, with the two edited native modules compiled directly:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\multinomial.f90 src\stats\multivariate_hypergeom.f90 ^
  test\test_checks.f90 test\multivariate_reference.f90 test\test_multivariate.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\dependent.exe
build\multivariate-parameters-regression\dependent.exe
```

These cache paths are local artifacts. The full FPM suite was not run: numerical
algorithms are unchanged, while the bounded generator/runtime change is checked
against every configured binding and independent compiled fixtures. The full
suite remains required before merge or release. Other platforms were not newly
validated. Existing C symbols are unchanged; generated coverage now includes
155 Python methods and 67 array adapters.

All 84 generator tests and all 86 binding integration tests passed, including
ten RNG/sampler checks and the updated density/moment C-guard regression. The
native multivariate regression passed. The final read-only pipeline check passed
for all 124 artifacts; encoding/BOM, Fortran ASCII/line limits, added local links
and whitespace checks passed. No numerical tests were repeated for the final
documentation-only edits.

## Multivariate vector batch sampling

```python
state = api.rng(123)
normal = api.multivariate_normal.rvs_array(
    state, mean=[1., 2.], cov=[[4., 1.], [1., 3.]], n=2, n_samples=100)
student = api.multivariate_t.rvs_array(
    state, loc=[1., 2.], shape=[[4., 1.], [1., 3.]], df=5, n=2, n_samples=100)
assert normal.status == student.status == 0
```

The signatures are:

```python
api.multivariate_normal.rvs_array(state, mean=None, cov=None, *, n=1, n_samples=1, out=None)
api.multivariate_t.rvs_array(state, loc=None, shape=None, df=1.0, *, n=1, n_samples=1, out=None)
```

Both return `ArrayResult(status, {'samples': array})`. Outputs are native-endian
float64, shape `(n,n_samples)`, with one vector per column. Explicit n defines
the dimension even when parameters are absent; it is not inferred from supplied
parameters or out buffers. Pass `n=2` for two-dimensional parameters. Both extent
keywords require nonnegative C integers and reject booleans; normal requires
positive n even for empty batches. Nonempty Student t batches require positive
n; empty Student t batches permit n=0. `out={'samples': buffer}` requires an
exactly shaped, aligned, writable, Fortran-contiguous float64 buffer disjoint
from inputs and state. Invalid Python storage raises before native execution.

Absent mean/loc selects native zeros, and absent cov/shape selects native
identity. None preserves native optional-array absence through presence flags;
it does not create an explicit default parameter array. Present vectors require
shape `(n)` and matrices `(n,n)`. All present array entries must be finite,
including the unused upper matrix triangle. The lower triangle is authoritative;
no symmetry check is performed. Singular positive-semidefinite matrices,
including all-zero matrices, are allowed using the existing native PSD cutoff.
Student t shape is not covariance: covariance is `df/(df-2)*shape` when df>2;
the mean exists for df>1. df must be positive or positive infinity. Python uses
the native default 1; C always supplies df explicitly. df=None is rejected.

These use the [explicit stream API](#explicit-rng-streams-and-dirichlet-sampling).
Successful normal sampling consumes n uniforms per column even for rank-zero
covariance. Student t consumes n+1 for finite df, n for infinite df. The
infinite-df samples agree with normal sampling up to rounding, and final state
matches exactly with the same native parameters and initial state. Native normal
and Student t add location at different stages. Splitting successful batches preserves stream
order. NumPy/SciPy seed sequences are not promised to match.

| Status | Meaning | Output and state behavior |
| ---: | --- | --- |
| 0 | Success | Sample columns and advanced native state |
| 1 | Invalid extent, shape or presence flag | Transport rejection preserves caller outputs and state |
| 2 | Invalid native parameters or Student t scale generation failure | Entire batch NaN; state retained at the native failure point |
| 3 | Native PSD decomposition failure | Entire batch NaN; state unchanged |
| 4 | Invalid serialized RNG state | Output and state unchanged |

Normal validates parameters and PSD covariance even for zero columns. Student t
returns success without distribution validation for zero columns, including
invalid df or matrix values. Both always validate state, extents, supplied array
shapes and C presence flags. Valid empty calls do not advance state. Native
parameter rejection occurs before sampling. Student t can fail after consuming
uniforms, for example when a tiny positive df underflows the chi-square scale;
then it fills the **entire** batch with NaN and exports the advanced state.
Thus completed columns are also discarded on a later native generation failure.
Student t n=0 with nonzero columns returns native status 1 with no output elements.
These existing numerical behaviors are preserved.

```c
void scifort_multivariate_normal_rvs_array_f64(
    int n, int n_samples, int64_t *state, double *samples,
    int has_mean, const double *mean, int has_cov, const double *cov, int *status);
void scifort_multivariate_t_rvs_array_f64(
    int n, int n_samples, int64_t *state, double *samples,
    int has_loc, const double *loc, int has_shape, const double *shape, double df, int *status);
```

Flags must be 0 absent or 1 present. All pointers remain required, nonnull,
aligned, disjoint and fully sized, even when a flag is zero or a batch is empty.
Absent parameters' buffer values are ignored. Use nonnull scratch buffers for
zero-size arrays. Arrays use column-major storage; no Fortran descriptors or
RNG object layout crosses C. State belongs to the loaded library instance and
must not be mutated concurrently. See the generated
[normal shapes](../../docs/multivariate_normal_shapes.md#multivariate_normal_rvs_array)
and [Student t shapes](../../docs/multivariate_t_shapes.md#multivariate_t_rvs_array).

## Vector sampler validation (2026-11-26)

Validation uses GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and fparser 0.2.5 on Windows. Commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -p test_vector_sampling.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The independent counter-state fixture combines state codecs, optional-array
presence and promoted scalar inputs. Production clients compare exact native/C/
Python sample columns and final state for all four optional-array combinations,
finite/infinite df and native omitted df. Integration also checks split batches,
normal limits, analytic moments, singular/zero matrices, lower-triangle use,
empty-batch differences, tiny-df underflow, guard preservation and output buffers.
Checked builds use `-O0 -g -fcheck=all -fbacktrace`; optimized builds use `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
Strict C11 clients and C++17 header checks use `-Wall -Wextra -Werror`.

The dependent native multivariate regression compiled both edited native modules
directly and reused the existing local FPM dependency archive:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\multivariate_normal.f90 src\stats\multivariate_t.f90 ^
  test\test_checks.f90 test\multivariate_reference.f90 test\test_multivariate.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\dependent.exe
build\multivariate-parameters-regression\dependent.exe
```

These cache paths are local artifacts. The full FPM suite was not run: numerical
algorithms are unchanged, and the generator/interface effects are bounded by
compiled fixtures, all configured binding integrations and the native dependent
test. The full suite remains required before merge or release. Other platforms
were not newly validated. Existing C symbols are unchanged; generated coverage
now includes 157 Python methods and 69 array adapters. Optional present arrays
are copied by the existing bridge, and native Student t still factors the shape
for each column; this change does not optimize either implementation.

All 86 generator tests and all 92 binding tests passed, including the six new
sampler tests in checked and optimized builds and strict native/C/C++ clients.
The first focused run exposed an overly strict cross-family infinite-df sample
comparison (maximum difference 8.9e-16); the corrected test allows rounding while
requiring exact final state. Each method's native/C/Python stream comparison
remains exact. The native dependent multivariate regression also passed.
The final read-only check passed for all 124 generated artifacts. Encoding/BOM,
Fortran ASCII/line limits, added local links and whitespace checks passed.
No numerical tests were repeated for the final documentation-only edits.

## Wishart and inverse-Wishart batch sampling

```python
state = api.rng(123)
scale = [[2., .4], [.4, 1.]]
w = api.wishart.rvs_array(state, 7., scale, n_samples=100)
iw = api.invwishart.rvs_array(state, 7., scale, n_samples=100)
assert w.status == iw.status == 0
assert w.outputs['samples'].shape == (2, 2, 100)
```

Both signatures are `rvs_array(state, df, scale, *, n_samples=1, out=None)`.
They return `ArrayResult(status, {'samples': array})`. p is inferred from square
scale; sample shape is `(p,p,n_samples)`. Each matrix occupies one slice along
the third axis, with native-endian float64 Fortran layout. C storage places all
p*p entries of one matrix before the next. NumPy/SciPy commonly place the sample
axis first; use `np.moveaxis(samples,2,0)` when that orientation is needed.
`out={'samples': buffer}` requires exact shape/dtype, alignment, writeability,
Fortran contiguity and disjointness from scale/state. n_samples must be a
nonnegative C integer; floats and booleans are rejected. Inputs may be converted,
while caller outputs must already meet the storage contract.

Successful nonempty draws require p>=1, finite df>p-1 and finite SPD scale.
The lower scale triangle is authoritative; all entries, including the ignored
upper triangle, must be finite. Singular scale is rejected. The native Bartlett
Wishart and Wishart-inversion inverse-Wishart algorithms remain in use. They
share the [explicit RNG bridge](#explicit-rng-streams-and-dirichlet-sampling),
consume p*(p+1)/2 uniforms per successful matrix and preserve stream order when
splitting batches. Native/C/Python samples and final state agree exactly for
the same sampler, parameters and starting state. NumPy/SciPy seeded streams do
not match by contract. Snapshot/restore and library ownership rules are unchanged.

Empty batches skip native distribution validation, so invalid df or scale values
can return success without advancing a valid stream. Native code only checks
leading output extents on this path; C/Python additionally require square scale
and matching tensor shapes even when empty. Zero-dimensional `(0,0)` scale is
accepted for an empty batch; it returns native shape status 1 for a nonempty
batch, with no sample elements. All state/extent/buffer rules still apply.

| Status | Meaning | Output/state behavior |
| ---: | --- | --- |
| 0 | Native success | Generated matrices and advanced state |
| 1 | Invalid extent or shape | Transport rejection preserves caller output/state |
| 2 | Invalid native df or scale values | Failed matrix and all later matrices NaN; no draws consumed |
| 3 | Native SPD/solve failure | Completed matrices retained; failed and later matrices NaN; consumed state exported |
| 4 | Invalid serialized RNG state | Output/state unchanged |

Both native batch routines now explicitly fill the previously unwritten
remainder with NaN when a scalar draw fails. Successful sample generation is
unchanged. Native parameter validation failures occur before RNG consumption.
Inverse-Wishart may fail after drawing its internal Wishart matrix; state then
includes those uniforms. Existing extreme-df limitations remain: for p=1 and a
tiny positive df, chi-square inversion can produce a nonfinite draw. At df=1e-300
the checked and optimized tests observe NaN Wishart output with native status 0,
while inverse-Wishart reports status 3 when the subsequent factorization fails. These interfaces preserve
that numerical behavior; status 0 is not a universal finite/SPD guarantee for
extreme parameters. Ordinary-parameter tests check SPD, symmetry and moments.

```c
void scifort_wishart_rvs_array_f64(int p, int n_samples, int64_t *state,
                                 double df, const double *scale, double *samples, int *status);
void scifort_invwishart_rvs_array_f64(int p, int n_samples, int64_t *state,
                                    double df, const double *scale, double *samples, int *status);
```

All pointers must be valid, aligned, disjoint, nonnull and fully sized, including
empty calls; use nonnull scratch storage for zero-size arrays. State uses six
int64 components. Fortran descriptors stay inside the adapter. See the generated
[Wishart shapes](../../docs/wishart_shapes.md#wishart_rvs_array) and
[inverse-Wishart shapes](../../docs/invwishart_shapes.md#invwishart_rvs_array).

## Wishart sampler validation (2026-11-26)

Validation uses GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and fparser 0.2.5 on Windows. Commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_rank_three_outputs.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -p test_wishart_sampling.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The independent rank-three fixture checks third-axis extent parsing, tensor
layout, C/Python buffer ownership, zero extents and rejection of unsupported
rank/type/intent policies. Sampler integration compares exact native/C/Python
samples and final state, split and one-matrix batches, lower-triangle use,
symmetry/SPD, analytic mean/entrywise variance, empty and invalid parameters,
state/buffer guards and defined failure remainders. A deterministic later
inverse-Wishart failure checks retained completed matrices and advanced state:
seed 2**40+123, ten initial uniforms, df=0.0001, unit one-dimensional scale.
The first matrix succeeds and the second fails. A separate tiny-df check records
the existing Wishart NaN/status-0 limitation rather than assuming a zero draw.

Checked builds use `-O0 -g -fcheck=all -fbacktrace`; optimized builds use `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
Native/C clients are compiled and run for both builds. C11 and C++17 header
checks use `-Wall -Wextra -Werror`. The native matrix-distribution regression
also compiled the edited modules directly, reusing local FPM dependencies:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\wishart.f90 src\stats\invwishart.f90 test\test_checks.f90 ^
  test\test_matrix_distributions_reference.f90 test\test_matrix_distributions.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\matrix.exe
build\multivariate-parameters-regression\matrix.exe
```

These cache paths are local artifacts. The full FPM suite was not run: the native
change affects only previously unwritten batch-error remainders, while compiled
generator fixtures, all configured bindings and the native matrix-distribution
regression cover the affected interfaces and dependencies. The full suite
remains required before merge or release. Other platforms were not newly
validated. Existing C prototypes and successful sampler algorithms are unchanged;
coverage now includes 159 Python methods and 71 array adapters. Matrix-normal
and matrix-t batch samplers are described in the later sampling section.

All 88 generator tests and all 98 binding tests passed. A subsequent focused run
of all six sampler tests passed with the additional deterministic late-failure
native/C/Python checks, in checked and optimized builds. The native dependent
matrix-distribution regression passed. All 124 generated artifacts passed the
read-only consistency check. Encoding/BOM, Fortran ASCII/line limits, added local
links, preserved existing C prototypes and whitespace checks passed. No numerical
tests were repeated for final documentation-only edits.

## Matrix-normal and matrix-t batch sampling

```python
state = api.rng(123)
mean = [[1., 2., 3.], [4., 5., 6.]]
row = [[2., .3], [.3, 1.]]
col = [[1., .1, .2], [.1, 2., .3], [.2, .3, 3.]]
normal = api.matrix_normal.rvs_array(state, mean, row, col, m=2, n=3, n_samples=100)
student = api.matrix_t.rvs_array(state, mean, row, col, df=12, m=2, n=3, n_samples=100)
assert normal.status == student.status == 0
```

```python
api.matrix_normal.rvs_array(state, mean=None, rowcov=None, colcov=None,
                           *, m=1, n=1, n_samples=1, out=None)
api.matrix_t.rvs_array(state, mean=None, row_spread=None, col_spread=None, df=1.0,
                      *, m=1, n=1, n_samples=1, out=None)
```

Both return `ArrayResult(status, {'samples': array})`. Outputs have shape
`(m,n,n_samples)`, with one rectangular matrix per third-axis slice, native-endian
float64 and Fortran-contiguous layout. m/n are explicitly requested row/column
dimensions; neither is inferred from supplied parameters or out buffers. All
three extent keywords default to 1, accept nonnegative C integers and reject
booleans. Positive m and n are required for successful nonempty draws.
`out={'samples': buffer}` requires exact shape/dtype, alignment, writeability,
Fortran contiguity and disjointness from inputs/state. Empty array pointers still
use valid nonnull storage. `np.moveaxis(samples,2,0)` moves the sample axis first.

Optional mean has shape `(m,n)`, the row matrix `(m,m)` and the column matrix
`(n,n)`. None preserves native absence: zero mean and identity row/column matrices.
All present entries must be finite, including ignored upper triangles. Row and
column matrices must be positive definite; singular matrices are rejected.
Their lower triangles define symmetry; no explicit symmetry check is performed.
Python validates ranks/shapes/buffers before C. Numerical parameter failures
remain native statuses with native output values.

For column-major vectorization, matrix-normal covariance is
`kron(colcov,rowcov)`. Matrix-t uses the existing unscaled inverse-Wishart mixture:
row covariance is drawn from `InvWishart(df+m-1,row_spread)`, followed by a
matrix-normal draw with col_spread. Thus for df>2 the vectorized covariance is
`kron(col_spread,row_spread)/(df-2)`; the mean exists for df>1. This differs from
multivariate Student t's scale convention. Matrix-t df must be finite and positive;
positive infinity is invalid. Python uses native default 1; C always supplies df.

Both reuse the [explicit RNG stream](#explicit-rng-streams-and-dirichlet-sampling).
Normal sampling consumes m*n uniforms per matrix. Successful matrix-t sampling
consumes m*(m+1)/2+m*n per matrix. Splitting successful batches preserves samples
and final state. Native/C/Python streams agree exactly for the same method,
parameters and starting state; NumPy/SciPy seed streams are not promised to match.
Each stream belongs to its loaded library instance and must not be mutated
concurrently. Snapshot/restore and ownership rules are unchanged.

Empty batches return native success without shape or parameter validation,
including zero leading extents and invalid matrix-t df. The C/Python contracts
still validate requested extents, present array shapes, buffers, flags and state.
A nonempty batch with a zero leading extent returns native status 1 and has no
output elements. Neither empty calls nor rejected transport arguments advance
valid state.

| Status | Meaning | Output/state behavior |
| ---: | --- | --- |
| 0 | Success | Sample matrices and advanced state |
| 1 | Invalid extent/shape/flag; also matrix-normal nonfinite mean | Transport errors preserve buffers/state; native nonfinite mean gives NaNs |
| 2 | Native invalid parameter values or matrix-t df | Failed and later matrices NaN; no draws consumed |
| 3 | Native SPD/solve failure | Completed matrices retained; failed and later matrices NaN; consumed state exported |
| 4 | Invalid serialized RNG state | Output and state unchanged |

Both native batch procedures now define previously unwritten remainder slices
as NaN when a scalar draw fails. Completed matrices are retained. Matrix-normal
checks row/column SPD before drawing; its parameter/factorization failures do
not advance state. Matrix-t checks row SPD through the inverse-Wishart sampler,
then checks column SPD after generating that row covariance. A non-SPD column
matrix can therefore advance state by m*(m+1)/2 uniforms before returning 3.
Nonfinite matrix-t mean returns 2; native matrix-normal uses 1 for nonfinite mean.
Those existing status conventions are preserved. Tiny positive matrix-t df can
cause an inverse-Wishart generation failure after RNG consumption; status 3,
NaN remainder and advanced state are preserved. Singular row/column spreads are
not supported, and this interface does not replace the native numerical algorithms.

```c
void scifort_matrix_normal_rvs_array_f64(
    int m, int n, int n_samples, int64_t *state, double *samples,
    int has_mean, const double *mean, int has_rowcov, const double *rowcov,
    int has_colcov, const double *colcov, int *status);
void scifort_matrix_t_rvs_array_f64(
    int m, int n, int n_samples, int64_t *state, double *samples,
    int has_mean, const double *mean, int has_row_spread, const double *row_spread,
    int has_col_spread, const double *col_spread, double df, int *status);
```

Each flag is 0 absent or 1 present. All C pointers remain required, nonnull,
aligned, disjoint and fully sized even when a flag is zero or a batch is empty.
Absent inputs' buffer values are ignored. Matrices/tensors use column-major
storage and state uses six int64 components. No descriptors or derived-type
layout cross C. See [matrix-normal shape tables](../../docs/matrix_normal_shapes.md#matrix_normal_rvs_array)
and [matrix-t shape tables](../../docs/matrix_t_shapes.md#matrix_t_rvs_array).

## Matrix sampler validation (2026-11-26)

Validation uses GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and fparser 0.2.5 on Windows. Commands:

```bat
pushd tools\cabi_generator\tests
..\..\..\build\cabi-generator-venv\Scripts\python.exe -m unittest test_state_codecs test_rank_three_outputs -v
popd
python -m unittest discover -s bindings/python/tests -p test_matrix_sampling.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The generator implementation is unchanged; seven focused state-codec/optional-
scalar and rank-three fixture tests check the capabilities reused here. Sampler
integration checks all eight optional-array combinations per family, genuine
absence and explicit zero/identity agreement, native/C/Python samples and final
state, split batches, native omitted df versus explicit df=1, and all three C
presence flags. Native clients use rectangular 2-by-3 samples. Moment checks
include the full vectorized row/column covariance, with covariance errors scaled
by marginal standard deviations. Error tests cover empty/zero extents, invalid
df/mean/SPD matrices, buffer ownership, nonfinite ignored C buffers, tiny-df
mixture failures and column-factorization failure after RNG consumption.

A deterministic later matrix-t failure (seed 2**40+123, ten initial uniforms,
one row/column, df=0.0001) checks retained completed output, NaN remainder and
advanced state in native/C/Python clients. Checked builds use
`-O0 -g -fcheck=all -fbacktrace`; optimized builds use `-O3`. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C11 and C++17 checks use `-Wall -Wextra -Werror`.

The dependent native matrix-distribution regression compiles both edited modules
and reuses existing local FPM dependency objects:

```bat
gfortran -O0 -g -fcheck=all -fbacktrace ^
  -I build\gfortran_2806A042DAA8BBF7 -J build\multivariate-parameters-regression ^
  src\stats\matrix_normal.f90 src\stats\matrix_t.f90 test\test_checks.f90 ^
  test\test_matrix_distributions_reference.f90 test\test_matrix_distributions.f90 ^
  build\gfortran_3C159EB802C22FB9\scifort\libscifort.a ^
  -o build\multivariate-parameters-regression\matrix.exe
build\multivariate-parameters-regression\matrix.exe
```

These cache paths are local artifacts. The full FPM suite was not run: only the
two batch procedures' previously unwritten failure remainders change numerical
behavior, while focused fixtures, all configured binding integrations and the
native matrix-distribution regression cover the affected paths. The generator
and shared build/test process are unchanged. The full suite remains required
before merge or release. Other platforms were not newly validated. Successful
sampling algorithms and existing C prototypes are unchanged; the matrix-t SciPy
attribution and license remain intact. Generated coverage now includes 161
Python methods and 73 array adapters.

All seven focused generator tests, all six focused sampler tests and all 104
binding integration tests passed. The full binding run includes the added late-
failure native/C/Python case, checked and optimized libraries and strict C/C++
clients. The native dependent matrix-distribution regression passed. All 124
generated artifacts passed the read-only consistency check. Existing prototypes,
retained notices, bounded native changes, UTF-8/BOM, Fortran ASCII/line lengths,
added local links and whitespace checks passed. No numerical tests were repeated
for final documentation-only edits.

## Multivariate box CDF and normal log-CDF

```python
state = api.rng(123)
cov = [[1., .4], [.4, 2.]]
p = api.multivariate_normal.cdf(state, [.5, .3], cov=cov, maxpts=4000)
state.set_state(api.rng(123).state)
logp = api.multivariate_normal.logcdf(state, [.5, .3], cov=cov, maxpts=4000)
pt = api.multivariate_t.cdf(api.rng(123), [.5, .3], shape=cov, df=5, maxpts=4000)
```

The generated methods return float:

```python
api.multivariate_normal.cdf(state, x, mean=None, cov=None, allow_singular=False,
                           maxpts=0, abseps=1e-5, releps=1e-5, lower_limit=None)
api.multivariate_normal.logcdf(state, x, mean=None, cov=None, allow_singular=False,
                              maxpts=0, abseps=1e-5, releps=1e-5, lower_limit=None)
api.multivariate_t.cdf(state, x, loc=None, shape=None, df=1.0,
                      allow_singular=False, maxpts=0, lower_limit=None)
```

n=size(x) must be positive. x, location and lower_limit have shape `(n)`;
cov/shape has shape `(n,n)`. Optional arrays preserve genuine native absence:
zero location, identity matrix and negative-infinity lower bounds. The lower
matrix triangle is authoritative, but all matrix entries must be finite.
Location must be finite. Bounds may be infinite, but NaNs are invalid. PSD
singularity requires allow_singular=True; indefinite matrices are invalid.
Student t df must be positive or positive infinity, which delegates to normal
integration. Shape is not covariance. Native scalar parameters are required at
C and get explicit Python defaults. Python validates ranks, shapes, dtypes,
C-integer ranges and disjointness before C; no broadcasting is performed.

**SciFort interface convention:** state is explicitly required and comes first
in Python. Native Fortran still accepts absent state (fixed local seeds), and
SciPy uses its own RNG convention. The existing [stream API](#explicit-rng-streams-and-dirichlet-sampling)
provides snapshot/restore and library ownership. C always validates the six-int64
state, even when an analytic path consumes no random draws. One-dimensional
CDFs are analytic and leave state unchanged. Normal log-CDF with diagonal
covariance also leaves state unchanged and sums stable interval logarithms,
remaining finite when independent tail probabilities underflow. Multivariate
normal CDF generally still uses QMC for diagonal matrices. Correlated log-CDF
logs the ordinary probability estimate, so underflow can still produce -infinity.

Integration uses the existing randomized, tent-transformed Halton implementation,
not SciPy's lattice sequence. Native/C/Python values and final state agree for
the same method, controls and initial state. Snapshot/restore reproduces a call;
repeated calls on one advancing stream can differ. State advancement depends on
dimension and adaptive QMC batches, not a fixed number of draws per CDF call.
Native changes to stopping decisions or numerical platforms may change streams.
Matching SciPy seeds does not imply matching values or RNG state.

Nonpositive maxpts selects the native dimension-dependent default: 1000000*n for
normal, 1000*n for Student t, capped at the native integer maximum. Positive
maxpts requests a point budget. The backend floors that budget at ten points;
it is approximate and analytic paths need none. Normal abseps must be finite
and positive, but is an error target, not a certified bound. Student t CDF uses
the backend's default absolute target 1e-5. Normal releps must be positive and
not NaN (positive infinity is accepted), but currently does not affect stopping.
CDFs do not return the backend's error estimate, point count or a convergence
status. Exhausting a budget can still return a finite approximate result and
call status 0; select suitable budgets and validate numerical accuracy for the
intended calculation. Setting maxpts=0 follows native defaults rather than
adding a smaller wrapper budget.

Reversed bounds swap each reversed coordinate and multiply by one negative sign
per reversal. Thus CDF may return a negative signed box value. Normal log-CDF
returns NaN for negative mass and -infinity for zero mass. The API retains native
NaN/infinity results for invalid distributions or integration failures. Inputs
can be converted; arrays must not overlap one another or state. Scalar function
methods expose no out mapping.

```c
void scifort_multivariate_normal_cdf_f64(
    int n, const double *x, int has_mean, const double *mean,
    int has_cov, const double *cov, int allow_singular, int maxpts,
    double abseps, double releps, int has_lower_limit, const double *lower_limit,
    int64_t *state, double *value, int *status);
void scifort_multivariate_normal_logcdf_f64(
    int n, const double *x, int has_mean, const double *mean,
    int has_cov, const double *cov, int allow_singular, int maxpts,
    double abseps, double releps, int has_lower_limit, const double *lower_limit,
    int64_t *state, double *value, int *status);
void scifort_multivariate_t_cdf_f64(
    int n, const double *x, int has_loc, const double *loc,
    int has_shape, const double *shape, double df, int allow_singular, int maxpts,
    int has_lower_limit, const double *lower_limit, int64_t *state,
    double *value, int *status);
```

Every pointer must be valid, aligned, nonnull, fully sized and disjoint, including
absent optional-array placeholders. Flags are 0/1. State and matrices use the
same six-int64 and column-major conventions as sampling. Status 1 rejects invalid
extent/flags and 4 rejects state, preserving result/state. Status 0 means native
execution occurred; it does not guarantee a finite probability or convergence.
Native-consumed state is exported even when the result is NaN. Python raises
RuntimeError for nonzero C call status; its own validation raises TypeError or
ValueError before C. The public state setter validates snapshots, so corrupt
state normally arises only through raw C or private-buffer mutation. See the
[normal shape contracts](../../docs/multivariate_normal_shapes.md) and
[Student t shape contracts](../../docs/multivariate_t_shapes.md).


The finite-df Student t backend handles zero conditional variances as
point masses. Regression cases cover perfectly correlated and anticorrelated
variables, finite interval intersections, mixed deterministic coordinates and
zero-rank matrices, with inclusive deterministic endpoints.

Validation commands for this extension (CMD):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_stateful_functions.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -p test_multivariate_cdf.py -v
python -m unittest discover -s bindings/python/tests -v
fpm test
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The binding tests build checked and optimized libraries and compile native,
C and C++ clients. The full Fortran suite is required here because the singular
Student t correction changes shared integration code.

## Real random matrix sampling

`api.ortho_group` and `api.special_ortho_group` expose `rvs(state, *, n=1)`
and `rvs_array(state, *, n=1, n_samples=1)`. Results are `ArrayResult` objects:
`outputs["sample"]` has shape `(n,n)` and `outputs["samples"]` has shape
`(n,n,n_samples)`. The batch axis is last, matching native Fortran, rather than
SciPy's leading batch axis. Dimensions are explicit keyword arguments and are
never inferred from output buffers. All nonnegative dimensions are permitted;
zero-dimensional matrices and empty batches succeed without consuming randomness.
Special-orthogonal samples have determinant +1; at n=1 they are always [[1]].
Orthogonal samples can have either determinant sign.

`api.random_correlation.rvs(state, eigs, tol=1e-13, diag_tol=1e-7)` infers
`n` from the one-dimensional eigenvalue array and returns `outputs["sample"]`
with shape `(n,n)`. It requires n >= 2, finite eigenvalues >= -tol, and
`abs(sum(eigs)-n) <= tol`. Both tolerances must be finite and nonnegative.
`tol` controls eigenvalue validation; `diag_tol` bounds the unit-diagonal error
before the native implementation sets the diagonal exactly to one. Eigenvalues
within tolerance can be slightly negative; they are not clipped. Numerical
accuracy still depends on conditioning, dimension, and floating-point rounding.
There is currently no correlation batch adapter.

```python
stream = api.rng(123)
q = api.ortho_group.rvs(stream, n=3)
assert q.status == 0
rotations = api.special_ortho_group.rvs_array(stream, n=3, n_samples=8)
corr = api.random_correlation.rvs(stream, [0.2, 0.8, 2.0])
assert corr.status == 0
```

Pass `out={"sample": buffer}` or `out={"samples": buffer}` to reuse a writable
float64 Fortran-contiguous array of the exact required shape. Inputs can be
copied into suitable storage. Outputs must not overlap any input, state, or other
output. Python rejects malformed dimensions, shapes, types and buffers before
calling C. Use an explicit `api.rng(seed)` stream belonging to the same API.
Repeated single draws and a batch with the same initial stream produce identical
matrices and final state. SciFort streams and algorithms do not reproduce SciPy's
bit sequences.

The generated C headers are included by `scifort.h`. Their symbols are
`scifort_ortho_group_rvs_f64`, `scifort_ortho_group_rvs_array_f64`,
`scifort_special_ortho_group_rvs_f64`,
`scifort_special_ortho_group_rvs_array_f64`, and
`scifort_random_correlation_rvs_f64`. Dimensions precede native arguments;
correlation retains the native argument order `(state,eigs,sample,status,tol,diag_tol)`.
C requires both tolerance scalars. Matrices use column-major layout, batches are
consecutive matrix slices, and state is a writable `int64_t[6]` buffer. All
buffers must be valid and nonoverlapping, including for zero extents; these thin
explicit-shape adapters do not check pointer validity or allocation capacity.

Status contracts:

| Status | Orthogonal groups | Random correlation |
| ---: | --- | --- |
| 0 | Success | Success |
| 1 | Invalid adapter dimension | Invalid adapter dimension (n < 2) |
| 2 | Native numerical failure | Invalid eigenvalues or tolerances |
| 3 | Unused | Native numerical failure |
| 4 | Invalid serialized RNG state | Invalid serialized RNG state |

Adapter validation errors preserve output and state, including invalid state on
an empty call. Correlation parameter errors zero the output without consuming
state. Numerical failures export all consumed RNG state. An orthogonal single
draw failure leaves a zero matrix; batch failure retains completed slices and
leaves later slices unspecified. Correlation numerical failure can leave a
partially transformed matrix. Always check status before using samples.

See the reviewed [orthogonal](../../docs/ortho_group_shapes.md),
[special-orthogonal](../../docs/special_ortho_group_shapes.md), and
[correlation](../../docs/random_correlation_shapes.md) native shape contracts.
Focused checks from the repository root (CMD):

```bat
python -m unittest discover -s bindings/python/tests -p test_random_matrix_sampling.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The focused test compiles the native/C agreement client
`test/test_random_matrix_c_api.f90`, runs a C11 client, checks C++17 headers,
and exercises Python with checked (`-O0 -g -fcheck=all -fbacktrace`) and `-O3`
shared libraries.

Local validation on 2026-11-27 used Python 3.13.3 and GNU Fortran/GCC/G++
17.0.0 20260510 (experimental) on Windows. All eight focused tests passed in
282.035 seconds, including both build configurations and the native/C/C++ clients.
The three native numerical implementations are unchanged apart from comments;
the full `fpm test` suite was not rerun for this bounded interface addition.

## Fixed-margin random tables

`api.random_table` provides `pmf(x, row, col)`, `logpmf(x, row, col)`,
`mean(row, col)`, `rvs(state, row, col)`, and
`rvs_array(state, row, col, *, n_samples=1)`. Probability methods return scalars
and `mean` returns a float64 matrix. Samplers return `ArrayResult` with an integer
`outputs["sample"]` matrix or `outputs["samples"]` cube.

Required shapes are row `(n_rows)`, col `(n_cols)`, x/sample/mean
`(n_rows,n_cols)`, and samples `(n_rows,n_cols,n_samples)`. Batch slices are last,
matching Fortran layout. Dimensions come from row and col; only n_samples is an
explicit output-size keyword. Probability, mean and single sampling require
nonempty margins. Empty batches also allow zero-length margins; use explicitly
typed integer arrays such as `np.array([], dtype=np.intc)`, since Python lists
with no elements do not identify an integer dtype.

```python
row, col = [3, 5], [2, 4, 2]
probability = api.random_table.pmf([[1, 1, 1], [1, 3, 1]], row, col)
mean = api.random_table.mean(row, col)
stream = api.rng(123)
result = api.random_table.rvs_array(stream, row, col, n_samples=10)
assert result.status == 0
samples = result.outputs["samples"]  # shape (2,3,10), dtype np.intc
```

Inputs must contain integers, with no floating, complex, or boolean values.
Python checks C-int range before conversion. Output buffers must be writable,
aligned, Fortran-contiguous `np.intc` arrays of the exact shape, passed through
`out={"sample": buffer}` or `out={"samples": buffer}`. The mean accepts a float64
output buffer through `out=buffer`. Inputs, output and state must not overlap.
The [native shape contracts](../../docs/random_table_shapes.md) also cover the
private marginal validator; its bounded-sum helper accepts any vector length.

Nonempty sampling requires nonnegative margins with equal totals. Native code
now checks sums before addition, requiring totals <= `huge(0)-1` so factorial
arguments `total+1` and `count+1` cannot overflow. This is 2147483646 for the
reviewed C-int build. The same domain applies to probability and mean calls.
Invalid margins produce NaN from pmf/logpmf/mean; negative table entries produce
NaN. Nonnegative tables whose row or column sums do not match the valid margins
have pmf 0 and logpmf -infinity, including tables whose sums exceed integer range.
Zero margins define an all-zero table with probability 1; its mean retains the
native NaN result for zero total. Avoid assuming uniformly high relative accuracy
for probabilities obtained by subtracting large log-factorials at large totals.

Status 1 denotes adapter dimension errors and preserves output/state. Invalid
serialized state returns 4, also preserving buffers, including on empty calls.
Native marginal errors return 2 with zeroed sample output and unchanged state;
status 3 denotes conditional-sampler failure. A numerical failure retains consumed
state and completed tables; the current table can be partial, and later tables
are zeroed. Empty batches skip native marginal validation but still validate
shapes, C-int representability and RNG state. Repeated single draws and split
batches match whole batches exactly for a shared initial stream. SciFort does
not reproduce SciPy's random bit sequences or its Boyett/Patefield method options.

The generated `scifort_generated_random_table.h`, included by `scifort.h`, exports
`scifort_random_table_{pmf,logpmf,mean,rvs,rvs_array}_f64`. Dimensions n_rows and
n_cols precede the native arguments; batch sampling additionally takes n_samples
before state. C uses contiguous column-major `int` table/count buffers, `double`
probability/mean outputs and caller-owned `int64_t[6]` state. All pointers must
be valid and non-NULL, even for empty arrays; sizes and nonoverlap are caller
responsibilities. Scalar native results retain NaN/infinity with status 0.
Integer-domain handling agrees with the native implementation.

Focused validation commands from the repository root (CMD):

```bat
python -m unittest discover -s bindings/python/tests -p test_random_table.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The focused test builds checked and optimized libraries, compares native/C/Python
values and RNG state, exercises a C11 client and C++17 headers, and compiles the
native random_table module with `-ftrapv` in its checked overflow client.

Local validation on 2026-11-27 used Python 3.13.3, SciPy 1.15.3 and GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental) on Windows. All 93 generator
tests passed in 599.194 seconds; all seven focused table tests passed in
275.567 seconds across checked and optimized builds. The pipeline checked all
140 artifacts. The numerical change is confined to random_table validation;
focused native/C/Python and overflow-trapping checks cover that behavior.
The full native `fpm test` suite was not rerun.

## Directional distributions

`api.uniform_direction.rvs(state, *, n=3)` returns one unit vector of shape
`(n)`. `rvs_array(state, *, n=3, n_samples=1)` returns column samples of shape
`(n,n_samples)`. Both return `ArrayResult` with `outputs["sample"]` or
`outputs["samples"]`. Dimensions are explicit; n >= 1 even for empty batches.
The one-dimensional sampler returns either -1 or +1. Empty batches advance no
state, but C/Python still require valid serialized state.

`api.vonmises_fisher` exposes:

| Method | Inputs | Result |
| --- | --- | --- |
| `pdf`, `logpdf` | x `(n)`, mu `(n)`, kappa | Scalar density/log density |
| `entropy` | mu `(n)`, kappa | Scalar differential entropy |
| `rvs` | state, mu `(n)`, kappa | ArrayResult: sample `(n)` |
| `rvs_array` | state, mu `(n)`, kappa, keyword n_samples=1 | ArrayResult: samples `(n,n_samples)` |
| `fit` | data `(n,n_obs)` | ArrayResult: mu `(n)`, scalar kappa |

Dimension n is inferred from mu or data and must be >= 2. Observations and
samples are columns, unlike SciPy's observation-row convention. Evaluation and
mean directions must be finite with Euclidean norm within 1.1e-5 of one; inputs
are not automatically normalized. Concentration must be finite and strictly
positive. kappa=0 is rejected; use uniform_direction for uniform sampling.
Native sampling uses separate 2D, 3D and higher-dimensional algorithms, with
unchanged iteration limits and numerical behavior. Large finite concentrations
can still encounter native numerical limitations; valid input does not certify
successful sampling over every representable parameter combination.

Fit requires at least one finite unit-vector observation. It searches for kappa
between 1e-8 and 1e9. Nonfinite data return status 1 and NaN outputs; nonunit data
return 2 and NaN outputs. Near-zero mean resultant returns 3 and NaN outputs.
An effectively aligned sample or a concentration outside the search bracket
can return 3 with a finite fitted direction and NaN concentration. Always check
status before using a fit. This preserves existing SciFort behavior rather than
silently extending the fit range.

```python
stream = api.rng(123)
uniform = api.uniform_direction.rvs_array(stream, n=3, n_samples=8)
mu = [0.6, 0.8, 0.0]
draws = api.vonmises_fisher.rvs_array(stream, mu, 4.0, n_samples=100)
assert draws.status == 0
fit = api.vonmises_fisher.fit(draws.outputs["samples"])
assert fit.status == 0
log_density = api.vonmises_fisher.logpdf(mu, mu, 4.0)
```

Use writable, aligned, Fortran-contiguous float64 output buffers of exact shape,
passed as `out={"sample": buffer}`, `out={"samples": buffer}`, or
`out={"mu": buffer}` for fitting. Outputs must not overlap inputs or state.
Input buffers must also be disjoint from each other. With NumPy arrays, use
`mu.copy()` as x when evaluating at mu. The fit concentration is returned as a
scalar in `outputs["kappa"]`. The RNG
must belong to the same API instance. Repeated single draws and split batches
match whole batches exactly for identical initial streams. SciFort does not
reproduce SciPy RNG sequences.

Generated C symbols use `scifort_uniform_direction_{rvs,rvs_array}_f64` and
`scifort_vonmises_fisher_{pdf,logpdf,entropy,fit,rvs,rvs_array}_f64`. Headers are
included by `scifort.h`. Dimensions precede native arguments: n, then n_samples
for batch sampling or n_obs for fit. Vectors/matrices use contiguous column-major
`double` buffers and state uses caller-owned `int64_t[6]`. Every pointer must be
valid and non-NULL even for empty arrays; capacity and nonoverlap are caller
responsibilities. Thin explicit-shape adapters do not validate pointers.

Adapter shape errors return 1, preserving outputs/state; native fit failures
follow the distinct output rules above. Invalid state returns 4, also preserving
buffers, even on empty calls. Scalar density/entropy
calls retain native NaN results with status 0 for numerical/parameter errors.
Uniform sampling returns native status 2 on numerical failure. Von Mises-Fisher
sampling returns 2 for invalid parameters, with zero output and unchanged state,
or 3 for numerical failure, exporting any consumed state. Empty von Mises-Fisher
batches skip parameter validation but still require n >= 2 and valid state.
On numerical failure, completed columns are retained. Uniform batches leave later
columns unspecified; von Mises-Fisher batches initially zero all columns, and a
failing draw can be partial. Check status before reading failed sample outputs.

See [uniform-direction shapes](../../docs/uniform_direction_shapes.md) and
[von Mises-Fisher shapes](../../docs/vonmises_fisher_shapes.md). Native comments
also document private helper lengths and matching-array requirements.
Focused commands from the repository root (CMD):

```bat
python -m unittest discover -s bindings/python/tests -p test_directional.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The focused test runs checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized
(`-O3`) shared libraries, a native/C agreement program, a C11 client and C++17
header checks. It covers all native sampling branches in dimensions 2, 3 and 5,
reference densities/entropy/fits, stream agreement, unit norms, moments, rejected
buffers, invalid parameters and empty batches.

Local validation on 2026-11-27 used Python 3.13.3, SciPy 1.15.3
and GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental) on Windows. All seven
focused tests passed in the final run (10.846 seconds with cached checked and
optimized libraries), including native/C clients and C++ header checks. The
pipeline checked all 148 artifacts. Native executable code is unchanged in both
modules; the full native `fpm test` suite was not rerun for this bounded interface
and documentation addition. No generator implementation was changed.

## Unitary group sampling and complex arrays

`api.unitary_group.rvs(state, *, n=1)` draws one Haar-distributed unitary matrix;
`rvs_array(state, *, n=1, n_samples=1)` draws a batch. Both return `ArrayResult`:
`outputs["sample"]` has shape `(n,n)` and `outputs["samples"]` has shape
`(n,n,n_samples)`, with native-endian NumPy `complex128` dtype and Fortran layout.
The batch axis is last. Output dimensions are explicit keywords and are not
inferred from a supplied buffer. n and n_samples must be nonnegative C integers.
Zero-dimensional square matrices and empty batches succeed without advancing
state, while serialized state is still validated. A one-dimensional sample is a
random complex phase of modulus one.

```python
stream = api.rng(123)
result = api.unitary_group.rvs_array(stream, n=3, n_samples=8)
assert result.status == 0
matrices = result.outputs["samples"]
q = matrices[:, :, 0]
# q.conj().T @ q is the identity matrix to floating-point accuracy.
```

To reuse storage, supply `out={"sample": buffer}` or `out={"samples": buffer}`.
The buffer must have the exact logical shape, native-endian complex128 dtype,
Fortran contiguity, alignment and write permission; it must not overlap state.
Float64, complex64, nonnative-endian, unaligned and C-layout buffers are rejected.
Repeated single draws and split batches match a whole batch and its final RNG
state exactly from the same initial stream. SciFort does not reproduce SciPy's
random sequences.

The C symbols `scifort_unitary_group_rvs_f64` and
`scifort_unitary_group_rvs_array_f64` use plain `double *` buffers containing
interleaved binary64 pairs: real part first, imaginary part second. Each complex
element occupies two doubles. The Fortran bind(c) declarations expose physical
shapes `(2,n,n)` and `(2,n,n,n_samples)`; native routines retain complex assumed-
shape `(n,n)` and `(n,n,n_samples)` arrays. In zero-based C indexing, element
`(i,j,k)` starts at double offset `2*(i+n*j+n*n*k)`. Headers are included by
`scifort.h` and work with both C11 and C++17. Use a double array of capacity
`2*n*n` or `2*n*n*n_samples`; calculate allocation sizes without integer overflow.

Every C pointer must be valid and non-NULL even for empty arrays. Buffers must
not overlap, and callers supply their true allocation capacity. State is a
writable caller-owned `int64_t[6]`. Dimensions precede state and output buffers.
The suffix f64 describes each real/imaginary component's precision.

The adapter allocates native complex workspace and copies successful output into
interleaved storage. This adds workspace and memory traffic to the native call.
Status 0 publishes the whole requested output. Status 1 denotes invalid extents,
4 invalid serialized state, and 2 native numerical failure. All nonzero statuses
preserve the caller's complex output buffer. A newly allocated Python output
therefore retains NaN real and imaginary parts on failure. Native numerical
failure still exports consumed RNG state; completed native batch slices are not
published when the batch fails. This complex-buffer publication rule differs
from the real orthogonal wrappers' partial-output behavior. It prevents reads of
unspecified native outputs after errors. Always check status before using output.

The same generator transport supports complex rank-one/two inputs and outputs,
plus rank-three inputs/outputs. Complex scalar arguments, complex intent(inout), higher
ranks and complex function results remain unsupported. Python accepts numeric
real or complex input arrays, copies them to native-endian complex128 Fortran
storage, and enforces disjoint input/output buffers. Native complex arrays never
cross the C boundary as compiler descriptors or C++ objects.

See [unitary shape contracts](../../docs/unitary_group_shapes.md). Shared Haar
helpers and the real determinant now document their square-matrix shapes and
empty-matrix behavior in `src/stats/random_matrix_helpers.f90`. Native numerical
code is unchanged. Focused and shared-runtime validation commands (CMD):

```bat
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The independent complex fixture tests nonzero real/imaginary input transport,
conjugation, rank-three output order, native error preservation, empty arrays and
real-to-complex conversion through checked/optimized C, C++ and Python clients.
Unitary integration tests additionally check native values and final RNG state,
unitarity, determinant modulus, Haar moments and invalid buffer/state handling.

Local validation on 2026-11-27 used Python 3.13.3, SciPy 1.15.3 and GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental) on Windows. All 96 generator
tests passed in 442.319 seconds; all 137 binding tests passed in 481.518 seconds,
including the five unitary tests, checked/optimized native clients and executing
C11/C++17 clients. The final complex shape-documentation fixture also passed
all three focused tests. The pipeline checked all 152 generated artifacts.
The full binding suite was used because the shared Python array runtime changed.
Native numerical code in unitary_group and random_matrix_helpers is unchanged;
the full native `fpm test` suite was not rerun.

## Normal-inverse-gamma paired methods

`api.normal_inverse_gamma` exposes all six native public methods. `pdf(x, s2,
mu=0, lmbda=1, a=1, b=1)` and `logpdf` return scalar values. These first density
adapters accept scalar inputs; NumPy broadcasting/bulk density evaluation is
not yet provided. The native elemental Fortran API is unchanged.

`mean(mu=0, lmbda=1, a=1, b=1)` returns an `ArrayResult` with `mean_x` and
`mean_s2`; `var` returns `var_x` and `var_s2`. Both means are NaN when `a <= 1`,
matching the current native paired-moment convention. The normal-component
variance needs `a > 1`; the variance-component variance needs `a > 2`. Invalid
parameters yield native NaNs with call-level status 0. All parameters must be
finite, with positive `lmbda`, `a` and `b`.

```python
stream = api.rng(123)
means = api.normal_inverse_gamma.mean(mu=2, lmbda=3, a=4, b=2)
assert means.status == 0
assert means.outputs['mean_x'] == 2
single = api.normal_inverse_gamma.rvs(stream, a=4)
paired = api.normal_inverse_gamma.rvs_array(stream, a=4, n_samples=8)
assert paired.status == 0
assert paired.outputs['x'].shape == paired.outputs['s2'].shape == (8,)
```

Both samplers return paired `x` and `s2` outputs. The batch method defaults to
one sample and accepts caller-owned `out={'x': x_buffer, 's2': s2_buffer}`;
outputs must be writable, aligned, native float64, contiguous, disjoint and of
the requested length. Batch order and final RNG state exactly match repeated
native scalar draws. Invalid sampling parameters produce NaNs without consuming
state. Empty batches do not evaluate numerical parameters or consume state.

C symbols use the prefix `scifort_normal_inverse_gamma_` and suffix `_f64` for
`pdf`, `logpdf`, `mean`, `var`, `rvs` and `rvs_array`. All optional numerical
parameters are required at the C boundary. Scalar outputs and status use valid,
non-NULL caller-owned pointers; batch buffers are required even for zero length.
Negative batch lengths return status 1 without changing outputs/state. Invalid
serialized RNG state returns status 4 without native execution, including empty
batches. Numerical errors retain native values with call-level status 0.
See [the generated header](../../include/scifort_generated_normal_inverse_gamma.h)
and [native shape contracts](../../docs/normal_inverse_gamma_shapes.md).

Validation commands for this interface change (CMD):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_outputs.py -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The binding suite builds with GNU Fortran in checked mode (`-O0 -g -fcheck=all
-fbacktrace`) and optimized mode (`-O3`), with `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC` in both. The paired-method tests compile
native Fortran clients against each library and execute C11/C++17 clients when
those compilers are available. The full numerical `fpm test` suite is not needed
for this interface-only change; the native numerical implementation is unchanged.

Local validation on 2026-11-27 used Python 3.13.3, SciPy 1.15.3 and GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental) on Windows. All 142 binding tests
passed, including the five paired-method tests and checked/optimized native,
C11 and C++17 clients. The 96 existing generator tests passed; both new scalar
tests passed after a focused rerun correcting a test assertion's C parameter
spelling. The pipeline checked all 156 artifacts. The README example, new local
links, source ASCII/line limits and diff whitespace checks passed.

## Owned Gaussian KDE estimators

`api.gaussian_kde(dataset, bw_method=None, weights=None)` creates an estimator
with its own copied data and covariance caches. Dataset shape is `(n,)` for
univariate observations or `(d,n)` with observations by column. Require `n >= 2`,
`1 <= d <= n`, finite data and positive-definite weighted covariance. Optional
weights have shape `(n,)`, are finite/nonnegative and have a positive finite sum.
Bandwidth is `None`/`'scott'`, `'silverman'`, or a positive finite scalar factor.
Callable bandwidth rules are not supported in this first wrapper.

```python
with api.gaussian_kde([-2., -.5, .25, 1.5, 3.], bw_method='silverman') as kde:
    density = kde.pdf([-1., 0., 2.])
    log_density = kde.logpdf([-1., 0., 2.])
    assert density.shape == log_density.shape == (3,)
    assert kde.d == 1 and kde.n == 5
```

`evaluate` and calling the estimator are aliases of `pdf`. Multivariate points
use `(d,m)`; a vector of length `d` represents one multivariate point. Univariate
vectors represent batches; a scalar represents one univariate point. Results
always have shape `(m,)`. Empty batches are supported. `logpdf` calls the native
log-domain implementation directly and remains useful when PDF underflows.
Both methods accept `out=` with a writable, aligned, native float64 contiguous
vector of the requested length, disjoint from input storage. Input arrays may
be strided or C-order and are converted for Fortran when needed.

Read `d`, `n`, `neff` and `factor`, or call `scotts_factor()` and
`silverman_factor()` for bandwidth information. Integration, resampling and independently owned marginals are also available
as described below. Covariance access and bandwidth updates are also supported.
Callable bandwidths remain unsupported. Native numerical algorithms and signatures are unchanged.

Use a `with` block or call `close()` explicitly. Close is idempotent. Finalization
also releases native storage, but its timing is not guaranteed. Closed estimators
reject evaluation, information access and re-entry. Ownership cannot be copied
or pickled. The object retains its library, so it can outlive the original
`Scifort` facade. Per-handle locks prevent close from racing a native call.
Failed construction releases partially initialized native storage. Numerical or
parameter failures raise `ValueError` with the native status; Python shape/type
validation occurs before C entry where possible.

The core C entry points are `scifort_gaussian_kde_create_f64`,
`scifort_gaussian_kde_destroy_f64`, `scifort_gaussian_kde_pdf_f64`,
`scifort_gaussian_kde_logpdf_f64` and `scifort_gaussian_kde_info_f64`.
Creation takes column-major data, weights and bandwidth mode 0 Scott, 1 Silverman
or 2 constant; the factor is ignored for modes 0/1. Pass unit weights for the
unweighted case. Initialize a fresh `void *` slot to NULL, pass its address, and
release the returned owning handle exactly once with destroy. Destroy accepts
a null slot and clears a live slot. Never overwrite a live owning slot with
another create call, free the pointer yourself, or pass copied/dangling/foreign
handles. C callers must synchronize destruction against all object calls and
keep the library loaded. The ABI does not validate arbitrary nonnull addresses.

All scalar output pointers and array buffers must be valid, non-NULL and
disjoint, including buffers for empty arrays. C extent guards preserve outputs
on rejection. After native entry, failed creation returns NULL, failed evaluation
fills its output with NaNs, and failed info returns zero dimensions and NaNs.
Status codes are 0 success, 1 invalid shape/nonfinite point, 2 invalid parameter,
3 singular covariance, 4 linear-algebra/integration failure, 5 null handle,
6 failure to allocate the outer object, and 7 invalid serialized RNG state for
box integration/resampling. Native internal array allocations retain their
existing runtime allocation behavior. A bad extent rejected before native entry
leaves even the handle slot unchanged; initialize it to NULL before creation.

The generated low-level `api.kde_bridge` methods return `ArrayResult` and an
owned handle; the estimator facade manages those details. Reviewed flat bridges
are used for type-bound dispatch; the generator does not infer general derived
objects automatically. See [the C header](../../include/scifort_generated_gaussian_kde.h),
[native shape contracts](../../docs/gaussian_kde_shapes.md) and
[generated bridge contracts](../../docs/gaussian_kde_bridge_shapes.md).

Validation commands (CMD):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The full generator and binding suites cover the shared handle/runtime changes.
Binding checks use GNU Fortran with `-O0 -g -fcheck=all -fbacktrace` and `-O3`,
both with `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
KDE-specific tests execute native agreement and the existing native KDE suite,
and compile/run C11/C++17 clients. Native numerical code is unchanged, so the
full native `fpm test` suite is not rerun for this interface change.

Local validation on 2026-11-27 used Python 3.13.3, SciPy 1.15.3
and GNU Fortran 17.0.0 20260510 (experimental) on Windows. All 100 generator
tests passed in 495.384 seconds, including the independent opaque-object C/C++/
Python fixture; all 148 binding tests passed in 460.477 seconds. These include
all six KDE tests, checked/optimized native KDE agreement and the original native
KDE regressions, plus executing C11/C++17 clients. The pipeline checked all 160
artifacts. The README example, new local documentation links, changed-source
ASCII/Fortran line limits and diff whitespace checks also passed.

## KDE integration, resampling and marginalization

The owned estimator also exposes these methods:

| Python method | Inputs and behavior |
| --- | --- |
| `integrate_gaussian(mean, cov)` | Mean `(d,)`, covariance `(d,d)`; scalar inputs accepted in one dimension. Finite arrays; sum of cov and kernel covariance must be positive definite. |
| `integrate_box_1d(low, high)` | Univariate scalar limits; infinities allowed. Reversing limits changes the sign. |
| `integrate_box(low, high, *, state, maxpts=0)` | Matching bound vectors `(d,)`; scalar bounds accepted for a univariate KDE. Explicit SciFort RNG state is required; zero selects the native QMC budget, a positive value sets approximate points per Gaussian component. |
| `integrate_kde(other)` | Product integral of equal-dimensional KDEs from the same library instance; the same estimator can be passed twice. |
| `resample(state, size=None, *, out=None)` | Draw `(d,size)` samples by column. Default count is `int(neff)`; explicit count may be zero. A caller buffer must be native float64, aligned, writable, Fortran contiguous and disjoint from input/state storage. |
| `marginal(dimensions)` | Return a new owned estimator for a nonempty integer vector (or scalar) of distinct zero-based coordinates; negative indices count from the end. Coordinate order is preserved. |

```python
stream = api.rng(123)
with api.gaussian_kde([[-2., -.5, .25, 1.5, 3., .8],
                       [.5, 2., -1., .2, 2.8, -.4]]) as kde:
    overlap = kde.integrate_kde(kde)
    probability = kde.integrate_box([-1., -1.], [2., 2.], state=stream, maxpts=4000)
    samples = kde.resample(stream, 8)
    child = kde.marginal([-1])
with child:
    # The child owns copied storage and remains valid after its parent closes.
    density = child.pdf([0., 1.])
    assert samples.shape == (2, 8) and density.shape == (2,)
```

Marginals retain the parent's normalized weights and current bandwidth factor;
they do not automatically substitute the lower-dimensional Scott factor.
Closing the parent or child leaves the other estimator usable. Marginals support
all the same estimator methods, including further marginalization and cleanup.
Invalid/duplicate coordinates are rejected before native construction where
possible. Python normalizes negative/zero-based indices before the C call.

The explicit native-state parameter and resampling `out` buffer are **SciFort
extensions** of the Python interface.

Resampling consumes `d+1` native uniforms per sample: mixture selection first,
then one normal-quantile uniform per coordinate. Split batches match a single
batch exactly, including final RNG state. Empty batches validate the handle,
dimensions and serialized state, then leave the stream unchanged. SciPy's RNG
algorithm and draw order differ; bitwise SciPy sample equality is not claimed.

Box integration retains all randomized shifts consumed across Gaussian mixture
components, including shifts consumed before a numerical failure. One-dimensional
integration is analytic and leaves a valid stream unchanged. Box limits may be
infinite; each reversed coordinate changes the sign. `maxpts=0` omits the native
budget argument; negative budgets return status 2 without consuming state. The
budget is approximate and does not constitute an accuracy guarantee. Python
bound vectors may overlap (including the same array for both limits); the facade
copies overlapping bounds before applying the C buffer contract. Native
univariate interval integration retains a NaN result with status 0 for NaN
limits; multivariate box integration reports nonfinite computed probabilities
as an integration failure instead.

The new C symbols share the prefix `scifort_gaussian_kde_` and suffix `_f64`:
`integrate_gaussian`, `integrate_box_1d`, `integrate_box`, `integrate_kde`,
`resample` and `marginal`. C marginal coordinates are **one-based**, matching the
native Fortran API. Pass a fresh NULL-initialized output slot for the owning
marginal and destroy it independently; never overwrite a live owning slot.
Two borrowed inputs to `integrate_kde` may be the same handle. Python orders and
deduplicates multiple handle locks; calls in opposite handle order cannot create
a facade lock-order inversion.

Box integration and resampling require valid caller-owned `int64_t[6]` RNG
components. Invalid serialized state returns status 7 before native entry and
preserves caller outputs/state, including empty sampling calls. Negative or
otherwise invalid C extents return status 1 before native entry and preserve
outputs. Native-entry failures return NaN scalar/sample outputs or a NULL marginal
slot; consumed RNG state is exported even when integration fails. Calls require
valid non-NULL output pointers and buffers, including empty arrays. C callers
must synchronize both object lifetime and shared RNG streams across threads.
The existing handle and buffer contracts continue to apply.

Focused validation commands (CMD):

```bat
python -m unittest discover -s bindings/python/tests -p test_gaussian_kde*.py -v
python -m unittest discover -s bindings/python/tests -p test_gaussian_kde_methods.py -k box_qmc -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_opaque_handles.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_state_codecs.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

These checks cover the changed KDE facade/bridge, native KDE regression tests,
two-handle ownership and explicit state transport. Native numerical algorithms,
the shared generator implementation and Python runtime are unchanged; unrelated
module tests and the full `fpm test` suite are not rerun. The KDE tests build with
GNU Fortran in checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`)
modes, plus `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`,
and execute native Fortran, C11 and C++17 clients.

Local validation on 2026-11-27 used Python 3.13.3, SciPy 1.15.3
and GNU Fortran 17.0.0 20260510 (experimental) on Windows. The initial 14-test
KDE run passed 13 checks and exposed overlapping box-bound input rejection. After
the facade copied overlapping bounds, the affected box test passed in a focused
rerun, including checked/optimized execution and its remaining invalid-input
cases. Both independent handle tests and all six state-codec tests passed.
Native/C/RNG agreement, original KDE regressions, executing C11/C++17 clients,
SciPy integral/marginal references and resampling moments are covered. All 160
generated artifacts matched. The new README example, local links, source ASCII/
Fortran line limits and diff whitespace checks passed.

## KDE covariance and bandwidth updates

`kde.covariance` and `kde.inv_cov` return independent float64 `(d,d)` arrays.
`kde.get_covariance(out=buffer)` and `kde.get_inv_cov(out=buffer)` reuse a writable,
aligned, Fortran-contiguous float64 buffer of that shape. These arrays never
expose native storage. The inverse is solved from the cached Cholesky factor.

`kde.set_bandwidth('scott')`, `kde.set_bandwidth('silverman')` and
`kde.set_bandwidth(0.5)` update the estimator and refresh cached Python bandwidth
information while holding its handle lock. `None` retains the current rule and
factor. Callable bandwidths are unsupported. Parent and marginal bandwidths are
independent, including after the parent closes.

The C functions `scifort_gaussian_kde_covariance_f64` and
`scifort_gaussian_kde_inv_cov_f64` take `d`, a live handle, caller-owned
column-major `(d,d)` output and status. A positive but mismatched dimension returns
status 1 and fills the supplied matrix with NaNs. A nonpositive C dimension fails
before native entry and leaves the output unchanged. Null handles return status 5
and NaN matrices; inverse solve/nonfinite-result errors return status 4.

`scifort_gaussian_kde_set_bandwidth_f64` takes a handle, mode (0 Scott, 1 Silverman,
2 constant), factor and status. The factor is ignored for modes 0/1. Invalid mode
or nonpositive/nonfinite constant returns status 2. The bridge updates a temporary
native copy and commits only if covariance and Cholesky caches are finite with
positive diagonals; overflow/underflow rejection returns status 4. Every failed
update preserves the estimator. This representability guard is a **SciFort
extension** to the wrapper contract; the native Fortran setter is unchanged.
Temporary updates currently copy the estimator's data, costing O(d*n) storage.
Finite caches do not guarantee accurate evaluation for every extreme scale.

Focused validation command (checked and optimized libraries):

```bat
python -m unittest discover -s bindings/python/tests -p test_gaussian_kde*.py -v
```

Validation on 2026-11-27: all 16 focused KDE tests passed with GNU Fortran/GCC/G++
17.0.0 20260510 (experimental), Python 3.13.3 and SciPy 1.15.3. Both checked
(`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries passed, including
native regression/agreement programs and C11/C++17 clients. Shared generator and
runtime implementations and native numerical algorithms were unchanged; the
unrelated full numerical suite was not rerun. Other compilers/platforms and the
full range of extreme covariance conditioning were not newly validated.

The unified regeneration check also passed for all 160 pipeline artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

## Empirical CDF and Kaplan-Meier objects

`api.ecdf(sample, right=None)` copies finite, one-dimensional event observations
and optional finite right-censoring times into independent `.cdf` and `.sf`
objects. The input lengths are independent. Ties, an empty event vector, an
all-censored sample and a completely empty sample are supported. This Python
signature uses separate vectors rather than accepting SciPy's `CensoredData`.
Left and interval censoring are not supported by ECDF/Kaplan-Meier construction.

```python
with api.ecdf([1., 2., 2., 4.], right=[2., 5.]) as result:
    probabilities = result.cdf.evaluate([0., 1., 2., 4., 6.])
    quantiles, at_knots = result.cdf.get_values()
    with result.sf.confidence_interval(.9, method='log-log') as interval:
        lower = interval.low.probabilities
        upper = interval.high.probabilities
```

`evaluate` (also callable) accepts a scalar or vector. Scalars return floats;
vectors return float64 vectors, including empty results. A writable, aligned,
contiguous float64 `out=` vector can be supplied, of length one for a scalar.
Evaluation is right-continuous. Native behavior is preserved: NaN and positive
infinity map to CDF 1/SF 0; negative infinity maps to CDF 0/SF 1. For an empty
estimate, finite points map to CDF 0/SF 1. In a right-censored sample the final
finite knot need not have CDF 1; positive infinity still uses the native endpoint.

`.quantiles` and `.probabilities` return independent copies. `get_values` returns
both and accepts `out={'quantiles': q, 'probabilities': p}` for separate writable
float64 vectors of the exact knot count. Changing a returned vector cannot
change the estimate. Strided evaluation inputs are copied as needed; output
buffers must be contiguous and disjoint from inputs and each other.

`confidence_interval(confidence_level=.95, method='linear')` supports linear
Greenwood and `'log-log'` exponential Greenwood intervals, including confidence
levels 0 and 1. Returned `.low` and `.high` are independent EDF owners. Undefined
native confidence bounds are NaN with success status, matching the underlying
Greenwood formulas; they are not replaced by fabricated limits. Bounds do not
carry variance data and reject nested confidence intervals.

Use a context manager or explicit `close()` for each result pair or individual
function. Closing a pair closes its two functions; closing one function leaves
its partner usable. A confidence bound survives closing its source. Retaining
an individual function after its pair is garbage-collected keeps that function
alive. Function owners retain their library and cannot be copied or pickled.
Python's existing per-handle locks serialize calls and close operations.

The reviewed [C header](../../include/scifort_generated_ecdf.h) exposes six stable
functions: create, destroy, info, evaluate, values and interval. Owning output
slots must be fresh; do not overwrite a live handle. Query `info` for the exact
knot count before allocating retrieval buffers. Every array pointer, including
an empty buffer, must be valid and disjoint; scalar output pointers are non-null.
Null handle destruction succeeds; any other null-handle operation returns 5.
Invalid nonnegative retrieval lengths return 1 with NaN buffers. Negative C
extents fail before native entry and preserve outputs. Creation validates finite
samples before entering native code, returning status 2 and null owners on
failure. Interval mode is 0 linear or 1 log-log; invalid mode/level or a bound
without variance data returns 2 and null owners. Outer object allocation failures
return 6; native allocatable components retain their existing allocation behavior.

Native algorithms/signatures are unchanged. Shape relationships are documented
for public and private procedures in [ecdf_shapes.md](../../docs/ecdf_shapes.md)
and the [generated bridge contracts](../../docs/ecdf_bridge_shapes.md).

Focused test commands:

```bat
python -m unittest discover -s bindings/python/tests -p test_ecdf.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The native empirical-distribution module now imports its confidence-interval
result type from a lightweight module. Existing contingency/statistics import
paths re-export that same type. The binding build no longer pulls in the previous
contingency, hypothesis and high-rank descriptive dependency chain solely for
this type. With the logrank adapters included, its generated source closure was
101 files, down from 143. The censored-likelihood adapters add 11 source files,
bringing the current closure to 112. Fortran consumers must rebuild their module files.

Validation on 2026-11-27: all six ECDF tests passed against checked
(`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries, using GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3 and SciPy 1.15.3.
They cover ordinary/tied/right-censored/empty samples, endpoints and NaNs,
Greenwood intervals, invalid inputs, ownership, C/C++ clients and native/C
agreement. Generator implementation tests from the preceding ECDF changeset
passed (101 tests); this changeset does not modify the generator implementation.
Current logrank and full native validation are recorded below.

## Logrank survival comparisons

```python
result = api.logrank([1., 2., 2.], [2., 3., 4., 6.],
                     x_right=[2., 5.], y_right=[4.], alternative='less')
statistic, pvalue = result
```

`api.logrank(x, y, *, x_right=None, y_right=None, alternative='two-sided')`
returns an immutable `LogrankResult` with `.statistic` and `.pvalue`. Event and
right-censoring inputs are finite one-dimensional real vectors; all four lengths
are independent. Omitting either censor vector means no censoring in that group.
Python converts strided inputs as needed and copies overlapping read-only arrays,
including comparisons of a sample with itself. This signature uses separate
vectors rather than SciPy's `CensoredData` objects. Left/interval censoring is
unsupported.

The signed standard-normal statistic is positive for excess observed deaths in
X relative to the pooled expected count. `'less'` returns its normal CDF,
`'greater'` its normal SF, and `'two-sided'` doubles the SF of its absolute value,
capped at one. Swapping groups reverses the sign and interchanges one-sided
alternatives. Tied censoring and event times use the native risk-set convention.
Empty groups, all-censored samples and other zero-variance cases return NaNs with
successful completion, matching native behavior. Invalid/nonfinite inputs raise
`ValueError` instead of entering native error-stop paths.

The generated [C header](../../include/scifort_generated_logrank.h) exposes
`scifort_logrank_f64(nx, rx, ny, ry, x, x_right, y, y_right, alternative,
statistic, pvalue, status)`. Counts are independent nonnegative C ints; alternative
is 0 two-sided, 1 less or 2 greater. Input buffers must be valid and disjoint,
including valid addresses for zero lengths; scalar outputs must be valid,
non-null and disjoint. Negative extents return status 1 without changing outputs.
Native count overflow returns 1 with NaNs; invalid alternatives/nonfinite times
return 2 with NaNs; zero-variance results return 0 with NaNs. No descriptors,
characters, Fortran logicals or derived types cross the ABI. The low-level
`api.survival.logrank(x, x_right, y, y_right, alternative=0)` returns an `ArrayResult`
with status and both scalar outputs. No generator/runtime extension was required.

See [shape and shared-type contracts](../../docs/logrank_shapes.md). The existing
public Fortran import paths for `confidence_interval` remain available; a new
native regression checks type identity across those paths and both interval
producers. Full native tests are required for this shared dependency move.

Validation commands:

```bat
fpm test
python -m unittest discover -s bindings/python/tests -p test_logrank.py -v
python -m unittest discover -s bindings/python/tests -p test_ecdf.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Validation on 2026-11-27: all seven logrank tests passed against checked and
optimized libraries with the compiler and Python versions listed above. Coverage
includes SciPy references, independent lengths, ties, group swaps, extreme tails,
empty/all-censored samples, aliases, raw C errors, C11/C++17 clients and native/C
agreement. The Python example ran successfully against the checked library.
The unified pipeline consistency check passed for all 168 artifacts.
The full `fpm test` run also passed (exit code 0), using fpm 0.12.0 alpha
and the same GNU Fortran compiler. It rebuilt the shared-type dependents and
validated existing import paths, both interval producers, native logrank and
native/C agreement. Existing array-temporary runtime warnings appeared without
test failures. Other compilers and platforms were not newly validated.

## Censored likelihoods

```python
value = api.censored.normal_loglikelihood(
    [0.5, 1.2, 2.5], left=[0.3], right=[3.5],
    interval=[[1.1, 1.4], [4.0, 4.4]], loc=0.4, scale=1.3)
nll = api.censored.weibull_nnlf([1.0, 2.0], c=1.7, right=[3.0], scale=2.3)
lognormal_nll = api.censored.lognormal_nnlf([1.0, 2.0], s=0.8, right=[3.0])
gamma_value = api.censored.gamma_loglikelihood([1.0, 2.0], a=2.5, scale=1.3)
beta_value = api.censored.beta_loglikelihood(
    [0.2, 0.6], a=0.4, b=0.6, interval=[[0.3, 0.5]])
logistic_value = api.censored.logistic_loglikelihood(
    [-0.5, 0.2], left=[-1.0], right=[1.5])
rayleigh_nll = api.censored.rayleigh_nnlf([0.5, 1.2], interval=[[1.4, 1.8]])
halfnormal_nll = api.censored.halfnorm_nnlf([0.2, 0.5], right=[0.8])
compact_value = api.censored.cosine_loglikelihood(
    [-0.2, 0.1], interval=[[-0.1, 0.3]], scale=0.7)
wald_value = api.censored.wald_loglikelihood([0.5, 1.0], left=[0.2])
inverse_gaussian_nll = api.censored.invgauss_nnlf([0.5, 1.0], mu_shape=1.5)
generalized_normal_value = api.censored.gennorm_loglikelihood([-0.2, 0.4], beta=1.5)
truncated_exponential_value = api.censored.truncexpon_loglikelihood(
    [0.2, 0.6], b=1.5, interval=[[0.4, 0.5]])
```

All 109 families listed in the [censored contract](../../docs/censored_shapes.md)
expose `*_loglikelihood` and
`*_nnlf` under `api.censored`, returning scalar floats. Independent input groups
are copied into a local native `censored_data` object; no handles require cleanup.
Omitted groups are empty. Location defaults to zero and scale to one; Weibull
requires keyword `c`; lognormal requires `s`, gamma requires `a`, and beta
requires `a,b`. Scale must be finite and positive; location is finite. Shape domains depend
on the family, including signed, zero, integer-valued and bounded shapes. Beta preserves the native finite-upper-support restriction.
Lognormal scale is `exp(mean(log(x-loc)))` and `s` is its log standard deviation;
gamma scale is its inverse rate and beta scale is its support width. The four
location-scale additions need no shape keywords: Laplace scale is its mean
absolute deviation, Cauchy scale its half width at half maximum, and Rayleigh uses
cumulative hazard `0.5*((x-loc)/scale)**2` on `x >= loc`.
The interface now covers 109 censored families (218 methods). The preceding
26-family batch adds one required positive shape keyword per family: `a`, `b`,
`c`, `beta`, `kappa` or `mu_shape`, as listed in the censored contract. The native
`mu_shape` name corresponds to SciPy's inverse-Gaussian `mu`.

The additional 25 one-shape families and their keyword names are listed in the
[one-shape contract](../../docs/censored_shapes.md#remaining-one-shape-batch-limits).
For example, `api.censored.t_loglikelihood([0.2], df=5.0)` and
`api.censored.nakagami_nnlf([0.5], nu=1.5)` use the same censoring keywords.
Nakagami's flat bridge calls the shape `nu_shape`, separating it from count `nu`.
Censored `vonmises` is a SciFort extension using the fixed `[-pi,pi]` branch,
with the same behavior as `vonmises_line`. No periodic wrapping is performed.

The remaining 29 multi-shape families complete log-likelihood and NNLF interfaces
for all currently implemented native censored families. Their required shape
keywords, coupled constraints and specialist numerical domains are listed in the
[multi-shape contract](../../docs/censored_shapes.md#multi-shape-batch-limits).
For example:

```python
noncentral_value = api.censored.ncx2_loglikelihood([0.5, 1.0], df=3.0, nc=1.0)
truncated_nll = api.censored.truncnorm_nnlf([0.2], a=-1.0, b=2.0)
```

Stable uses the S1 parameterization. Studentized range accepts `df>=1e5`,
including infinity, as the existing asymptotic limit. Negative truncated-Pareto
power is a SciFort extension. These interfaces cover likelihood evaluation;
native fit methods and broader numerical domains are separate work.

Native empty-data checks preserve bounded-support and representability limits,
including generalized-normal reciprocal powers and truncated-support widths.
Erlang accepts positive noninteger shapes as in the native API. Scalar shapes
are not broadcast. Existing numerical limitations are retained; see the
[positive-shape limits](../../docs/censored_shapes.md#positive-shape-batch-limits).

`interval` has shape `(n_interval,2)`. Equal finite endpoints mean an exact
observation; one infinite endpoint means one-sided censoring. Reversed endpoints,
NaNs, two infinite endpoints and nonfinite exact/left/right observations are
invalid. Empty data gives zero with valid parameters. Impossible observations
retain native infinite likelihoods; valid indeterminate sums retain NaNs.
Invalid calls raise `ValueError`, while invalid numeric types may raise `TypeError`.
Strided, read-only and overlapping inputs are accepted without modification.

The generated C interface takes independent counts and five vectors, with
separate equal-length lower/upper interval endpoints. It returns scalar `value`
and integer `status`. The low-level Python `api.censored_bridge` group exposes
that layout and returns an `ArrayResult`. See the complete
[shape, buffer and error contracts](../../docs/censored_shapes.md),
[generated contracts](../../docs/censored_bridge_shapes.md), and
[C header](../../include/scifort_generated_censored.h).

Focused validation commands (CMD):

```bat
python -m unittest discover -s bindings/python/tests -p "test_censored*.py" -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Validation on 2026-11-28: all 55 censored-interface tests and ten general binding
tests passed with checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`)
libraries. Both builds additionally use
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, SciPy 1.15.3
and NumPy 2.2.6 were used. Five native/C regression programs cover all 218 methods.
C11/C++17 clients exercised all 58 new symbols in both profiles, alongside the
existing clients.

The parameterized checks cover all 109 families, including mixed censoring,
independent group lengths, aliases, empty/equal/infinite intervals, endpoints,
invalid data and shapes, representability limits, narrow and extreme intervals,
and related-distribution identities. The final batch checks coupled shape
constraints, S1 stable and asymptotic studentized-range conventions, and the
negative-power truncated-Pareto extension against an independent power-density
calculation. The two new README examples returned finite checked-library results.

Native numerical statements/signatures, 160 existing adapter policies/bodies,
and the 112-file dependency graph are unchanged. Existing generated C wrapper
behavior is unchanged after resolving internal generated alias renumbering.
All 172 generated artifacts passed the consistency check. ASCII, source line
lengths, file encodings, local links and whitespace were checked. The full
numerical suite was not rerun for these isolated additive interfaces; other
compilers/platforms were not newly validated.


## Bounded distribution fitting

`api.fit.<family>` fits ordinary observations and
`api.fit.<family>_censored` fits exact, left/right and interval-censored groups.
All 109 native continuous families have both methods (218 C/Python entry points). See the
[family/parameter-order table and contracts](../../docs/fit_shapes.md),
[generated shape contracts](../../docs/fit_bridge_shapes.md), and
[C header](../../include/scifort_generated_fit.h).

```python
ordinary = api.fit.normal([0.2, 0.4, 0.7, 0.9],
                          lower=[-1.0, 0.01], upper=[2.0, 2.0])
censored = api.fit.exponential_censored([0.2, 0.4, 0.7], right=[1.0],
                                        lower=[0.0, 0.01], upper=[0.0, 3.0])
print(ordinary.params, ordinary.success, censored.status)
```

The expanded set includes Student t and Pareto fits. Here the first bound pair
fixes the shape parameter; Pareto also has a fixed location:

```python
t_fit = api.fit.t([-1.0, -0.4, 0.2, 0.6, 1.1],
                  lower=[5.0, -2.0, 0.1], upper=[5.0, 2.0, 3.0])
pareto_fit = api.fit.pareto_censored([0.2, 0.4, 0.7], right=[0.8],
                                    lower=[2.0, -1.0, 0.1], upper=[2.0, -1.0, 0.8])
```

Five-parameter fits use the same vector interface. For example, this fixes
three generalized-exponential shapes and location while fitting scale:

```python
genexpon_fit = api.fit.genexpon_censored(
    [0.2, 0.4, 0.7], left=[0.1], right=[0.8], interval=[[0.3, 0.5]],
    lower=[1.0, 2.0, 1.0, 0.0, 0.8], upper=[1.0, 2.0, 1.0, 0.0, 1.2])
```

`truncweibull_min` also has five parameters, ordered `c,a,b,loc,scale`.
See the [coupled shape constraints](../../docs/fit_shapes.md#coupled-shape-parameters)
when choosing bounds for truncated, trapezoidal and related distributions.

Six-parameter fits and integer-valued sample sizes use the same interface:

```python
gausshyper_fit = api.fit.gausshyper_censored(
    [0.2, 0.4, 0.7], left=[0.1], right=[0.8], interval=[[0.3, 0.5]],
    lower=[2.0, 3.0, 0.5, 0.4, 0.0, 0.8],
    upper=[2.0, 3.0, 0.5, 0.4, 0.0, 1.2])
irwinhall_fit = api.fit.irwinhall(
    [0.2, 0.4, 0.7], lower=[2.1, 0.0, 1.0], upper=[4.9, 0.0, 1.0])
```

The second call searches integer sample sizes 3 and 4. The native optimizer
projects bounds inward and rounds guesses; a box containing no integer raises
`ValueError`. See [specialist contracts](../../docs/fit_shapes.md#specialist-fitting-contracts)
for S1 stable parameters, supported numerical domains and censored von Mises
branch semantics. Censored `vonmises` fitting is a **SciFort extension**.

Bounds and optional `guess` use canonical native parameter order, ending in
`loc,scale` for continuous families. Equal bounds fix a parameter. `max_iter` defaults to 1000 and
`tolerance` to `sqrt(epsilon(binary64))`. The native optimizer is unchanged;
SciPy optimizer behavior is not promised. Censored lognormal/Gibrat/gamma require fixed
location; censored beta requires fixed location and width and rejects exact
endpoint observations. These existing native restrictions remain in force.

`FitResult` exposes independent writable `params`, `nllf`, `iterations`,
`evaluations`, native integer `status`, and Boolean `success`. Invalid calls raise
`ValueError` (numeric type errors may raise `TypeError`). An iteration limit or
no finite objective returns an unsuccessful result with native diagnostics.
All fits require a nonempty finite sample; censored intervals may have one
infinite endpoint. Inputs may be strided, read-only or aliased and are unchanged.

The low-level `api.fit_bridge` group takes separate vector groups and explicit
parameter vectors, including an ignored placeholder `guess` when `has_guess=0`.
Its adapter `status` is distinct from `outputs['fit_status']`. It supports
`out={'params': buffer}` for caller-owned parameter storage. No native derived
object or logical value crosses the C ABI, and no cleanup handles are needed.

Focused checks (CMD):

```bat
python -m unittest discover -s bindings/python/tests -p test_fitting.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
python -m unittest discover -s bindings/python/tests -p test_censored.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Validation on 2026-11-28: seven fitting tests, ten general binding tests and seven
censored-likelihood regression tests passed (24 test methods). The fitting tests
exercise checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries,
with `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, SciPy 1.15.3
and NumPy 2.2.6 were used.

The native/C regression program compares all 40 entry points with absent/present
guesses and iteration-limited fits in both profiles. C11 and C++17 clients also
exercise all 40 symbols. Python checks cover fixed-parameter SciPy references,
analytic ordinary/censored optima, invalid inputs, native restrictions, aliases,
caller-owned outputs and raw C dimension guards. Both README examples converged
with the checked library.

The Python build source closure now includes 230 files because the fitting module
uses the full native likelihood module. All 176 pipeline artifacts passed the
consistency check. Native numerical statements and signatures are unchanged;
only their shape comments were edited. Source encodings, ASCII, line lengths,
local links and whitespace were checked. The full numerical suite was not rerun
for this additive interface batch; other compilers/platforms were not newly
validated.

### Thirty-family fitting extension validation (2026-11-29)

Seven fitting tests, ten general binding tests and seven censored-likelihood
regression tests passed (24 test methods), using the focused commands above.
The fitting tests now cover all 100 entry points in checked
(`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries. Both builds
also use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, SciPy 1.15.3
and NumPy 2.2.6 were used.

Fixed-parameter densities and mixed-censoring objectives are checked against
independent SciPy references for all fifty families, with finite reference
objectives required. The anglit fixture uses scale 2 so the censoring limits
lie inside its support. Native/C comparisons cover all 100 entry points with
absent/present guesses and iteration-limited fits; C11/C++17 clients exercise
all 100 symbols in both profiles. Array/count errors, ignored guesses, aliases,
owned outputs and native restrictions are covered. The new Student t and
censored Pareto README examples converged with runtime checks enabled.

All 176 generated artifacts passed the consistency check. Existing generated
Python method specifications, all 40 prior C prototypes, existing bridge bodies
and existing ABI policies were checked for preservation. The source closure
remains 230 files. Native numerical statements/signatures are unchanged; only
observation-array comments were added. ASCII, encoding, line lengths, local
links and whitespace checks passed. The full numerical suite was not rerun for
this isolated additive interface batch; other compilers/platforms were not
newly validated.

### Forty-family fitting extension validation (2026-11-29)

Eight fitting tests, ten general binding tests and seven censored-likelihood
regression tests passed (25 test methods), using the focused commands above.
All 180 fitting entry points were exercised in checked
(`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries. Both builds
also use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, SciPy 1.15.3
and NumPy 2.2.6 were used.

Fixed-parameter densities and mixed-censoring objectives for all ninety families
agree with independent SciPy references. The forty new fixtures were checked
for finite ordinary and censored objectives before building. Native/C comparisons
cover all 180 methods with absent/present guesses and iteration-limited fits;
C11/C++17 clients exercise all 180 symbols in both profiles. Additional tests
cover coupled invalid shapes, censored Gibrat's fixed-location restriction, and
caller-owned five-parameter outputs. Generalized-exponential and truncated-Weibull
five-parameter examples converged with runtime checks enabled; the former is
shown above.

All 176 generated artifacts passed the consistency check. Existing bridge bodies,
ABI policies, all 100 prior C prototypes and generated Python method specifications
were checked for preservation. The source closure remains 230 files. Native
numerical statements and signatures are unchanged; native edits only document
observation-array shapes. Source encodings, ASCII, Fortran line lengths, local
links and whitespace checks passed. The full numerical suite was not rerun for
this isolated additive interface batch; other compilers/platforms were not
newly validated.

### Final continuous fitting interface validation (2026-11-29)

Nine fitting tests, ten general binding tests and seven censored-likelihood
regression tests passed (26 test methods), using the focused commands above.
All 218 fitting entry points were exercised in checked
(`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) libraries. Both builds
also use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, SciPy 1.15.3
and NumPy 2.2.6 were used.

Independent SciPy density and mixed-censoring objective checks cover all 109
families. The new K-S density fixture uses n=2, where SciPy uses small-sample
polynomial formulas, avoiding its numerical PDF differentiation at larger n;
the existing strict reference tolerances are unchanged. Native/C comparisons
cover absent/present guesses and iteration-limited calls, comparing parameters,
objectives, counters, statuses and success flags. For the final 19 specialist
families, these comparisons use budgets of eight and one sweeps to bound
quadrature-heavy test cost; earlier families retain their existing budgets.
These agreement checks do not claim specialist convergence or global optimality.
C11/C++17 clients exercise all 218 symbols with fixed-parameter fits in both
profiles. Existing analytic MLE and convergence-limit tests also passed.

Additional tests cover six-parameter owned outputs, integer-bound projection,
noninteger guesses, boxes containing no integer, unsupported specialist domains,
and the fixed-branch censored von Mises extension. The new Gauss-hypergeometric
and integer-bound Irwin-Hall README examples converged with runtime checks.

All 176 generated artifacts passed the consistency check. Existing bridge bodies,
ABI policies, all 180 prior C prototypes and generated Python method specifications
were checked for preservation. The source closure remains 230 files. Native
numerical statements and signatures are unchanged; native edits only document
observation-array shapes and existing integer projection. Encodings, ASCII,
Fortran line lengths, local links, new domain-limit anchors and whitespace
checks passed. The full numerical suite was not rerun for this isolated additive
interface batch; other compilers/platforms were not newly validated.


### Discrete bounded fitting interfaces

All 21 native discrete families now have `api.fit.<family>` methods. Python
selects the integer or real observation overload by input dtype; parameter
vectors remain binary64. The 42 new C symbols bring fitting coverage to 260
entry points across 130 native families. See the
[discrete parameter and shape contracts](../../docs/fit_shapes.md#discrete-families-and-lattice-contracts)
for integer projection, variable-length Poisson-binomial vectors, native domain
restrictions and the two independent status channels.

Run the focused interface checks with:

```text
python -m unittest discover -s bindings/python/tests -p test_fitting_discrete.py -v
```

Validation on 2026-11-29: all nine discrete fitting tests and ten general binding
tests passed using GNU Fortran 17.0.0 20260510 (experimental) on Windows.
Both checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) DLLs were
built with `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
The native comparison program checks parameters, likelihoods, counters and
statuses for all 42 new entry points with absent/present guesses and an
iteration-limited case. C11 and C++17 clients compiled and ran against both
profiles using GCC/G++ 17.0.0, `-Wall -Wextra -Werror` and the public header.

The final commands were:

```text
python -m unittest discover -s bindings/python/tests -p test_fitting_discrete.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

All 176 pipeline artifacts passed consistency checking. Independent likelihood
references cover every new family, including direct Bernoulli convolution for
Poisson-binomial probabilities. Checks include integer/lattice agreement,
integer-bound projection, coupled invalid domains, probability endpoints,
variable-length vectors, oversized integer lists/arrays, aliases and caller-owned
buffers. Continuous ordinary/censored smoke cases exercise the shared facade.
Static checks preserved every existing C prototype and generated Python method
specification; all 218 existing bridge policies and procedure bodies remain
unchanged. Native fitting declarations and executable code are unchanged; their
edits are comments only. The full numerical suite was not rerun because this
batch adds isolated interfaces and changes only the shared Python fit dispatch;
the focused tests cover those paths. A full suite run remains required before
merge/release.


### Ordinary discrete likelihood interfaces

`api.likelihood` provides log-likelihood and NNLF methods for all 21 native
discrete families (42 convenience methods backed by 84 real/integer C symbols).
The low-level group is `api.likelihood_bridge`. Native numerical results,
including empty-data zeros, NaNs and infinities, are retained. Real shape
parameters are not truncated when selecting overloads. See the
[parameter, array and status contracts](../../docs/discrete_likelihood_shapes.md).

```python
api.likelihood.poisson_loglikelihood([0, 1, 2], mu=2.0)
api.likelihood.hypergeom_nnlf([0, 1, 2], M=12, n=5, N=4)
api.likelihood.poisson_binom_nnlf([0, 1, 2], p=[0.2, 0.4, 0.7])
```

Run the focused checks with:

```text
python -m unittest discover -s bindings/python/tests -p test_likelihood_discrete.py -v
```

Validation on 2026-11-29: all eight discrete likelihood tests and ten general
binding tests passed on Windows with GNU Fortran/GCC/G++ 17.0.0 20260510
(experimental). The checked DLL used `-O0 -g -fcheck=all -fbacktrace`; the
optimized DLL used `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
The native comparison program passed 386 native/C cases per profile, including
NaNs, infinities, fractional observations, invalid parameters, empty samples and
empty probability vectors. C11/C++17 clients compiled with
`-Wall -Wextra -Werror` and exercised all 84 symbols in both profiles.

Commands used:

```text
python -m unittest discover -s bindings/python/tests -p test_likelihood_discrete.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

All 180 pipeline artifacts passed consistency checking. Focused tests cover
SciPy/direct-convolution references, dtype dispatch, real negative-binomial
shapes, probability endpoints, independent vector lengths, signed empty-data
zeros, aliases, read-only/strided inputs, integer range checks and negative C
extent guards. All prior generated Python method specifications and C header
includes were preserved. The generated shared-library plan contains 232 source
files, adding only the bridge and its generated wrapper to the previous closure.
Native likelihood declarations and executable code are unchanged; their edits
are comments only. The full numerical suite was not rerun: this additive batch
changes interface policy/package initialization and documents native arrays,
while focused interface tests and general binding regression tests cover the
affected paths. A full suite run remains required before merge/release.


### Ordinary continuous likelihood interfaces

`api.likelihood` now also exposes ordinary log-likelihood and NNLF methods for
all 109 named native continuous families (218 additional C/Python methods).
Combined ordinary coverage is 130 families, 302 typed C entry points and 260
Python convenience methods. See the
[continuous parameter, shape and numerical contracts](../../docs/continuous_likelihood_shapes.md).
The existing discrete dispatch path is unchanged. Continuous observations are
converted to binary64; numerical NaNs, infinities, negative NNLF values and
empty-data zero signs are retained.

```python
api.likelihood.normal_loglikelihood([0.2, 0.4, 0.7])
api.likelihood.gamma_nnlf([0.2, 0.4, 0.7], a=2.0)
api.likelihood.invgauss_nnlf([0.2, 0.4, 0.7], mu=2.0)
api.likelihood.exponnorm_nnlf([0.2, 0.4, 0.7], K=2.0)
```

Focused checks:

```text
python -m unittest discover -s bindings/python/tests -p test_likelihood_continuous.py -v
```

Validation on 2026-11-29: eight continuous likelihood tests, eight discrete
likelihood regression tests and ten general binding tests passed (26 test
methods). GNU Fortran 17.0.0 20260510 (experimental) on Windows built
checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) DLLs with
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
The new native comparison program passed 1,308 native/C cases per profile,
checking all 218 symbols with ordinary/empty samples, invalid scale,
empty-plus-invalid parameters, NaN and infinite observations. C11/C++17 clients
used GCC/G++ 17.0.0 20260510 (experimental), compiled with
`-Wall -Wextra -Werror` and exercised all 218 symbols in both
profiles. Existing discrete native/C and C/C++ clients also passed.

Commands used:

```text
python -m unittest discover -s bindings/python/tests -p test_likelihood_continuous.py -v
python -m unittest discover -s bindings/python/tests -p test_likelihood_discrete.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

All 184 pipeline artifacts passed consistency checking. Independent SciPy
references cover all 109 families; affine identities, scalar/vector reductions,
tails, density endpoints, negative NNLF values, integer-valued shape validation,
input types/ranks, read-only/strided inputs, scalar array aliases and negative
C-extent guards add focused coverage. All existing generated method
specifications and C header includes were preserved. The shared-library source
closure contains 234 files, adding only this bridge and its generated wrapper.
Native declarations and executable code are unchanged; native edits are comments
only. The full numerical suite was not rerun because this additive interface
batch changes no numerical implementation or build script; the focused tests
cover the new continuous path and shared likelihood/binding integration. A full
suite run remains required before merge/release.


## Univariate bulk sampling

`api.sampling` covers all 109 continuous and 21 discrete native families through
explicit caller-owned RNG state. Each method returns a float64 vector, including
discrete samples. See [sampling contracts and all parameter orders](../../docs/sampling_shapes.md).

```python
state = api.rng(12345)
samples = api.sampling.normal(state, 100, loc=2.0, scale=3.0)
counts = api.sampling.poisson_binom(state, 100, p=[0.2, 0.4, 0.7])
```

The existing `state.uniform(n)` API is preserved. Use `out=` for a caller-owned,
disjoint float64 vector. Invalid numerical parameters preserve native NaNs;
invalid sizes, state storage and buffers raise. Native numerical algorithms and
RNG implementations are unchanged.

Validation on 2026-11-29: seven new sampling tests, ten existing RNG tests and
ten general binding tests passed (27 distinct test methods) against checked
and optimized DLLs on Windows. GNU Fortran 17.0.0 20260510 (experimental) used
`-O0 -g -fcheck=all -fbacktrace` and `-O3`, respectively, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`. The native comparison program checked 390 cases per
profile, covering all 130 families with ordinary/empty draws and invalid
parameters, comparing samples and exact serialized final state. Standalone
C/C++ clients called every new symbol in both profiles.

Commands used:

```text
python -m unittest discover -s bindings/python/tests -p test_sampling.py -v
python -m unittest discover -s bindings/python/tests -p test_random.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Additional focused check for read-only/strided Poisson-binomial inputs in both
profiles:

```text
set PYTHONPATH=bindings\python\tests
python -m unittest test_sampling.SamplingTests.test_special_stream_consumption_and_uniform_compatibility -v
```

All 188 pipeline artifacts passed consistency checking. Shape, type, ownership,
aliasing, invalid-state, negative-extent, empty-output, endpoint, independent
SciPy quantile-reference, replay and split-batch checks passed. Existing
generated method policies/header includes were preserved, and the 237-source
library closure adds only the existing native sampler module and two new
interface modules. ASCII, new Fortran line limits, documentation links and the
diff were checked. Native executable statements and declarations are unchanged.
The focused scope covers every new adapter and shared RNG/binding integration;
the full numerical suite was not rerun because no numerical algorithm or
build/test script changed. Run the full suite once before merge/release.


## Scalar-parameter discrete probabilities

All 20 scalar-parameter discrete families provide PMF/log-PMF, CDF/SF,
log-CDF/log-SF and PPF/ISF methods, with scalar, array and broadcasting calls.
See [discrete probability contracts and parameter order](../../docs/discrete_probability.md).

```python
api.binomial.pmf([0, 1, 2], n=5, p=0.4)
api.hypergeom.cdf([0, 1, 2], M=12, n=5, N=4)
api.boltzmann.ppf([0.2, 0.5, 0.8], lambda_=0.7, N=5)
```

Native formulas are preserved; nonfinite-flooring and integer-range validation
fixes for four families are described in the linked contracts. Numerical NaNs
are retained with call-level bulk/elementwise status zero.
Use `out=` for disjoint, aligned, writable, contiguous float64 arrays. Shape
parameters are required and `loc` defaults to zero. The existing continuous
tests retain their PDF checks; the new discrete suite checks PMF conventions.

Validation on 2026-11-29: seven discrete-probability tests, ten continuous binding
regressions and eight discrete-likelihood regressions passed (25 test methods)
against checked and optimized Windows DLLs. GNU Fortran 17.0.0 20260510
(experimental) used `-O0 -g -fcheck=all -fbacktrace` and `-O3`, respectively,
with `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`.

Commands used:

```text
python -m unittest discover -s bindings/python/tests -p test_discrete_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
python -m unittest discover -s bindings/python/tests -p test_likelihood_discrete.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The native comparison program checked 3,840 native/C results per profile,
including all 160 methods in scalar, uniform and elementwise forms, with NaN,
infinity, support/probability endpoints and invalid parameters. C/C++ clients
called every one of the 480 available entry points in both profiles. The
four-family native nonfinite/range regression program also passed in both
profiles. Existing tabulated native references and identities for the affected
families were additionally checked with direct checked and optimized source
compilation. Independent ordinary references use SciPy 1.15.3; mathematical
limits are used where SciPy itself produces NaN at infinite observations.

Broadcasting, lattice flooring, integer location shifts, parameter-name
adapters, tails, quantile inequalities, affected sampling streams, zero-length
calls, buffer/alias validation, NULL-pointer guards and rejected C lengths all
passed. All existing generated method specifications and header includes were
preserved. Static symbol review confirmed one FPM definition per symbol,
reusing 60 established scalar definitions and adding 420 symbols. The
297-source standalone build adds 20 family bridges, 20 generated wrappers and
20 scalar compatibility supplements, without changing the generator/runtime or
build scripts. All 308 generated artifacts, ASCII policy, new Fortran line
limits, documentation links and diff formatting passed checks.

The focused scope covers every new method and the four changed numerical
families, their quantile/sampling paths, and existing binding/likelihood
integration. No shared numerical helper changed. The full numerical suite was
not rerun; it remains required once before merge/release.

## Additional continuous location/scale probability families

Twenty additional families expose `pdf`, `logpdf`, `cdf`, `sf`, `logcdf`,
`logsf`, `ppf` and `isf`, with default `loc=0.0`, `scale=1.0`. These include
uniform, Rayleigh, both Gumbel orientations, half-normal, half-Cauchy, Maxwell,
arcsine, cosine, semicircular, anglit, Moyal, hyperbolic secant, half-logistic,
Levy and reflected Levy, Wald, Gibrat, asymptotic Kolmogorov and Landau.
See [probability contracts and examples](../../docs/location_scale_probability.md).

All methods accept broadcastable real observations/probabilities and parameters,
preserve native NaN results, and support caller-owned NumPy `out` buffers.
The 480 available C entry points reuse 60 existing scalar symbols and add 420
symbols. The numerical implementations are retained with localized corrections
to Rayleigh/asymptotic-Kolmogorov infinite density limits and arcsine inverse
survival cancellation near probability one.

Focused checks:

```text
python -m unittest discover -s bindings/python/tests -p test_location_scale_probability.py -v
```

Validation on 2026-11-30: six location/scale probability tests, ten existing
continuous-binding tests, seven discrete-probability regressions and nine
continuous-likelihood tests passed (32 test methods). All ran against checked
and optimized Windows DLLs built from the 357-source reviewed closure with GNU
Fortran 17.0.0 20260510 (experimental). Checked flags were
`-O0 -g -fcheck=all -fbacktrace`; optimized flags were `-O3`. Both builds used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`.

```text
python bindings/python/build_library.py --checked
python bindings/python/build_library.py
python -m unittest discover -s bindings/python/tests -p test_location_scale_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
python -m unittest discover -s bindings/python/tests -p test_discrete_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_likelihood_continuous.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The new native comparison program checked 3,840 native/C results per profile
across all 160 methods and scalar, uniform and elementwise forms, including
nonfinite inputs, probability endpoints and invalid parameter elements.
C11/C++17 clients called all 480 available symbols in each profile. Separate
native regression checks passed for Rayleigh/Kolmogorov infinite density limits
and the arcsine complementary-quantile identity, including direct checked and
optimized source compilation. Ordinary-likelihood regressions checked the
corrected infinite density limits through the Python reduction interfaces.

Independent ordinary references use SciPy 1.15.3; mathematical limits replace
its NaN infinite-density results where appropriate. Affine identities,
broadcasting, caller-owned output buffers, shape and stride conversions,
empty calls, NULL-pointer and oversized-length guards, tails and
quantile round trips passed. Arcsine endpoint quantiles use representable-value
brackets and the smaller complementary probability, as described in the
[numerical limitations](../../docs/location_scale_probability.md).

All 428 generated artifacts passed the official consistency check. Static
review preserved all existing generated method specifications/header includes
and verified one FPM definition per C symbol (60 existing scalar symbols reused,
420 symbols added). Final probability-comment regeneration was verified to
leave all Fortran declarations and executable statements unchanged; the
numerical tests were not repeated for those comment-only edits.
New Fortran ASCII/line limits, documentation links and diff
formatting passed. Landau's native change is documentation-only; no shared
numerical helper, generator/runtime or build script changed. The focused scope
covers the additive interfaces and three localized numerical fixes, including
their affected likelihood integration. The full numerical suite was not rerun;
run it once on the final state before merge/release.

## Single-shape continuous probability families

Twenty further continuous families provide all eight probability methods, with
a required shape parameter and default `loc=0.0`, `scale=1.0`. These cover
Pareto, power-law, triangular, generalized Pareto, Lomax, chi, inverse gamma,
inverse Gaussian, log-Laplace, Bradford, truncated exponential, Fisk, double
Weibull, alpha, fatigue-life, generalized logistic, generalized normal,
Nakagami, power-normal and log-gamma.

See [shape domains, calling contracts and examples](../../docs/single_shape_probability.md).
Shape, observation/probability, location and scale inputs broadcast. The
inverse-Gaussian shape is spelled `mu` at this boundary; native Fortran retains
`mu_shape`. Native mathematical behavior and intentional endpoint differences
are preserved, with no numerical source changes.

```text
python -m unittest discover -s bindings/python/tests -p test_single_shape_probability.py -v
```

Validation on 2026-11-30: ten single-shape probability tests, ten original
continuous-binding tests, six location/scale probability regressions and seven
discrete-probability regressions passed (33 test methods) against checked and
optimized Windows DLLs. Together these suites exercise all 71 reviewed scalar
probability groups. GNU Fortran 17.0.0 20260510 (experimental) compiled the
417-source closure with `-O0 -g -fcheck=all -fbacktrace` and `-O3`, respectively;
both profiles used `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared
-fPIC`. GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`.

```text
python bindings/python/build_library.py --checked
python bindings/python/build_library.py
python -m unittest discover -s bindings/python/tests -p test_single_shape_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
python -m unittest discover -s bindings/python/tests -p test_location_scale_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_discrete_probability.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The new native comparison program checked 3,840 native/C results per profile,
including all 160 new methods in scalar, uniform and elementwise forms with
nonfinite inputs, probability endpoints and invalid shape/location/scale
elements. C11/C++17 clients called all 480 available entry points in each
profile. Existing binding regressions cover the previously exposed continuous
and discrete probability groups against the same DLL builds.

Independent references use SciPy 1.15.3, with mathematical infinity limits and
the preserved power-law endpoint difference described in the
[contracts](../../docs/single_shape_probability.md). Shape-domain/boundary
checks include negative/zero generalized-Pareto shapes, triangular endpoint
modes, invalid zero/negative/nonfinite shapes and shape-dependent density
limits. Affine and related-distribution identities, shape broadcasting,
caller-owned output, strides/endian conversion, empty calls, numerical NaNs,
NULL-pointer and oversized-length guards, tails and quantile round trips passed.
For alpha, fatigue-life and inverse gamma, deep log-CDFs remained finite when
ordinary CDFs underflowed, agreeing with independent normal-tail or closed-form
identities rather than underflowed SciPy distribution log-CDF values.

All 548 generated artifacts passed the official consistency check. Static
review preserved existing method specifications/header includes and verified
one FPM definition per symbol: 60 scalar definitions reused and 420 symbols
added. New Fortran ASCII/line limits, local documentation links and diff
formatting passed checks. The 20 reviewed native modules have no assumed-shape
array dummies. Native numerical sources, public signatures, generator/runtime
and build scripts are unchanged; no new dependency or numerical approximation
was introduced. The focused scope covers all additive probability interfaces
and their existing integration paths. The full numerical suite was not rerun;
run it once on the final state before merge/release.

## Remaining single-shape continuous probability families

The remaining 29 single-shape families now expose all eight probability
methods, including exponential-normal, reciprocal inverse Gaussian, skew
normal/Cauchy, generalized extreme value, Rice, von Mises and the finite-sample
Kolmogorov families. See the
[full family table, shape domains and circular contracts](../../docs/remaining_shape_probability.md).
These methods support scalar results, NumPy broadcasting and caller-owned
output arrays. Use `exponnorm.cdf(x, K=2.0)` and
`recipinvgauss.cdf(x, mu=2.0)` for SciPy-compatible keyword spelling.

Focused validation command:

```text
python -m unittest discover -s bindings/python/tests -p test_remaining_shape_probability.py -v
```

Validation of the remaining single-shape batch on 2026-11-30: 12 new probability
and integration tests, ten original continuous-binding regressions, six
location/scale regressions, ten preceding single-shape regressions and seven
discrete regressions passed (45 test methods). Each suite used checked and
optimized Windows DLLs. Together they cover all 100 reviewed scalar probability
groups: 80 continuous and 20 discrete, with 800 methods in three C forms.

GNU Fortran 17.0.0 20260510 (experimental) compiled the 504-source closure with
`-O0 -g -fcheck=all -fbacktrace` and `-O3`, respectively. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`.

```text
python bindings/python/build_library.py --checked
python bindings/python/build_library.py
python -m unittest discover -s bindings/python/tests -p test_remaining_shape_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
python -m unittest discover -s bindings/python/tests -p test_location_scale_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_single_shape_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_discrete_probability.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The new native comparison program checked 5,568 native/C values per profile,
covering all 232 methods in scalar, bulk and elementwise forms, plus explicit
lower-endpoint regression assertions. C11/C++17 clients called all 696 symbols
per profile. Numerical checks include signed/zero/integer shape domains,
nonfinite inputs, support/probability endpoints, affine/related-distribution
identities, tails, monotonicity and quantile round trips. Transport checks cover
broadcasting, output ownership, strides, endian conversion, empty calls,
oversized extents and pointer bulk NULL guards.

References use SciPy 1.15.3, with explicit defining-formula checks for finite
inverse-Weibull log tails and reviewed boundary/density conventions described
in the [contracts](../../docs/remaining_shape_probability.md). The localized
generalized half-logistic correction is checked at its exact lower endpoint,
with focused ordinary/censored likelihood and fixed-bound fit integration.

The official check passed all 722 generated artifacts. Static review retained
existing method specifications and header includes and verified one FPM
definition for each symbol: 87 scalars reused, 609 symbols added. New Fortran
ASCII/line limits, local links and diff formatting passed checks. Review of all
29 native modules found no assumed-shape dummies needing shape constraints.
Native signatures, generator/runtime and build scripts are unchanged. The only
native numerical edit is the documented generalized half-logistic boundary
guard. The focused scope covers the changed interfaces and dependent paths;
the full numerical suite was not rerun. Run it once on the final state before
merge/release.

## Probability families with multiple shape parameters

Twenty more continuous families expose all eight probability methods through
C/Python, including F, beta-prime, Burr, Johnson, truncated, generalized gamma,
kappa, Crystal Ball, Jones-Faddy skew t and double Pareto-lognormal laws.
All shape arguments are required and broadcast independently with observation,
location and scale arrays. See the
[family table, coupled domains and calling contracts](../../docs/multi_shape_probability.md).

```text
python -m unittest discover -s bindings/python/tests -p test_multi_shape_probability.py -v
```

Validation of the multiple-shape batch on 2026-11-30: ten new probability tests
and ten original continuous-binding integration tests passed against checked
and optimized Windows libraries (20 test methods). New tests cover all 160
methods of the 20 added families, including shape tuples with two, three and
four parameters. Complete probability interface coverage is now 120 scalar
groups: 100 continuous and 20 discrete, with 960 methods in three C forms.
This coverage count is an interface inventory; unchanged families outside the
original integration suite were not numerically retested in this batch.

GNU Fortran 17.0.0 20260510 (experimental) compiled the 564-source closure with
`-O0 -g -fcheck=all -fbacktrace` and `-O3`, respectively. Both profiles used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`.

```text
python bindings/python/build_library.py --checked
python bindings/python/build_library.py
python -m unittest discover -s bindings/python/tests -p test_multi_shape_probability.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The new native program checked 3,840 native/C values per profile across scalar,
bulk and elementwise forms. C11/C++17 clients called all 480 symbols per
profile. Numerical checks cover ordinary SciPy 1.15.3 references, affine and
related-distribution identities, coupled bounds, signed/zero parameters,
invalid tuples, support/probability endpoints, NaN/infinity, monotonicity and
tail quantile round trips. Negative truncated-Pareto exponents use an
independent closed-form reference. Beta-prime lower density limits and kappa4
logistic quantiles retain the native behavior documented in the
[contracts](../../docs/multi_shape_probability.md).

Transport checks cover multidimensional broadcasting of every shape parameter,
caller-owned outputs, input strides/endian conversion, empty arrays, aliases,
complex/text rejection, oversized lengths and pointer bulk NULL guards.

All 842 generated artifacts passed the official consistency check. Static
review retained existing generated class bodies/method specifications and
header includes, checked one FPM definition per symbol (60 scalars reused,
420 symbols added), and verified ASCII/Fortran line limits and local links.
Review of all 20 native modules, including private helpers, found no
assumed-shape dummies requiring additional constraints. Native numerical
sources, public signatures, generator/runtime and build scripts are unchanged;
no new numerical implementation or dependency was added. The focused test
scope covers the new interfaces and their integration paths. The full
numerical suite was not rerun; run it once on the final state before
merge/release.

## Final continuous probability families

All eight probability methods now cover all 109 native continuous families,
plus all 20 scalar-parameter discrete families: 129 groups and 1,032 methods
in scalar, bulk and elementwise C forms. This batch adds ncx2, ncf, nct,
geninvgauss, norminvgauss, genhyperbolic, gausshyper, levy_stable and
studentized_range. See the [shape and calling contracts](../../docs/final_probability.md),
including S1 stable scaling and existing numerical accuracy limitations.
The standalone builder now passes compiler arguments in a GCC response file,
preserving their order and quoting paths with spaces. This avoids Windows'
command-line length limit for the expanded 591-source closure.

```text
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v
```

The new tests exercise ordinary SciPy references, coupled/signed/zero shape
domains, infinite-df noncentral t, generalized-hyperbolic boundary values,
S1 stable scaling, related-distribution identities, tails and quantile round
trips. Transport checks cover native/C agreement, C11/C++17 clients,
independent broadcasting of each shape, output buffers, endian/stride
conversion, empty inputs, alias rejection and raw C length/NULL guards.

Validation of the final continuous-probability batch on 2026-11-30: all eleven
new probability test methods and ten original binding integration methods
passed against both checked and optimized Windows libraries. One additional
real-compiler response-file regression passed, for 22 distinct test methods.
Initial failures traced to the installed SciPy reference defects documented
in the contracts. Corrected stable/support references were rerun on both
profiles; ordinary references and shape-domain checks were also rerun after
updating the shared reference helper. Native numerical code was unchanged.

GNU Fortran 17.0.0 20260510 (experimental) compiled the complete 591-source
closure with `-O0 -g -fcheck=all -fbacktrace` and `-O3`. Both profiles used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
GCC/G++ 17.0.0 20260510 (experimental) compiled C11/C++17 clients with
`-Wall -Wextra -Werror`. The new native program checked 1,728 native/C values
per profile; each C/C++ client called all 216 symbols. The builder regression
compiled and ran a real source with spaces in its path and compiler arguments
longer than 32,767 characters, using the same response-file path as full builds.

The probability tests were partitioned into independent groups to overlap
quadrature costs. Exact build/check commands and selected test commands were:

```text
python bindings\python\build_library.py --checked
python bindings\python\build_library.py
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v -k test_endpoints -k test_hyperbolic -k test_layout -k test_raw_c -k test_references
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v -k test_related -k test_shape_domains -k test_support
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v -k test_native_c -k test_stable_s1 -k test_tails
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v -k test_stable_s1 -k test_support
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v -k test_references
python -m unittest discover -s bindings/python/tests -p test_final_probability.py -v -k test_shape_domains
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
python -m unittest discover -s bindings/python/tests -p test_build_library.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

All 896 pipeline artifacts passed the official consistency check. Static
review retained all existing generated class bodies/method specifications,
header includes and native executable code, verified one FPM definition for
every batch symbol (27 scalars reused, 189 symbols added), and checked new
policy JSON, ASCII source, Fortran line limits and local documentation links.
Review of all nine native modules found assumed-shape dummies only in the
two private Levy-stable point-buffer helpers, whose comments now state their
extent and active-prefix constraints. Native public signatures and existing
third-party notices remain intact. No numerical implementation or dependency
was imported. Local command logs are under `build/final_probability_*.log`;
they are not tracked.

The focused scope covers the forwarding interfaces, dependent integration
paths and isolated standalone builder change. The full numerical suite was
not rerun; run it once on the final state before merge/release.

## Distribution special-function helpers

`api.special` provides all 47 existing central/noncentral distribution helpers,
including variate, shape and noncentrality inverses. Each has scalar, bulk and
elementwise C entry points (141 new symbols), plus Python broadcasting/output
buffers. Native argument order and numerical contracts remain intact. See the
[function table and calling contracts](../../docs/distribution_special.md) for
integer-count conversion rules, continuous count inverses and root branches.

```text
python -m unittest discover -s bindings/python/tests -p test_distribution_special.py -v
```

Validation on 2026-11-30: all nine new distribution-special test methods and
ten original binding integration methods passed against checked and optimized
Windows DLLs (19 distinct test methods). GNU Fortran 17.0.0 20260510
(experimental) compiled the 596-source closure with `-O0 -g -fcheck=all
-fbacktrace` and `-O3`; both used `-std=f2018 -fimplicit-none
-Werror=implicit-interface -shared -fPIC`. GCC/G++ 17.0.0 20260510
(experimental) compiled C11/C++17 clients with `-Wall -Wextra -Werror`.

Each profile ran 705 native/C comparisons plus seven direct large-count
floor regressions. Each C11/C++17 client exercised all 141 new C symbols.
Independent references cover all 47 ordinary fixtures, with separate budgets
for central forward functions, quantiles, parameter inverses and noncentral
methods. Other checks cover inverse-equation residuals, smallest-root branches,
CDF/SF identities, reviewed tails, endpoints, normal limits, NaN/infinity,
integer/fractional/out-of-range counts, parameter broadcasting, caller-owned
outputs, endian/strided inputs, empty shapes, aliases and raw C NULL/length
contracts. Legacy noncentral-F/t inverse reference inaccuracies were resolved
using the independent references described in the contracts, without relaxing
native numerical contracts or changing their root-search algorithms.

```text
python bindings\python\build_library.py --checked
python bindings\python\build_library.py
python -m unittest discover -s bindings/python/tests -p test_distribution_special.py -v
python -m unittest discover -s bindings/python/tests -p test_bindings.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

All 902 generated artifacts passed the official consistency check. Static
review retained every existing generated class body and header include,
verified 141 unique C definitions in the FPM source tree, checked source ASCII,
Fortran line limits, JSON and local links, and confirmed that native numerical
changes are exactly the six real-floor expressions. The noncentral helper
source is unchanged; both native modules have no assumed-shape array dummies.
No generator/runtime change, dependency or third-party implementation was
introduced. Local logs are under `build/distribution_special_*.log` (not tracked).

The selected FPM command below was attempted but stopped during its rebuild
of unrelated modules in the monolithic library; no FPM test result is claimed.
The same new native comparison source was compiled and run against both
complete DLL builds instead. The focused checks cover the new interfaces,
isolated count-floor change and their dependent integration paths. The full
numerical suite was not rerun; run it once on the final state before merge/release.

```text
fpm test --profile debug --target test_distribution_special_c_api
```

### Core probability special-function validation (2026-11-30)

The [24 core kernel interfaces](../../docs/core_probability_special.md) add
72 symbols to `api.special` (71 methods and 213 symbols total). Six focused
Python test methods passed separately with checked and optimized builds using
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, NumPy 2.2.6
and SciPy 1.15.3. Each profile includes 360 native/C comparisons and C11/C++17
clients calling all 72 added symbols. Independent references, extreme/log
tails, inverse residuals, endpoints, NaNs, broadcasting, outputs, layouts,
empty arrays, and pointer-bulk NULL/length validation passed. Prior-helper
reference and C-call checks also passed for all 47 earlier methods.

For this forwarding-only change, the tests compiled the changed bridge and
generated C module against completed matching-profile native-library caches,
in separate processes to keep Windows DLL dependencies in the correct profile.
Native source hashes and the 596-source dependency closure are unchanged.
The checked interface flags were `-O0 -g -fcheck=all -fbacktrace`; optimized
flags were `-O3`. Both used `-std=f2018 -fimplicit-none
-Werror=implicit-interface -shared -fPIC`. C clients used `-std=c11` or
`-std=c++17` with `-Wall -Wextra -Werror`.

Exact local CMD checks (the cache paths are specific to this checkout):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_core_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_core_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

With `SCIFORT_SPECIAL_BASELINE` unset, the same test command uses the regular
standalone builder and tests both complete current libraries. The optional
Windows baseline mode is for known unchanged native code; it does not replace
full builds after numerical/dependency changes. The 902-artifact consistency
check passed. Static review preserved every old bridge body, Python method
specification and C declaration, and checked ASCII, line limits, tables and
local links. Logs are in `build/core_probability_*.log` (not tracked).

No full FPM build or numerical suite was run for this isolated interface
batch. Run the full suite once on the final code state before merge/release.

### Stable elementary interfaces and shape review (2026-11-30)

The [17 new elementary interfaces](../../docs/stability_special.md) add 51
symbols (88 special methods and 264 symbols total). The accompanying
[distribution shape audit](../../docs/distribution_shape_audit.md) clarifies
23 constrained declarations in 10 private normal/integration helpers. Native
executable statements, algorithms, constants and source notices are unchanged.

Twelve focused test methods (six new-interface checks and six core-kernel
regressions) passed in both checked and optimized profiles using GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, NumPy 2.2.6 and
SciPy 1.15.3. Each profile includes 255 new plus 360 previous native/C
comparisons. C11 and C++17 clients exercise all 51 new and 72 core-kernel C
symbols. The previous 47 distribution helpers also retain their independent
ordinary-reference and raw C-call checks.

Tests cover independent reference values, error-function and Box-Cox inverse
identities, cancellation-prone inputs, scaled-Bessel branch boundaries and
large arguments, support endpoints, NaNs/infinities, native overflow limits,
Python broadcasting/keyword calls, layouts, empty arrays, output buffers, and
C bulk length/NULL validation. Existing bridge bodies, Python specifications
and C declarations were compared with the previous committed state. Native
comment-only edits were verified by comparing comment-stripped sources.

Matching-profile completed native-library caches were reused for the focused
Windows checks; only the changed bridge/generated module was compiled. Profiles
ran in separate processes. Checked flags were `-O0 -g -fcheck=all -fbacktrace`;
optimized flags were `-O3`. Both also used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C/C++ clients used `-std=c11` or `-std=c++17` and `-Wall -Wextra -Werror`.

Exact local CMD checks (cache paths are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_stability_special.py -v
python -m unittest discover -s bindings/python/tests -p test_core_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_stability_special.py -v
python -m unittest discover -s bindings/python/tests -p test_core_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

With the baseline variable unset, each test uses regular standalone builds of
both complete current libraries. The optional baseline mode is suitable only
when the reused native executable code is known to match, as in this batch.
The source closure remains 596 files; all 902 generated artifacts passed the
pipeline consistency check. ASCII, Fortran line limits, Markdown tables and
local links passed review. Logs are `build/stability_special_*.log` (not tracked).
No full FPM build or numerical suite was run for this bounded interface and
comment-only change. Run the full suite once on the final state before merge/release.

### Gamma/probability interfaces and transform contracts (2026-11-30)

The [19 added real special functions](../../docs/gamma_probability_special.md)
bring `api.special` to 107 methods and 321 C symbols. The accompanying
[power-transform review](../../docs/power_transform_shapes.md) documents all
90 rank-specific Box-Cox/Yeo-Johnson likelihood adapters and 23 engine helpers.
Native algorithms, executable statements and source notices are unchanged.

Seven focused test methods passed in checked and optimized GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental) builds, using Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Each profile ran 285 new native/C comparisons
plus 360 core-kernel and 255 stable-elementary comparisons: 900 total.
C11/C++17 clients each exercised 57 new, 72 core and 51 stable-elementary
symbols. Embedded regressions cover all earlier 88 special methods, including
ordinary references, endpoint/NaN behavior, array layouts, outputs and raw C
buffer/length contracts. Four integer-argument adapters additionally cover
fractional/nonfinite/out-of-range rejection, uniform invalid parameters,
signed lower limits, permitted upper limits, native n+1 capacity and status-zero
numerical NaNs. No huge native reflection arrays are allocated by those tests.

Independent references include SciPy public APIs, gamma/polygamma and Owen-T
identities, polynomial/asymptotic hypergeometric cases and factorial limits.
Six fixed hyperu values were generated with mpmath 1.3.0 at 70 decimal digits:
this avoids observed SciPy ordinary-reference inaccuracies without changing
native budgets. The double-factorial overflow-boundary reference uses an exact
Python integer rounded once to binary64. Saved constants add no test dependency.

The optional Windows focused mode compiled the current bridge/generated module
and five newly required native sources against matching completed native-library
caches, in separate processes for the two profiles. The test helper follows the
official generated dependency order when a baseline lacks required modules.
Checked flags were `-O0 -g -fcheck=all -fbacktrace`; optimized flags were `-O3`.
Both also used `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
Clients used `-std=c11` or `-std=c++17` with `-Wall -Wextra -Werror`.

Exact local CMD validation commands (baseline cache names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_gamma_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_gamma_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

With the baseline variable unset, the same test command uses regular standalone
builds of both complete current libraries. Use focused baseline mode only when
reused native executable code is known to match. The generated closure increased
from 596 to 601 existing source files; all 902 generated artifacts passed the
consistency check. Static review preserved every earlier bridge body, Python
method specification and C declaration, verified comment-only transform edits,
and checked the rank-adapter summaries/dummies, ASCII, line limits, tables and
local links. Logs are `build/gamma_probability_special_*.log` (not tracked).

No full FPM build or numerical suite was run for this bounded interface and
comment-only batch. The full suite remains a final-state pre-merge/release check.
Existing terminating fit and NaN-policy paths are documented, not newly exposed
through the C ABI.


### Error/Bessel interfaces and probability-plot contracts (2026-11-30)

The [25 added methods](../../docs/bessel_probability_special.md) bring
`api.special` to 132 methods and 396 C symbols. The accompanying
[probability-plot review](../../docs/probability_plot_shapes.md) documents all
23 procedures, including the callback, and 33 colon-bound array declarations.
Those native edits are comments only; all five special-function kernel files
are unchanged.

Seven focused test methods passed in each checked and optimized build using
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Each profile exercised 375 new and 900 earlier
native/C comparisons (1,275 total). C11 and C++17 clients each called 75 new
and 180 earlier symbols. Embedded regressions cover all 107 previous special
methods. Checks include independent references, tails, identities, endpoints,
NaNs, integer-conversion guards, broadcasting, layouts, output buffers and raw
C call-level errors. Three fixed order-derivative references were generated
with mpmath 1.3.0 at 70 decimal digits; no new dependency is required.

Focused Windows mode compiled the current interface modules and missing native
sources against matching completed native-library caches, separately for each
profile. Checked flags were `-O0 -g -fcheck=all -fbacktrace`; optimized flags
were `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
Clients used `-std=c11` or `-std=c++17` with `-Wall -Wextra -Werror`.

Exact CMD test commands (baseline cache names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_bessel_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_bessel_probability_special.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

With the baseline variable unset, these tests use regular standalone builds.
Reuse caches only when their native executable code is known to match. The
build closure increased from 601 to 602 existing sources, adding the classical
Bessel module. Static review preserved all previous bridge bodies, Python
specifications and C declarations, and checked comment-only native edits,
source ASCII, line limits and local documentation links. Test logs are
`build/bessel_probability_special_*_tests.log` (not tracked). All 902 generated
artifacts passed the pipeline consistency check; its log is
`build/bessel_probability_special_check.log` (not tracked).

No full FPM build or numerical suite was run for this bounded interface and
comment-only batch. The full suite remains a final-state pre-merge/release check.
Existing terminating probability-plot error paths remain outside the C ABI.


### Zeta and paired exponential integrals (2026-12-02)

The [zeta/integral batch](../../docs/zeta_integral_special.md) adds eight methods
to `api.special` (140 methods, 420 C symbols total), plus scalar and array
`sici`/`shichi` methods in `api.integrals` (four C symbols). The existing
paired-output, scalar-only and structured-shape backends need no extension.
Native zeta code is unchanged. The native exponential-integral edit documents
only the private Chebyshev coefficient-capacity constraint. New bridge array
contracts use n=size(x)>=0 and matching separate output buffers.

All ten focused test methods passed in checked and optimized builds using GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, NumPy 2.2.6 and
SciPy 1.15.3. Each profile ran 160 new native/C comparisons and 1,275 earlier
comparisons (1,435 total). C11/C++17 clients each exercised 28 new and 255
previous symbols. Embedded regressions cover all 132 earlier special methods.
Additional checks cover independent references, real continuation, poles,
infinities/NaNs, tails and identities, integer conversion, scalar/array
agreement, paired outputs, empty calls, layouts, output aliases and raw C errors.

Three saved exponent-derivative values and E_100(50) use independent mpmath
1.3.0 references at 70 decimal digits. SciPy 1.15.3 differs by about 1.3e-7
relative at E_100(50), while the native result agrees to one binary64 rounding
unit. Zetac(1000) uses the leading Dirichlet-series term 2^-1000 with a relative
remainder below 1e-175; installed SciPy returns zero there. Existing numerical
budgets were retained. Saved constants add no runtime or test dependency.

Focused Windows mode rebuilt the current special interfaces and missing native
modules in official dependency order against matching completed native-library
caches. The two profiles ran in separate processes. Checked flags were
`-O0 -g -fcheck=all -fbacktrace`; optimized flags were `-O3`. Both also used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C clients used `-std=c11` or `-std=c++17` with `-Wall -Wextra -Werror`.

Exact CMD validation commands (baseline cache names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_zeta_integral_special.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_zeta_integral_special.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

With the baseline variable unset, the test uses regular standalone builds of
both complete libraries. Reuse caches only when their native executable code
is known to match. Focused mode instantiates the changed generated Python
groups; it does not build the complete current DLL. The native build closure
increased from 602 to 604 sources, adding only the paired bridge and its
generated module. Static review preserved every old bridge body, C declaration
and Python method specification, checked the new API group registration and
confirmed comment-only native edits, source ASCII, line limits and local links.
All 905 generated artifacts passed the pipeline consistency check. Logs are
`build/zeta_integral_*_tests.log` and `build/zeta_integral_check.log` (not tracked).

No full FPM build or numerical suite was run for this bounded interface and
comment-only batch. The full suite remains a final-state pre-merge/release check.


### Named probability plots (2026-12-02)

The [five plotting adapters](../../docs/probability_plot_c_api.md) expose
probability plots, PPCC search/grids and Box-Cox/Yeo-Johnson normality plots
through api.plots. Public/native callback APIs and numerical implementations
are unchanged. Stable distribution IDs and integer fit flags avoid C strings
and callbacks; validation prevents the existing named-input termination paths.
Grid output capacity and n_used preserve empty native normality-plot results.
The bridge documents all 18 array dummies, including the private helper;
five public procedures use checked structured shape contracts and
[generated tables](../../docs/probability_plot_bridge_shapes.md).

All six focused test methods passed in checked and optimized GNU Fortran/GCC/
G++ 17.0.0 20260510 (experimental) builds with Python 3.13.3, NumPy 2.2.6 and
SciPy 1.15.3. Independent references cover all ten named probability plots,
all five one-shape PPCC grids and both normality grids. PPCC maximum tests
compare objective quality because the native and SciPy optimizers differ.
Native/C values agree exactly for all five interfaces. The existing native
probability-plot and child-process error tests also passed in both profiles;
temporary test copies import their actual probability-plot module instead of
the broad scifort_stats facade. No tracked native test was altered.

C11/C++17 clients exercised all five symbols, extent/option rejection and
empty calls using valid dummy array storage, matching generated-header rules.
Additional tests cover native output-length rejection, parameter counts,
IDs/flags, bracket forms, bounds, nonpositive Box-Cox data, the finite/nonconstant
PPCC search subset, empty/singleton/nonfinite data, numerical NaNs, g=0,
capacity prefixes, layouts, output aliases and caller-buffer identity.
A documentation correction aligns the earlier paired-integral guide with the
same existing non-NULL-empty-array header contract; no existing ABI changed.

Focused Windows builds compiled missing native/interface modules in official
dependency order against matching completed native-library caches, using
separate processes for the two profiles. Checked flags were
`-O0 -g -fcheck=all -fbacktrace`; optimized flags were `-O3`. Both also used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
Clients used `-std=c11` or `-std=c++17` with `-Wall -Wextra -Werror`.

Exact CMD validation commands (baseline cache names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_probability_plot_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_probability_plot_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

With the baseline variable unset, the same test command builds both complete
current libraries. Reuse caches only when native executable code is known to
match. Focused mode instantiates the changed generated group; it does not build
the complete current DLL. The closure increased from 604 to 611 sources:
five existing probability-plot/power-transform files plus the two new bridge/
generated files. Static review preserves every existing generated Python class,
method specification and API registration, and verifies unchanged native
sources, shape comments, ASCII, line lengths and local links. Logs are
`build/probability_plot_*_tests.log` (not tracked). All 909 generated artifacts
passed the pipeline consistency check; its log is `build/probability_plot_check.log`.

No full FPM build or numerical suite was run for this bounded interface change.
The relevant native probability-plot and transform paths are covered by the
focused tests; the full suite remains a final-state pre-merge/release check.


### Power-transform fitting and likelihoods (2026-12-02)

The [eleven transform adapters](../../docs/power_transform_c_api.md) expose
Box-Cox/Yeo-Johnson fits, vector likelihoods, column reductions, power grids
and normality optimizers through api.power_transform. All four native source
files are unchanged. The bridge documents 24 array declarations, including
private validation helpers; eleven public procedures have checked structured
contracts and [generated shape tables](../../docs/power_transform_bridge_shapes.md).
No generator/runtime extension or dependency was introduced.

All seven focused test methods passed in checked and optimized builds using
GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Public installed SciPy functions provide independent
likelihood, transform and optimizer-objective references. Column reductions
and power grids agree with scalar calls; per-column propagation/omission,
rejected NaNs, empty axes/powers, numerical endpoints and the all-zero
Yeo-Johnson convention are covered. Native/C equality covers all eleven calls,
including the native Yeo-Johnson negative-infinity result for a NaN power.
That convention is documented rather than changed in the wrapper.

C11/C++17 clients exercised all eleven symbols, empty arrays with valid dummy
storage, and invalid extents. Other checks cover safe fit/search subsets,
method/NaN-policy IDs, brackets, native output-length guards, layouts, aliases
and caller-buffer identity. Existing native power-transform reference and
child-process error tests also passed in both profiles. Their temporary copies
import the actual scifort_power_transform provider instead of the broad
scifort_stats facade; no existing tracked test was modified.

Focused Windows mode compiled missing native/interface modules in official
dependency order against matching completed native-library caches. The two
profiles ran in separate processes. Checked flags were
`-O0 -g -fcheck=all -fbacktrace`; optimized flags were `-O3`. Both also used
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C clients used `-std=c11` or `-std=c++17` with `-Wall -Wextra -Werror`.

Exact CMD validation commands (baseline cache names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_power_transform_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_power_transform_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Without the baseline variable, the same test builds both complete current
libraries. Reuse caches only when their native executable code is known to
match. Focused mode instantiates the changed generated group; it does not build
the complete current DLL. The closure increased from 611 to 613 sources,
adding only the bridge and its generated module. Static review preserves every
existing Python class/specification and API registration and verifies unchanged
native sources, shape comments, source ASCII, line lengths and local links.
All 913 generated artifacts passed the pipeline consistency check. Logs are
`build/power_transform_*_tests.log` and `build/power_transform_check.log`
(not tracked).

No full FPM build or numerical suite was run for this bounded interface change.
Focused tests cover the new calls and their native transform dependencies;
the full suite remains a final-state pre-merge/release check. Higher-rank,
arbitrary-axis, keepdims and all-elements likelihood reductions remain native
Fortran capabilities beyond this interface batch.


### Multidimensional power-transform likelihoods (2026-12-02)

The [multidimensional guide](../../docs/power_transform_nd_c_api.md) documents
rank-1 through rank-15 Box-Cox/Yeo-Johnson reductions through two flat-buffer
C symbols. The PowerTransforms facade adds boxcox_llf_nd and yeojohnson_llf_nd
with NumPy axes, keepdims, all-elements reductions and shaped caller outputs.
The eleven older generated methods and all four native source files remain
unchanged. The new bridge documents all 14 array declarations across five
procedures, including private helpers; two public structured contracts have
[generated tables](../../docs/power_transform_nd_bridge_shapes.md).

Seven focused test methods cover every rank and axis, both keepdims settings,
all-elements reductions, empty reduced/retained extents, NaN policies, invalid
ranks/options/counts, integer overflow and raw negative-extent canaries.
Independent slicing uses installed public SciPy functions. The exact
zero-variance singleton endpoint is checked separately: SciPy 1.15.3 can
leave a finite Box-Cox log-variance residue where SciFort returns infinity.
No numerical tolerance or native algorithm was changed. Native/C comparisons
exercise both families over all ranks, axes and keepdims settings. C11/C++17
clients exercise both new symbols, empty arrays and overflow rejection.

Tests also cover packing, endianness, read-only/strided inputs, output identity,
original-input alias detection and Python type/shape errors. All seven prior
power-transform test methods are rerun, including all eleven old calls,
independent objectives, native reference/error regressions and C/C++ clients.
The actual Scifort constructor is checked with a symbol-registration stand-in;
focused mode otherwise instantiates the changed facade against a compiled DLL.

Exact CMD validation commands (baseline names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_power_transform_nd_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_power_transform_nd_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The profiles use separate processes and matching completed native caches;
without the baseline variable the test builds both complete current libraries.
Checked flags are `-O0 -g -fcheck=all -fbacktrace`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
C/C++ clients use `-std=c11`/`-std=c++17` and `-Wall -Wextra -Werror`.
The focused scope covers changed adapters, their native dependencies and
Python registration; it does not build the complete current DLL or run the
full FPM suite. A full final-state pre-merge/release run remains required.

Static review preserves every earlier generated class/method and all eleven
transform specifications. The source closure grows from 613 to 615 files,
adding only the bridge and generated module; distribution families and other
array groups are unchanged. Source ASCII, standard line lengths, Markdown
links and diff whitespace are checked. Logs are retained locally under
`build/power_transform_nd_*` and are not tracked.

All seven methods passed in each final checked and optimized run using GNU
Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, NumPy 2.2.6
and SciPy 1.15.3. All 917 generated artifacts passed the pipeline consistency
check. No full FPM build/test or complete current DLL build was run.


### Generated multidimensional reduction facades (2026-12-02)

Both power-transform multidimensional methods are now generated from the
[opt-in reduction policy](../../tools/cabi_generator/README.md#opt-in-multidimensional-reduction-facades).
The public PowerTransforms class inherits them for compatibility. The new
_reductions.py helper factors the existing NumPy shape/axis/packing logic;
the shared _runtime.py, thirteen raw method specifications, native numerical
sources, all C symbols, source closure and interface coverage remain unchanged.
Only the opted-in generated group changes its base class and adds metadata
and convenience methods. The two public convenience signatures are preserved.

The generator fixture uses differently named weighted sums and compares every
supported axis/all-elements reduction with NumPy sum, including keepdims,
empty arrays, negative axes, packing, result shapes, scalar output objects,
aliases, invalid options and overflow before allocation. Its native fixture
is compiled with bounds checks and optimization. Policy tests reject unknown
or colliding methods, wrong roles/types/dimensions, unsupported conversions,
invalid ranks and result-capacity mismatches. Opt-out tests verify no helper
artifact or raw specification/runtime change for an ordinary array group.

Exact CMD verification commands (baseline names are checkout-specific):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_power_transform_nd_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_power_transform_nd_c_api.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The existing seven power-transform checks also exercise the generated-method
registration and rerun all seven prior transform interface methods, native
reference/error regressions and C11/C++17 clients. The two matching baseline
profiles run in separate processes. Checked Fortran flags are
`-O0 -g -fcheck=all -fbacktrace`; optimized flags are `-O3`, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface -shared -fPIC`.
The independent sum fixture uses the same checked/optimized levels with
`-std=f2018 -Werror=implicit-interface -shared -fPIC`.
C clients use `-std=c11`/`-std=c++17 -Wall -Wextra -Werror`.

The generator is an isolated executable tool; its entire test suite and the
opted-in group's native/Python integration cover this bounded change. No full
FPM build/test or complete current library build is performed. The full
numerical suite remains a final-state pre-merge/release check. Local logs are
`build/reduction_all_generator_tests.log`,
`build/reduction_metadata_checked_tests.log`,
`build/reduction_metadata_optimized_tests.log` and
`build/reduction_metadata_check.log` (not tracked).

All 104 generator tests passed, including the new independent checked/optimized
sum fixture and the existing compiled C/Python generator fixtures. The seven
power-transform integration methods passed in each checked and optimized run,
using GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. No numerical tolerance was changed.

All 918 generated artifacts passed the final pipeline consistency check.


### Axis-aware continuous likelihoods (2026-12-02)

The [multidimensional likelihood guide](../../docs/continuous_likelihood_nd_c_api.md)
adds 218 descriptor-free C reductions for log-likelihood and NNLF over all
109 continuous families. The generated api.likelihood_nd group exposes raw
flat-buffer calls and shaped NumPy methods with axes, keepdims and scalar
model parameters. Existing api.likelihood vector methods, their native kernels,
all prior generated classes/specifications and C symbols remain unchanged.
Native parameter names are retained, including mu_shape and k; the guide
lists every family's parameter order and documents SciPy naming differences.
Axis reduction is labeled a SciFort extension.

The bridge has 218 reviewed public structured contracts and three private
helpers. All 880 array declarations and scalar dummies have FORD comments;
minimum sizes, zero extents, exact capacities and dependent shapes are
specified. Private parameter buffers have exact family-dependent lengths
from the local 109-entry parameter-count table. Products are checked before
multiplication or indexing. The [generated shape tables](../../docs/continuous_likelihood_nd_bridge_shapes.md)
check public lengths against the manifest. No native distribution/likelihood
procedure is changed.

Independent installed SciPy logpdf sums and unchanged native vector calls
cover every family/method, all rank-three axes and both keepdims settings.
Selected families with differing shape parameters exercise ranks 1 through
15 and every axis, including non-singleton final dimensions. All families
cover empty reduced/retained extents, invalid scales, NaN/infinite observations,
raw rank/count/option errors, integer overflow and negative-length canaries.
Native signed zeros are preserved even for empty slices with invalid models.
Python checks cover layouts, aliasing, scalar outputs, defaults and result
metadata. Native Fortran comparisons cover all 218 symbols against public
vector functions, including every rank-two axis/keepdims choice, NaN,
infinity, invalid scale and empty signed zero. C11/C++17 clients cover all
symbols. Additional clients independently check SciPy numerical values,
valid dummy storage for empty slices, signed zero and untouched zero-count
result buffers. All nine prior continuous interface methods are also exercised.

Exact CMD checks (baseline cache names are checkout-specific):

```bat
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_continuous_likelihood_nd.py -v
python -m unittest discover -s bindings/python/tests -p test_continuous_likelihood_nd.py -k c_cpp_numerical_empty_contracts -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_continuous_likelihood_nd.py -v
python -m unittest discover -s bindings/python/tests -p test_continuous_likelihood_nd.py -k c_cpp_numerical_empty_contracts -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The additional C numerical/empty client test was added during review after
the initial eight-test runs started; it is checked separately in each profile
without repeating the other test methods. Future full discovery includes all
nine methods, so a separate filtered run is unnecessary then.

Matching completed native caches are reused in focused Windows mode. Changed
adapters and missing interface dependencies compile in official dependency
order in separate checked/optimized processes. The new group is instantiated
against the current focused DLL; old vector-interface regressions link/use
the matching complete native cache. Constructor registration uses a symbol
stand-in, not a complete current DLL. With no baseline variable the harness
builds both complete current libraries.

Checked flags are `-O0 -g -fcheck=all -fbacktrace`; optimized flags are `-O3`.
Shared libraries also use `-std=f2018 -fimplicit-none
-Werror=implicit-interface -shared -fPIC`. Native reference programs use their
profile's optimization/check flags. C/C++ clients use `-std=c11`/`-std=c++17`
and `-Wall -Wextra -Werror`. No numerical tolerance is relaxed.

The build closure grows from 615 to 617 sources, adding only the new bridge
and generated module, with one new array group. Numerical kernels, the shared
Python runtime, the reduction helper and generator backends are unchanged.
No full FPM suite or complete current DLL build is run for this bounded adapter
change. The full numerical suite remains a final-state pre-merge/release check.
The unchanged generator unit suite is not rerun; the complete generation
pipeline is checked. Local logs are `build/continuous_nd_*` (not tracked).

The initial eight methods passed in each checked and optimized run; the added
ninth C/C++ numerical/empty-buffer method then passed in both profiles. All
922 generated artifacts passed the final pipeline consistency check. Compiler
versions were GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), with Python
3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Static review confirmed all prior classes,
specifications, API registrations and native code are preserved; source ASCII,
standard Fortran line lengths, Markdown links and diff whitespace passed.


### Typed axis-aware discrete likelihoods (2026-12-03)

The [discrete reduction guide](../../docs/discrete_likelihood_nd_c_api.md)
adds 84 C entry points and corresponding shaped Python methods for all 21
families, with real/integer observations and log-likelihood/NNLF paths. They
join the existing likelihood_nd group; its 218 continuous methods remain
unchanged. The group now has 302 raw methods and 302 shaped methods. Existing
vector-only likelihood APIs, native parameter types, numerical kernels and
C symbols are preserved. Integer observations and integer model arguments are
range-checked before conversion. Shared Poisson-binomial p vectors have their
own independent dimension, including zero trials.

The generator adds reviewed shared_arrays metadata and infers integer inputs
from the existing native declaration. Output alias checks use original
observation/shared buffers before packing; shared vectors are copied to
satisfy the disjoint C buffer contract. The base _runtime.py remains unchanged.
The [generator guide](../../tools/cabi_generator/README.md#integer-reductions-and-shared-vectors)
records constraints and limitations. Existing continuous/power-transform
policies are unchanged. The continuous test inventory now checks its 218-method
subset rather than requiring the combined group's total to stay 218.

All 106 generator tests passed, including a generic compiled integer/shared-
vector sum fixture in checked/optimized modes. It checks independent lengths,
empty shared inputs, aliases, byte order, integer limits and invalid metadata.
Seven integration methods passed in each checked and optimized profile:
all-family independent PMF/native references, every axis/keepdims choice,
selected ranks 1-15, layouts, empty signed zeros, integer/shape/product guards,
variable/invalid probability vectors, aliases, defaults and typed failures.
C11/C++17 clients check numerical values and negative-length guards for all
84 symbols. A native Fortran program independently compares typed calls against
public generic vector routines for ordinary/empty samples, nonfinite locations
and extreme/off-lattice observations, preserving NaNs and signed zero.

All eight old discrete-vector methods are included, with their native reference
program and C/C++ clients. Because the shared reduction helper changed, selected
continuous and power-transform Python reference, empty/NaN, layout and alias
tests are also rerun. Their native implementations are unchanged, so their
unaffected standalone programs are not rebuilt solely for this helper change.

Exact CMD verification commands (baseline names are checkout-specific):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_discrete_likelihood_nd.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_discrete_likelihood_nd.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

Focused Windows mode uses matching completed native caches and compiles current
missing interface modules in official dependency order. Profiles run in
separate processes. The new group uses the current focused DLL; old vector
regressions use the matching complete native cache. Without the baseline
variable, the test builds both complete current libraries.

GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, NumPy 2.2.6
and SciPy 1.15.3 were used. Checked flags are `-O0 -g -fcheck=all -fbacktrace`;
optimized flags are `-O3`, with `-std=f2018 -fimplicit-none
-Werror=implicit-interface -shared -fPIC` for the focused libraries. C/C++ clients
use `-std=c11`/`-std=c++17 -Wall -Wextra -Werror`. Native reference callers use
their profile's check/optimization flags. No tolerance is relaxed.

The source closure grows from 617 to 619, adding only the bridge and generated
module. All old generated classes/specifications/API registration are preserved;
only the existing likelihood_nd class receives new methods. The native bridge
has 84 public contracts and three private helpers; all 344 array dummies and
all scalar dummies have FORD comments and shape/empty/capacity definitions.
Source ASCII, standard Fortran line limits, Markdown links and diff whitespace
are checked. Logs are `build/discrete_nd_*` (not tracked). No full FPM suite or
complete current DLL build is run for this bounded adapter/helper change; the
full numerical suite remains a final-state pre-merge/release check.

All 926 generated artifacts passed the final pipeline consistency check.

### High-level axis-aware likelihood facade (2026-12-03)

`api.likelihood.FAMILY_loglikelihood_nd` and `FAMILY_nnlf_nd` now cover all
130 families (260 methods), with existing keyword-only model parameters,
SciPy-style aliases and automatic discrete integer/real dispatch. They return
shaped `ArrayResult` outputs and accept `axis`, `keepdims` and `out`. Existing
vector methods retain their signatures and float results. See the
[usage and buffer guide](../../docs/likelihood_facade_nd.md). Explicitly typed
`api.likelihood_nd` methods remain available with native parameter names.

The generator emits a separate `_facades.py` mixin from reviewed reduction
metadata and explicit alias policy. Numerical kernels, C symbols, native array
constraints, `_runtime.py` and `_reductions.py` are unchanged. The focused
integration test is `test_likelihood_facade_nd.py`; the complete generator
suite also includes policy rejection and an independent renamed facade fixture.

Verification commands in CMD (baseline names are local cache identifiers):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_facades.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_likelihood_facade_nd.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_likelihood_facade_nd.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental), Python 3.13.3, NumPy 2.2.6
and SciPy 1.15.3 are used. Focused native libraries reuse matching completed
caches with `-O0 -g -fcheck=all -fbacktrace` or `-O3`, plus `-std=f2018
-fimplicit-none -Werror=implicit-interface -shared -fPIC`. Each profile has its
own process. The tests cover facade/typed agreement, existing independent
SciPy/native references, dispatch, original-buffer aliases, layouts, empty
results and vector compatibility. No full FPM suite is run for this bounded
Python change; the final-state pre-merge/release numerical check still applies.
Local logs are `build/likelihood_facade_*` and are not tracked.

The generator suite passed 109 tests; the final focused facade run passed four
tests, including the additional independent emission fixture. All five
integration methods passed in both checked and optimized profiles, and every
new guide example ran against the optimized focused library. Generation and
the consistency check passed for all 927 artifacts. Syntax/ASCII, local links,
diff whitespace and unchanged native/raw/runtime artifacts were checked.

### Axis-aware censored likelihoods (2026-12-03)

`api.censored.FAMILY_loglikelihood_nd` and `FAMILY_nnlf_nd` cover all 109
continuous families (218 methods). Exact, left, right and paired interval
groups may have independent reduced lengths and matching retained shapes.
They support ranks 1-15, NumPy axes, keepdims, omitted/empty groups and caller
outputs, while calling the existing vector kernels. The raw `api.censored_nd`
group exposes the 218 corresponding C adapters. Existing vector methods and
the ordinary likelihood reduction interfaces remain unchanged. See the
[usage and buffer contract](../../docs/censored_nd_c_api.md).

Focused CMD verification commands (baseline names are local cache identifiers):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_censored_reductions.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_censored_nd.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_censored_nd.py -v
set SCIFORT_SPECIAL_BASELINE=
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

The focused integration setup compiles only the new bridge and generated module
against matching completed native caches. GNU Fortran/GCC/G++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 are used. Checked
Fortran flags are `-O0 -g -fcheck=all -fbacktrace`; optimized flags are `-O3`,
plus `-std=f2018 -fimplicit-none -Werror=implicit-interface`. Shared libraries
also use `-shared -fPIC`; native callers use the profile flags and both module
directories. C/C++ clients use `-std=c11`/`-std=c++17 -Wall -Wextra -Werror`.
The native caller is [test_censored_nd_c_api.f90](../../test/test_censored_nd_c_api.f90).
No distribution kernels or existing shared runtime changed, so unrelated FPM
tests were not rerun. The full numerical suite remains the final-state
pre-merge/release check. Local logs are `build/censored_nd_*` (not tracked).

The final generator suite passed all 113 tests, and the final focused protocol
run passed three tests. An initial existing opaque-handle concurrency test hit
a checked-runtime recursion error; its isolated rerun and the final full
generator rerun passed. Five integration methods passed in each profile;
the additional empty-extent/overflow guard method passed separately against
the same compiled libraries, giving six distinct checks per profile. These
include independent all-family SciPy references, exact native-vector agreement,
C11/C++17 numerical/guard calls for all 218 symbols and the native Fortran caller.
The guide examples also ran against the optimized focused library.

Generation and consistency checks passed for all 932 artifacts. All prior
generated classes, runtime files, coverage records and source ordering were
preserved. The native closure grows from 619 to 621 sources, adding only the
bridge and generated adapter. Review checked 218 public contracts, 2,422 array
dummy shape comments, source ASCII/line limits, documentation links and diff
whitespace. Existing censored vector procedure bodies/signatures are unchanged.


## Batched bounded fits

`api.fit.FAMILY_batch` fits independent sample slices for all 130 families;
`api.fit.FAMILY_censored_batch` also accepts independently sized censoring groups
for 109 continuous families. These methods return `BatchFitResult`, with
parameters on the last axis and separate shaped optimizer/adapter diagnostics.
Individual failed fits do not stop later slices. Bounds and controls are shared;
guesses may be shared or per-slice. Integer discrete observations select the
integer adapter with checks before conversion. See
[Batched bounded fitting](../../docs/fit_batch_c_api.md) for examples and the
complete native/C/Python contract.

Run the focused integration tests with:

```text
python -m unittest discover -s bindings/python/tests -p test_fit_batch.py -v
```

They exercise checked and optimized builds, all 239 public methods and the
21 integer partners, exact vector agreement, independent discrete likelihoods,
normal optima, ranks/axes/layouts, empty batches, per-slice failures, native
shape checks and C11/C++17 calls to all 260 symbols. Existing numerical kernels
are unchanged; unrelated module tests do not need repeating for this batch.

Validation for this batch used GNU Fortran/GCC/G++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Newly compiled
batch adapters were linked against the unchanged numerical library in both
`-O0 -g -fcheck=all -fbacktrace` and `-O3` configurations, also using
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. The six focused tests
passed in both configurations; the final multidimensional-layout and overflow
client checks also passed separately against those compiled libraries.
The public Scifort registration test passed separately as well.
The 116 generator tests passed with:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json
```

The pipeline regenerated and checked 937 artifacts. The read-only check was:

```text
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
```

Previous generated raw classes,
existing vector fitting method bodies and shared Python runtimes were checked
for unchanged behavior/content. ASCII, free-form line lengths, local links and
the diff were checked. The full `fpm test` suite was not rerun for these
bounded interface changes; the repository's final pre-merge suite rule remains
applicable.


## Shaped sampling

All 130 `api.sampling.FAMILY_nd(state, size=None, *, ..., out=None)` methods
accept broadcast parameter arrays. `size` may be an integer or tuple; omitting
it infers the broadcast shape. Output rank is zero through fifteen. Draws visit
the output in Fortran order through the supplied stream, preserving vector
sampling values and state advancement. Poisson-binomial puts its Bernoulli
trial dimension last in Python. Existing vector methods are unchanged.
See [Shaped sampling](../../docs/sampling_nd_c_api.md) for examples, output
validation, probability shapes and the native/C buffer contract.

```text
python -m unittest discover -s bindings/python/tests -p test_sampling_nd.py -v
```

The focused suite compares every family with existing vector calls and final
state, tests broadcasting, layouts, inferred/scalar/empty shapes, ranks 0-15,
invalid parameters, original-buffer aliases and explicit state ownership. It
also checks all C symbols through C11/C++17 clients and a native Fortran client.
The existing numerical samplers are unchanged.

Validation on 2026-12-03 used GNU Fortran/GCC/G++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. The new bridge and
C module were compiled against the unchanged numerical baseline in both
`-O0 -g -fcheck=all -fbacktrace` and `-O3` modes, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. All five initial
Python integration tests passed in each mode; the added C11/C++17/native client
test passed against both compiled libraries. The documentation's Python example
also ran successfully in both modes. The full 119-test generator suite passed:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
```

Old vector method bodies, existing policy subtrees and shared Python runtimes
were checked for unchanged content. Local links, source ASCII/line lengths and
the diff were checked. The full `fpm test` suite was not rerun for these bounded
interface changes; the repository's final pre-merge suite rule still applies.

The complete pipeline regenerated and checked 942 artifacts, including the
625-source native closure and the new header, coverage report and shape table:

```text
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
```

Every previous generated raw interface class was unchanged; only `Sampling_nd`
and its API registration were added.


## Batched distribution summaries

`api.summary` provides 28 named methods for existing means, variances,
covariances and entropies across twelve multivariate families. Leading batch
axes broadcast; vector and matrix event axes stay last. All methods return
`ArrayResult` with shaped output arrays, including separate paired outputs for
normal-inverse-gamma moments. Optional output dictionaries support aligned,
writable, contiguous C/Fortran arrays. Count/sum guards run before numerical
evaluation, while native numerical NaNs remain successful per-column results.
See [Batched distribution summaries](../../docs/summary_batch_c_api.md) for the
method inventory, domains, shape contracts and C layout.

```text
python -m unittest discover -s bindings/python/tests -p test_summary_batch.py -v
```

The eight focused tests passed in both checked (`-O0 -g -fcheck=all -fbacktrace`)
and optimized (`-O3`) builds with GNU Fortran/GCC/G++ 17.0.0 20260510
(experimental), using `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
New adapter modules were linked against unchanged numerical baselines. Python
3.13.3, NumPy 2.2.6 and SciPy 1.15.3 supplied shape handling and independent
reference checks. Tests cover all 28 methods, exact existing native/C behavior,
SciPy summaries, broadcast matrices, mixed valid/invalid slices, empty batches,
caller outputs, count overflow, alias guards, all C symbols through C11/C++17,
and native Fortran clients. Matrix-family coverage includes square-matrix events,
independent matrix-normal covariance dimensions, broadcasting, singular PSD
entropy, infinite Student t degrees of freedom and undefined Wishart moments.
The full `fpm test` suite was not rerun for these
bounded interface changes; the final pre-merge suite rule still applies.

The documentation example passed against both compiled builds. All 124 generator
tests passed, including real/integer/complex cube-input clients. Regeneration
produced and checked 951 artifacts and a 629-source build closure. Run generator regressions
and regenerate/check the complete artifact set with:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
```

The `Summary_batch` raw group adds the eleven matrix-family methods. Existing
method specifications, other raw interface classes and shared Python runtimes
are unchanged. The summary packing helper now moves both matrix event axes before
the flattened batch axis; vector packing retains its previous order.

## Batched vector and matrix densities

`api.density` provides twelve PDF/log-PDF methods for Wishart, inverse-Wishart,
matrix-normal, matrix t, multivariate normal and multivariate Student t. Leading
batch axes broadcast independently over evaluation points and model parameters;
vector or matrix event axes stay last. Outputs use `ArrayResult` with a `value`
array, supporting exact-shape native float64 C/Fortran-contiguous output buffers.
The original family methods and numerical kernels remain unchanged.

```python
values = api.density.multivariate_normal_logpdf(
    x=[[[0., 0.]], [[1., 2.]]], mean=[[0., 0.], [1., 1.], [2., 2.]],
    cov=[[1., 0.], [0., 1.]])
assert values.outputs['value'].shape == (2, 3)
```

Model mean/covariance/spread arrays are explicit; Student t degrees of freedom
default to one. Supported `allow_singular` options accept Boolean scalars or
arrays and default to false. Student t log-PDF preserves its native permission
for singular shapes without that option. Matrix t requires finite positive df;
only multivariate Student t accepts positive infinity as a normal limit.
See the [full contract](../../docs/density_batch_c_api.md) for all twelve methods,
domains, singular conventions, aliases, empty extents, capacities and C layouts.

Focused validation uses:

```text
python -m unittest discover -s bindings/python/tests -p test_density_batch.py -v
python -m unittest discover -s bindings/python/tests -p test_summary_batch.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
```

Five density tests and all eight summary regression tests passed with both
checked (`-O0 -g -fcheck=all -fbacktrace`) and optimized (`-O3`) GNU Fortran
17.0.0 20260510 (experimental) builds. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`; C11/C++17 callers use
`-Wall -Wextra -Werror`. Focused modules were linked against unchanged numerical
baselines on Windows. Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 provided the
Python and independent reference checks. That SciPy version lacks matrix t,
so its scalar Student t reduction and exact native rectangular calls are tested.
The full `fpm test` suite was not rerun for these bounded interface changes;
the final pre-merge full-suite rule remains applicable.

All 125 generator tests passed. The complete pipeline generated and checked
956 artifacts and a 631-source build closure. Density examples passed in both
build profiles; the aggregate public header passed C11/C++17 syntax checks.
The compatibility audit preserved existing raw classes, summary specifications,
summary signatures and numerical sources. New Fortran ASCII/line limits,
reviewed shapes, local links and diff whitespace were checked.

## Batched simplex, count, table and directional densities

The twelve additional `api.density` methods cover Dirichlet, multinomial,
Dirichlet-multinomial, multivariate hypergeometric, random-table and von
Mises-Fisher PDF/PMF and logarithmic evaluation. Together with the matrix/vector
methods this gives 24 methods across twelve families. They use the same
unmodified event/batch generator protocol and packing runtime.

```python
# Full or shortened simplex points broadcast against concentration vectors.
values = api.density.dirichlet_logpdf(
    x=[[[.2, .3]], [[.3, .4]]], alpha=[[1., 2., 3.], [2., 3., 4.]])
assert values.outputs['value'].shape == (2, 2)

# A rectangular integer table remains one event.
values = api.density.random_table_pmf(
    x=[[[1, 1, 0], [0, 1, 2]], [[0, 1, 1], [1, 1, 1]]],
    row=[2, 3], col=[1, 2, 2])
assert values.outputs['value'].shape == (2,)
```

Inputs preserve native real versus integer types. Whole-batch count guards
protect the existing C trial/draw bounds and hypergeometric native integer sums;
overflow rejection leaves caller outputs unchanged. The table kernel's own
bounded sums retain numerical NaN/zero-mass behavior. See the
[complete contract](../../docs/categorical_density_batch_c_api.md) for point
lengths, shapes, invalid counts, zero totals, direction norms, tails and C layout.

Seven focused integration tests passed in checked and optimized GNU Fortran/GCC/
G++ 17.0.0 20260510 (experimental) builds on Windows, with Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Tests cover all 24 methods, exact native/C agreement,
SciPy values, broadcast layouts, shortened simplex points, distinct invalid-count
semantics, zero totals, log-mass underflow, accepted `INT_MAX-1` counts, rejected
excessive sums and `INT_MIN`, output aliases and C11/C++17/native clients.
The flags and integration command are those listed in the preceding section.
The five focused event-protocol tests and the new manifest's independent
`--check` also passed:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_summary_facades.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/generate.py bindings/cabi_config/categorical_density_batch.json --check
```

The generator/runtime implementations and numerical kernels were unchanged, so
the unchanged generator-wide and numerical test suites were not repeated. The
full pre-merge test requirement still applies. Catalog validation computed one
complete pipeline artifact plan, generated changed files, then read back every
output and compared it with that plan; source hashes were also compared with
the generated build closure. It did not perform a second full `pipeline --check`
computation. The standard pipeline commands above remain available for an
independent full regeneration/check.

This validation read back all 960 pipeline artifacts and verified all 633 source
hashes. The documentation examples passed in both build profiles, and the
aggregate public header compiled as C11 and C++17 with warnings treated as errors.
The compatibility audit, source ASCII/line checks, local links and diff
whitespace checks also passed.

## Parameter-batched multivariate sampling

`api.multivariate_sampling` draws once per broadcast parameter set across eleven
families: Dirichlet, multinomial, multivariate hypergeometric, random table,
von Mises-Fisher, multivariate normal/t, Wishart, inverse-Wishart and matrix
normal/t. This is a SciFort extension. Event axes are trailing in Python;
extra batch axes can request repeated draws for each model. All parameters are
explicit. Existing single-parameter `api.FAMILY.rvs_array` calls remain available.

```python
import numpy as np

state = api.rng(12345)
result = api.multivariate_sampling.multinomial(
    state, n=[[5], [7]], p=[[.2, .3, .5], [.5, .3, .2], [.3, .4, .3]])
assert result.outputs['samples'].shape == (2, 3, 3)
assert np.all(result.outputs['draw_status'] == 0)
np.testing.assert_array_equal(result.outputs['samples'].sum(axis=-1), [[5, 5, 5], [7, 7, 7]])
```

Each result contains `samples` and `draw_status`. Check every draw status;
the batch's call status can be zero while individual draws fail. Later slices
still run, and state consumption matches sequential native calls in Fortran
batch order. Integer sample families return native `intc`, without conversion
to floating counts. Shape/count/state rejection precedes drawing; the native
numerical kernels and RNG algorithms are unchanged.

See the [complete contract](../../docs/multivariate_sampling_batch_c_api.md)
for method signatures, broadcasting, state ownership, per-draw failures,
integer bounds, caller buffers and descriptor-free C layout.

Focused validation uses GNU Fortran/GCC/G++ 17.0.0 20260510 (experimental),
Python 3.13.3 and NumPy 2.2.6 on Windows. Checked compilation uses
`-O0 -g -fcheck=all -fbacktrace`; optimized compilation uses `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The native/C/C++ integration checks cover all eleven interfaces; C11/C++17
clients also use `-Wall -Wextra -Werror`.

CMD commands for the focused integration tests against the two existing local
numerical baseline builds are:

```bat
set PYTHONPATH=bindings/python
set SCIFORT_SPECIAL_BASELINE=build/python-bindings/8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_multivariate_sampling_batch.py -v
set SCIFORT_SPECIAL_BASELINE=build/python-bindings/a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_multivariate_sampling_batch.py -v
set SCIFORT_SPECIAL_BASELINE=
```

The baseline paths are local build-cache identifiers, not portable requirements.
Without that variable the test builds the complete current library in both
profiles. The new manifest can be independently checked with:

```text
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/generate.py bindings/cabi_config/multivariate_sampling_batch.json --check
```

Numerical kernels, existing interfaces and generator/runtime implementations
are unchanged. The focused checks cover the affected paths; unchanged numerical
modules and generator-wide tests do not need repeating for this batch. The
full-suite requirement before a release or merge still applies.

All eight focused integration tests passed in both profiles, including the
documentation examples, all eleven native/C comparisons and final RNG snapshots.
The compiler was `C:\equation\bin\gfortran.EXE` with the version above. The new
manifest's independent `--check` passed, and the aggregate header compiled as
C11 and C++17 with warnings treated as errors. Complete catalog validation
computed one artifact plan, generated changed files and read back all 964
artifacts against that plan; all 635 source hashes matched the build closure.
This was not a second independent full `pipeline --check` computation. The
compatibility audit preserved existing raw classes and generated facades;
source ASCII/line limits, reviewed shapes, local links and diff whitespace
were checked.

## Batched multivariate probabilities and box diagnostics

`api.probability` adds five explicit-state operations: `normal_cdf`,
`normal_logcdf`, `t_cdf`, `normal_box` and `t_box`. Vector/matrix event axes
are last; leading parameter and point axes broadcast. Results contain per-point
values and statuses, with native error estimates and sample counts for box
calls. Caller-owned outputs and empty batches are supported. One stream advances
in Fortran batch order, matching sequential native calls exactly.

These methods are SciFort extensions around existing numerical kernels. A
successful call status means all slices were processed; inspect each point's
status. A successful box status does not guarantee the requested error target
was reached. CDF/log-CDF methods retain their existing native limitations.
See the [complete contract and examples](../../docs/multivariate_probability_batch_c_api.md)
and [reviewed native array shapes](../../docs/multivariate_probability_batch_bridge_shapes.md).

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_probability_batch.py -v
fpm test --profile debug --target test_multivariate_probability_batch
```

## Batched multivariate fitting and marginal parameters

`api.multivariate_parameters.normal_fit(data, fixed_mean=None, fixed_cov=None)`
fits row observations with trailing data shape `(observations, variables)`.
Fixed means/covariances broadcast with leading data batches. Covariance uses
the native maximum-likelihood divisor and is centered on the fixed mean when
one is supplied. `normal_marginal` and `t_marginal` accept broadcast zero-based
integer index lists and retain requested order and lower-triangle semantics.

These SciFort extension methods return named parameter arrays and per-slice
native `point_status`, accepting caller-owned outputs and empty batches.
Fitting retains native partial failure results; failed marginal slices return
NaNs. Existing single-point interfaces and numerical kernels are unchanged.
See the [full contract and examples](../../docs/multivariate_parameters_batch_c_api.md)
and [reviewed native shapes](../../docs/multivariate_parameters_batch_bridge_shapes.md).

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_multivariate_parameters_batch.py -v
fpm test --profile debug --target test_multivariate_parameters_batch
```

## Poisson-binomial and normal-inverse-gamma parameter batches

`api.poisson_binom_batch` broadcasts trailing trial vectors with observations,
support shifts and quantile probabilities. It provides PMF/log-PMF, CDF/SF and
their logarithms, PPF/ISF, and `logpmf_derivative_p` with a trailing trial-axis
score. `api.normal_inverse_gamma_batch` broadcasts joint `pdf`/`logpdf` inputs
and draws paired `x`/`s2` samples with explicit state and optional complete `size`.

All twelve SciFort extension methods retain native numerical behavior and
return named arrays plus per-point NaN flags. Empty batches, original-input
alias checks and caller-owned outputs are supported. Paired draws consume the
same stream in Fortran batch order as sequential native calls. The reviewed
batch packer is shared with the multivariate parameter facade; numerical
kernels, existing interfaces and generated runtime code are unchanged.
See the [contract and examples](../../docs/distribution_batch_c_api.md) and
[reviewed shape tables](../../docs/distribution_batch_bridge_shapes.md).

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_distribution_batch.py -v
python -m unittest discover -s bindings\python\tests -p test_multivariate_parameters_batch.py -v
fpm test --profile debug --target test_distribution_batch
```

## Distribution scores

`api.score` broadcasts fifteen native log-density/log-mass derivative routines:
noncentral F, t and chi-square; Skellam; Fisher and Wallenius noncentral
hypergeometric; Gauss hypergeometric, generalized hyperbolic/inverse Gaussian,
normal inverse Gaussian, Landau, three Kolmogorov families and Irwin-Hall.
Results contain the log value, named parameter/observation
derivatives and `point_status`. These methods are SciFort extensions and use
standardized/unshifted native coordinates. See the
[contracts, limits and examples](../../docs/score_batch_c_api.md) and
[checked shape table](../../docs/score_batch_bridge_shapes.md).
The raw generated group is `api.score_batch`.

`api.score.aggregate` provides summed log-likelihood gradients for all 130 native
families. It returns NumPy vectors, preserves optional defaults and supports
integer observations and caller-supplied `out=` arrays. The
[aggregate score guide](../../docs/aggregate_scores_c_api.md) lists component
order, all family methods and C buffer contracts. Its raw generated group is
`api.aggregate_scores`.

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test*score_batch.py -v
```


## QMC array utilities

`api.qmc` exposes scaling, four discrepancies, iterative centered-discrepancy
updates, geometric discrepancies, van der Corput sampling, random-CD and Lloyd
optimization. Points use mathematical shape `(n,d)`; optimizers return a
separate `optimized` array and leave inputs unchanged. Random routines use
`api.rng(...)` explicitly. See the [QMC contract](../../docs/qmc_c_api.md) for
method IDs, shapes, state replay, empty requests, status codes and examples.

## Persistent QMC engines

`api.qmc_engine_owner(method, d, state, **options)` creates an owning Sobol,
Halton or Latin-hypercube engine. Pass an explicit `api.rng(...)` stream and use
`close()` or a context manager. Methods include `random(n)`, Sobol
`random_base2(m)`, `reset()` and Sobol/Halton `fast_forward(n)`.
See [persistent QMC contracts](../../docs/qmc_engines_c_api.md) for supported
options, memory layout, counter limits and reset/RNG semantics. The separate
`api.qmc` group provides stateless QMC array utilities.


## QMC distribution and Poisson-disk owners

`api.qmc_multinomial(pvals, n_trials, state)`, `api.qmc_normal(mean, state,
...)` and `api.poisson_disk(d, state, ...)` create context-managed persistent
samplers. All support `random(n)`, reset and close. Disk draws may be short;
`fill_space()` returns remaining newly accepted points. The low-level
`api.qmc_sampler` also provides C-int interval mapping. See
[QMC sampler contracts](../../docs/qmc_samplers_c_api.md) for covariance roots,
shapes, explicit RNG replay, numerical limits and boundary compatibility.


## Airy and Bessel zero results

`api.airy_zeros`, `api.bessel_zeros` and `api.complex_bessel_zeros` provide
14 generated interfaces for known-size allocated native results. Pass the
requested count `nt`; Python infers exact output lengths. Optional `out=`
supplies typed caller-owned buffers. See [zero interfaces](../../docs/special_zeros_c_api.md)
for root/companion names, the Y0 derivative-sign convention, complex layout,
count limits and failure-preserving copies.

## Airy values and Bessel derivatives

`api.airy_values` adds real scalar/bulk scaled Airy values and Airy integrals,
plus complex scaled Airy arrays. `api.bessel_derivatives` and
`api.complex_bessel_derivatives` provide paired real/complex derivative arrays;
real scalar calls are also available. Derivative order `n` defaults to 1 and
`out=` accepts caller-owned buffers. See [value/derivative contracts](../../docs/special_values_c_api.md)
for shapes, scaling, signed integral limits, branch conventions and status codes.

## Complex Bessel and Hankel values

`api.complex_bessel_values` provides paired arrays for complex J/Y/I/K and
scaled variants, including the native `jn` alias. `api.hankel_values` and
`api.complex_hankel_values` add Hankel values, scaled values and derivatives
for real and complex arguments. All return complex128 results, support empty
inputs and accept `out=` buffers. See [cylindrical value contracts](../../docs/cylindrical_values_c_api.md)
for paired shapes, derivative defaults, scaling, branch and endpoint conventions.

## Spherical and Riccati-Bessel results

`api.spherical_bessel_values` provides real scalar and paired-array j/y/i/k
functions; `api.complex_spherical_bessel_values` provides complex paired arrays.
The Boolean `derivative` option defaults to false. `api.riccati_bessel` returns
values and derivatives for orders zero through highest order `n`, deriving exact
n+1 buffer lengths. See [spherical contracts](../../docs/spherical_values_c_api.md)
for integer input arrays, native endpoints, output order and buffer/error behavior.

## Elliptic-function values

`api.legendre_elliptic_values` exposes real scalar and paired-array complete/
incomplete integrals. `api.carlson_elliptic_values` and
`api.complex_carlson_values` provide real scalar/bulk and complex bulk symmetric
forms. `api.jacobi_elliptic_values.ellipj` and `ellipj_array` return sn, cn, dn
and unwrapped amplitude together. See [elliptic contracts](../../docs/elliptic_values_c_api.md)
for the m parameter, radians, native domains, principal values and output buffers.

## Orthogonal-polynomial evaluation

`api.polynomial_values` provides scalar and paired-array evaluation for 16 real
families; `api.complex_polynomial_values` provides the 14 families with native
complex support. Degree arrays contain integers. Associated Laguerre retains
argument order `(x,n,k)` and Python default `k=0`, uniform across a batch.
See [polynomial contracts](../../docs/polynomial_values_c_api.md) for parameters,
normalizations, shifted forms, degree limits and output buffers.

## Legendre and spherical-harmonic values

`api.associated_legendre_values` provides real Legendre/Ferrers values,
associated and spherical functions, derivatives, P tables and Q sequences.
Spherical harmonics have complex outputs. `api.complex_associated_legendre_values`
provides the native complex-argument Legendre and associated-Legendre variants;
a complex evaluation point is passed as a length-one array.

See [Legendre and harmonic contracts](../../docs/associated_legendre_c_api.md)
for derivative axes, signed-order indexing, branch conventions, normalization,
integer safety limits and caller-owned buffers.

## Parabolic-cylinder and complex hypergeometric functions

`api.parabolic_cylinder_values` provides scalar and paired-array D/V/W values
and first derivatives, plus raw checked sequence methods.
`api.parabolic_cylinder_sequences` computes sequence buffer lengths for
`pbdv_seq`, `pbvv_seq` and complex `pbdn_seq`, including caller-owned outputs.
`api.complex_hypergeometric_values` adds scalar-point and paired-array
`hyp0f1`, `hyp1f1` and `hyp2f1` with real parameters and complex arguments.
Existing real hypergeometric interfaces remain available through `api.special`.
See [the contracts and examples](../../docs/cylinder_hypergeometric_c_api.md)
for sequence ordering, length rules, domains, layout and status behavior.

## Kelvin and Mathieu functions

`api.kelvin_values` provides scalar/array Kelvin values and derivatives,
combined complex values, all eight individual zero sequences and the combined
eight-sequence call. `api.mathieu_values` provides scalar/paired characteristic,
angular and modified/radial values, with native coordinate derivatives.
`mathieu_even_coef` and `mathieu_odd_coef` return `coeff` plus `n_coeff`;
`coeff[:int(n_coeff)]` is the native coefficient sequence, with spare capacity
zero-filled. The optional buffer capacity defaults to 256.
See [Kelvin and Mathieu contracts](../../docs/kelvin_mathieu_c_api.md) for
coordinate units, coefficient capacity queries, integer guards and examples.

## Spheroidal and ellipsoidal functions

`api.spheroidal_values` provides scalar/paired prolate and oblate characteristic,
angular and radial functions, with coordinate derivatives and supplied-
characteristic-value variants. `api.spheroidal_sequences.pro_cv_seq(m,n,c)`
and `obl_cv_seq(m,n,c)` compute output lengths for degrees `m..n`; empty ranges
are valid. Raw sequence methods also accept an explicit `count`.
`api.ellipsoidal_values` provides scalar/paired `ellip_harm`, `ellip_harm_2`
and `ellip_normal`; first-kind sign controls are uniform across a batch and
default to one in Python.
See [spheroidal and ellipsoidal contracts](../../docs/spheroidal_ellipsoidal_c_api.md)
for domains, argument order, buffer sizes, integer guards and numerical limits.

## Polynomial coefficients and Gaussian quadrature

`api.polynomial_coefficients` exposes all 15 native classical coefficient
constructors, returning descending-power arrays with length `n+1`.
The integer `monic` option defaults to zero; set it to one for leading
coefficient one. `api.polynomial_quadrature` exposes the corresponding 15
`roots_...` families, returning ascending `nodes`, matching `weights` and
scalar total weight `mu`. Python derives the output lengths from `n`.
See [coefficient and quadrature contracts](../../docs/orthogonal_construction_c_api.md)
for family domains, normalizations, caller-owned buffers and numerical limits.

## Bessel integrals, complex zeros and number sequences

`api.bessel_integrals` provides scalar/array pairs for `itj0y0`, `it2j0y0`,
`iti0k0` and `it2i0k0`. `api.complex_zeros` provides first-quadrant erf and
Fresnel S/C zero arrays, including the combined Fresnel call.
`api.integer_sequences` provides Bernoulli and Euler number sequences indexed
from zero, plus scalar/paired-array Stirling numbers of the second kind.
These are binary64 number sequences, distinct from probability distributions.
See [integral and sequence contracts](../../docs/integral_sequence_c_api.md)
for endpoints, output ordering, lengths, complex layout and caller buffers.

## Struve, Wright Bessel and Lambda functions

`api.struve_values` provides scalar/paired Struve H/L functions and three
order-zero integral helpers. `api.wright_bessel_values` provides scalar/paired
Wright generalized Bessel values and logarithms. `api.bessel_misc_values`
provides scalar/paired `besselpoly` and raw Lambda sequences;
`api.lambda_sequences.lmbda(v,x)` computes the sequence length automatically.
See [Struve, Wright and Lambda contracts](../../docs/struve_wright_c_api.md)
for ABI ranges, fractional-order indexing, caller buffers and observed
differences from installed SciPy at selected reference points.

## Complex error, Fresnel and exponential/sine integrals

`api.complex_error_values` exposes single-point and paired-array Faddeeva,
complex error/Dawson and Fresnel values, modified Fresnel pairs and Voigt
profiles. `api.complex_exponential_values` provides complex E1/Ei;
`api.complex_sine_values` provides complex Si/Ci and Shi/Chi pairs.
Complex single-point arguments use length-one arrays; bulk inputs pair equal
lengths and permit empty arrays. Native branch-cut and signed-zero behavior
is retained. See [complex integral contracts](../../docs/complex_integrals_c_api.md)
for output names, real-input exceptions, C layout, buffer rules and validation.

## Complex gamma, digamma and zeta

`api.complex_gamma_values` provides complex `gamma`, `loggamma` and `rgamma`;
`api.complex_digamma_values` provides `digamma` and its `psi` alias;
`api.complex_zeta_values` provides complex Riemann `zeta`. Each has length-one
single-point and `_array` methods, preserving native branches and signed zero.
The existing real gamma/beta/polygamma and zeta methods remain in `api.special`.
See [gamma and zeta contracts](../../docs/gamma_zeta_c_api.md) for gamma ABI
bounds, native zeta limits, pole conventions, shapes, caller buffers and provenance.

## Complex elementary and Spence functions

`api.complex_elementary_values` provides complex `ndtr`, `log_ndtr`, `expm1`,
`log1p`, `xlogy` and `xlog1py`, with length-one single-point and paired-array
methods. `api.complex_spence_values` provides complex Spence values;
`api.spence_values` provides scalar and array real Spence values.
Spence uses the convention `Li_2(1-z)`. Native stable tails, logarithm cuts,
signed zero and zero-multiplier rules are retained.
See [elementary and Spence contracts](../../docs/elementary_spence_c_api.md)
for shapes, output buffers, native limits and reference validation.

## Kept dimensions and NumPy-style reduction axes

`api = Scifort(library_path)` exposes `api.reductions.logsumexp`, `softmax`
and `log_softmax` for rank-one through rank-fifteen inputs. Log-sum-exp accepts optional
broadcast weights, NumPy axes (including negative indices and empty tuples),
`keepdims` and `return_sign`. Results retain the usual status and named-output
dictionary; whole reductions without kept dimensions have scalar array shape.
Optional output dictionaries preserve supplied buffer identities and reject
overlap with original inputs before conversion or broadcasting. See the
[complete contract and examples](../../docs/reduction_keepdims_c_api.md).

## Lambert/Wright functions and vector/matrix reductions

`api.lambert_values` exposes complex Lambert W and Wright omega single-point
and array calls, plus dedicated real Wright omega calls. Lambert arrays use
uniform integer branch and tolerance parameters.
`api.real_reductions` and `api.complex_reductions` provide vector/matrix
softmax, log-softmax and ordinary/signed log-sum-exp. Raw weighted methods
require full matching weight arrays; matrix axes use the documented Fortran
numbering. Native allocations are checked before output buffers are published.
See [Lambert and reduction contracts](../../docs/lambert_reductions_c_api.md)
for method names, shapes, weights, signs/phases, axis mapping and validation.

Rank-seven through rank-fifteen reductions, including weighted sums and kept
dimensions, are described in the [high-rank interface contract](../../docs/reduction_high_rank_c_api.md).

## Hypothesis tests over array axes

`api.hypothesis` provides `ttest_1samp`, `ttest_ind`, `ttest_ind_from_stats`,
`ttest_rel`, `pearsonr`, `spearmanr` and `mannwhitneyu`. Sample methods accept
ranks one through fifteen, NumPy-style axes, kept dimensions, broadcast retained
coordinates and explicit NaN policies. Independent sample lengths can differ;
paired omission removes both observations. T-tests return statistic, p-value
and degrees of freedom; correlations and U-tests return statistic and p-value.
Summary-statistics inputs broadcast jointly and observation counts are checked
before conversion to C integers. `api.hypothesis_slices` is the raw column API.

Mann-Whitney supports the native asymptotic method only and defaults to it.
Spearman produces pairwise slice results rather than a correlation matrix.
See the [hypothesis-test contract](../../docs/hypothesis_c_api.md) for examples,
buffer rules, native numerical differences, shape contracts and validation.

The same facade also provides `ranksums`, `wilcoxon`, `chisquare`,
`power_divergence`, `fisher_exact` and `chi2_contingency`, for thirteen methods
in total. Signed-rank calls expose native exact/asymptotic/auto and deterministic
exhaustive-permutation methods; frequency tests accept optional expectations
and named lambda values. Table methods use trailing row/column dimensions and
leading batch dimensions, with integer degrees of freedom and expected tables
returned for contingency tests. See the
[rank and categorical contract](../../docs/hypothesis_extended_c_api.md) for
native integer limits, method differences, layouts and focused checks.

Six multi-sample methods bring this facade to nineteen methods: `f_oneway`
(classical and Welch), `bartlett`, `levene`, `fligner`, `kruskal` and
`friedmanchisquare`. Independent groups may have different sample lengths;
paired Friedman conditions share subject coordinates and omit subjects together.
All accept axes, retained-coordinate broadcasting, NaN policies and caller-owned
outputs. See the [multi-sample contract](../../docs/hypothesis_groups_c_api.md)
for packed ragged C layouts, integer safety limits, trimmed-center differences
and focused validation commands.

Six normality/fitted-family tests bring the hypothesis facade to 25 methods:
`skewtest`, `kurtosistest`, `normaltest`, `jarque_bera`, `shapiro` and `anderson`.
Shapiro and Anderson retain per-slice native status codes. Anderson also returns
critical values, significance percentages and fitted location/scale, with
optional native table interpolation (a SciFort extension). See the
[normality contract](../../docs/hypothesis_normality_c_api.md) for result layouts,
sample-size limits, compatibility details and focused checks.

The hypothesis facade also provides one-/two-sample KS and Cramer-von
Mises tests, OBrien transformations and refitting Monte Carlo goodness-of-fit.
One-sample references support normal/exponential/uniform names and
[scalar CDF callables](../../docs/hypothesis_cdf_c_api.md), including native
`kstest` dispatch. Monte Carlo calls require an explicit
library-bound stream and return the null distribution and fitted parameters.
See the [EDF/Monte Carlo contract](../../docs/hypothesis_edf_c_api.md) for
supported families, exact-method limits, ragged transformed arrays, RNG/error
semantics and the corrected native two-sample CvM ordering behavior.

## Descriptive statistics over array axes

`api.descriptive` provides `sem`, `variation`, `iqr`, `median_abs_deviation`,
`moment`, `skew`, `kurtosis`, `gmean`, `hmean`, `pmean`, `gstd`, `zscore`,
`gzscore`, `zmap`, `trim_mean`, `tmean`, `tvar`, `tstd`, `tsem`, `tmin` and
`tmax`, `rankdata`, `tiecorrect`, `circmean`, `circvar`, `circstd`, `kstat` and
`kstatvar`, `mode`, `describe`, `trimboth` and `trim1` for real arrays of ranks
one through fifteen. The three mean methods accept jointly broadcast
weights; NaN omission removes observation/weight pairs.
The facade packs observation slices for thirty-two generated column-major C calls;
the existing native vector kernels perform all numerical work. Integer/tuple/
negative/all axes, kept dimensions, NaN propagation/omission/rejection, estimator
options and caller-owned float64 results are supported; summary counts use
native-endian `intc` buffers. IQR/MAD accept numeric
or normal-reference scales. `api.descriptive_slices` exposes the raw methods.

Empty-axis tuples and MAD kept dimensions are SciFort extensions. Other native
compatibility limits, C status/buffer contracts, examples and focused validation
commands are in the [descriptive-statistics contract](../../docs/descriptive_c_api.md).

Standard scores preserve observation dimensions; `zmap` accepts independent
reference-sample lengths along reduced axes and broadcasts retained extents.
Geometric standard deviation defaults to `ddof=1`. Native arithmetic and
compatibility differences are documented in the contract linked above.

The [trimmed-statistics contract](../../docs/trimmed_statistics_c_api.md) describes
proportion trimming, value limits, endpoint inclusion and empty-selection NaNs.
`trim_mean` accepts a finite fraction in [0,0.5] per tail; `tmean` defaults to
all-element reduction, while the other trimming methods default to axis zero.

The [ranking/circular/k-statistics contract](../../docs/rank_circular_kstat_c_api.md)
describes ordinal tie ordering, circular units and bounds, nonfinite safeguards,
and order limits. `rankdata(axis=None)` returns a C-order flattened vector;
integer axes preserve shape. `tiecorrect` retains native NaN handling. The
existing raw `descriptive_slices` group combines three generated manifests.

The [summary and retained-trimming contract](../../docs/descriptive_results_c_api.md)
documents multiple summary outputs, `intc` counts, exact retained output lengths,
sorted trimming results, empty-array differences and atomic caller-buffer updates.
Mode and describe accept reduction axes and kept dimensions; trimming accepts
one integer axis or `None`. See that contract for focused validation commands
and the pre-existing rank-15 native summary `-ftrapv` limitation.

Sampled-data integration, fixed scalar-callback Gaussian quadrature and both
Newton-Cotes forms are available through `api.integrate`; see
[quadrature interfaces](../../docs/quadrature_c_api.md) for shapes, native status
codes and focused validation commands.

Adaptive `api.integrate.quad` and `quad_vec` include weighted/infinite integration
and reviewed vector callbacks. A fresh development build needs the explicit
[QUADPACK preparation step](../../docs/adaptive_quadrature_c_api.md#reproducible-external-dependency-inputs).
Generation never downloads dependencies automatically.

The external-input configuration also pins MINPACK for nonlinear solver
interface development. The same preparation command handles both dependencies;
the complete MINPACK notices are retained in
[LICENSES/minpack.txt](../../LICENSES/minpack.txt).

[Tanh-sinh, QMC and scalar/vector cubature](../../docs/multidimensional_integration_c_api.md)
are available through `api.integrate`. QMC takes an explicit `api.rng()` owner;
Python cubature avoidance points are rows, while the C/native layout uses columns.

[Nested integration and Lebedev sphere rules](../../docs/nested_integration_c_api.md)
add `dblquad`, `tplquad`, `nquad` and `lebedev_rule` to `api.integrate`, with
callable bounds, explicit error/status outputs and native sphere-node layouts.

[Real ODE interfaces](../../docs/ode_c_api.md) add all six native `solve_ivp`
methods, events, retained dense output and both `odeint` argument orders.
Results expose native status/work counts and explicit ownership; classic
`odeint` returns copied arrays and optional diagnostics.

[Complex ODE interfaces](../../docs/complex_ode_c_api.md) add RK23, RK45, DOP853
and BDF to `api.integrate.solve_ivp` when `y0` has complex dtype, including
real-valued events, complex Jacobians and retained dense output.

[Dynamic sparse Jacobians](../../docs/sparse_ode_c_api.md) add `jac_sparse` for
real BDF/Radau and complex BDF. Generated owned-record callbacks permit changing
CSC structure without fixed-capacity output buffers.

[Boundary-value solver interfaces](../../docs/bvp_c_api.md) add real and complex
`api.integrate.solve_bvp`, unknown parameters, singular endpoint terms, analytic
Jacobians, adaptive meshes and owned native dense solution derivatives.

[Signal windows and DPSS tapers](../../docs/signal_windows_c_api.md) add
`api.signal.windows` and the native named-window factory. Generated record
adapters preserve DPSS normalization defaults and copy tapers and ratios into
caller-owned buffers with explicit used sizes.

[One-dimensional spectral estimators](../../docs/signal_spectral_c_api.md) add
16 generated real/complex/mixed C/Python methods. `api.signal.periodogram`,
`welch`, `csd`, `coherence`, `stft` and `spectrogram` dispatch by dtype, preserve
native optional defaults and support synchronous detrending callbacks.

[Multidimensional spectra and inverse STFT](../../docs/signal_nd_inverse_c_api.md)
add 26 generated methods, rank-aware spectral `axis` support, arbitrary inverse
frequency/frame axes and COLA/NOLA checks. Scalar inverse warning codes retain
their reconstructed samples through a separate native completion-status output.

[N-dimensional spline interfaces](../../docs/nd_spline_c_api.md) add
`api.ndimage` filters, coordinate queries, affine/geometric transforms, shifts,
zooms and rotations. Owned reusable plans support tensor grids, displacement
fields and analytic coordinate/affine-parameter derivatives. All 65 native
numerical overloads use generated C/Python interfaces.

[Image-filter interfaces](../../docs/ndimage_filters_c_api.md) add 75 generated
entries for 71 native overloads: Gaussian, uniform, correlation/convolution,
order, grayscale and Fourier filters, plus synchronous neighborhood, derivative
and batched callbacks. NumPy conveniences live on `api.ndimage`.

[Image-region, morphology and distance interfaces](../../docs/ndimage_c_api.md)
add 33 generated overloads to `api.ndimage`: labeled measurements and callbacks,
object/value locations, binary morphology, labeling, distance/site transforms
and watershed. Python converts coordinates and result containers while keeping
the numerical operations in native providers.

[Clustering interfaces](../../docs/cluster_c_api.md) add all 58 native overloads
to `api.cluster.vq` and `api.cluster.hierarchy`: whitening, VQ, k-means, linkage,
flat clusters, statistics, leaf ordering, validators and copied tree/dendrogram
results. Count initialization uses explicit `api.rng(...)` streams. Python tree
and VQ indices follow SciPy conventions while raw interfaces retain native IDs.

[Spatial distances](../../docs/spatial_distance_c_api.md) expose all 19 native
metrics through `api.spatial.distance`, including scalar conveniences, `pdist`,
`cdist` and `squareform`. Optional weights and variance/covariance estimates
preserve native defaults. Strided/endian input conversion stays in Python;
all metric calculations stay in Fortran.

[Owned rotation/rigid interfaces](../../docs/spatial_transform_c_api.md) expose 202
operation entry points and twenty create/destroy entry points. Raw generated
groups own private native values behind typed handles, preserve destinations on
failed replacement, and expose conversions, composition, application, powers,
Slerp and rigid-stack statistics. Stack `get_size` calls native `%size()`; raw
`at` remains one-based. Spline and arbitrary-rank transform interfaces are also generated.

The [rotation-stack extension](../../docs/spatial_transform_c_api.md) adds all 28
deterministic rotation-stack overloads, scalar rotation means and rigid-stack
construction from borrowed rotation lists. Lists retain ownership, may repeat
handles and are copied to local native value arrays. Stack Euler/Davenport calls
return NumPy boolean gimbal flags with independent caller capacities. Raw stack
indices remain one-based. Explicit rotation RNGs and Slerp caller-owned output
slots are also generated. `api.spatial.transform` provides owned Python rotation
objects, stack broadcasting, zero-based slicing, explicit streams and Slerp.
See the linked guide for context-managed examples and raw slot/error contracts.
Both rank-two grid groups now cover all 52 native overloads, including borrowed
value arrays, explicit rotation-grid random streams and axis means. Vector
alignment exposes residuals and optional sensitivity. `api.spatial.transform.rigid`
adds owned scalar/stack rigid objects over the generated adapters. Native empty
rigid stacks remain invalid; see the guide for shape and error contracts.
[Spline and arbitrary-rank interfaces](../../docs/spatial_spline_nd_c_api.md) add
seven spline entries and all 33 native tensor constructor/method entries.
`api.spatial.transform.spline` owns its copied keyframes and returns orientations
or body derivatives. `rotation_array` and `rigid_array` pack arbitrary-rank inputs,
reshape native flat outputs and manage ownership; native component inputs support
ranks 1..15 and matrix inputs ranks 2..15. See the guide for limits, examples,
raw shape-vector contracts and focused verification commands.

[Symmetry and point geometry](../../docs/spatial_geometry_c_api.md) add 17 rotation
group/reduction entries and six Hausdorff, Procrustes and sphere-path entries.
`rotation.create_group` and `Rotation.reduce` reuse owned transform handles;
Python converts witness and group indices to zero-based values and manages
repeated handles. Point-geometry conveniences are on `api.spatial`. The generated
C interfaces retain native one-based indices, explicit capacities and ASCII byte
lengths for group names. See the guide for endpoint and error contracts.

[Owned spatial objects](../../docs/spatial_objects_c_api.md) add 61 generated
entries: ownership factories, all native KD-tree constructors/queries, and hull,
halfspace and spherical-Voronoi methods/components. Factories at `api.spatial`
return context-managed owners with independent NumPy arrays, zero-based indices
and row-oriented facets. Neighbor counts retain exact int64 transport; periodic
searches, weighted counts, disjoint bins and native visit metadata are available.
See the guide for native dimensional limits, single-point query scope, sparse
output conventions, self-comparison cloning and C capacity/error contracts.

[Core sparse interfaces](../../docs/sparse_core_c_api.md) add `api.sparse` with
owned real CSR/CSC/DIA/BSR and complex CSR/CSC matrices, copied fields, native
construction, conversions, arithmetic, selection, updates and block assembly.
Python uses zero-based indices and context-managed owners; raw generated groups
retain native one-based indices, explicit capacities and transactional updates.

[COO and multidimensional sparse interfaces](../../docs/sparse_coo_c_api.md)
add real COO matrices and `api.sparse.nd` real/complex arrays, including native
reductions, broadcasting, contractions and real selectors, masks and edits.
Coordinate matrices remain dimension-first; Python indices/axes are zero-based.

[Boolean and editable sparse interfaces](../../docs/sparse_storage_c_api.md)
add `api.sparse.boolean`, DOK/LIL editing, ragged diagonal construction,
explicit-state random CSR matrices and grid Laplacian operators. Sparse counts
retain exact int64 values; complement masks retain their implicit background.

[Sparse graph interfaces](../../docs/sparse_graph_c_api.md) add `api.sparse.graph`
with square/rectangular owners, zero-based vertices, traversal, shortest paths,
Laplacians, exact int64 flow totals and structural/weighted matching. Raw generated
groups retain the native one-based conventions and explicit capacity protocols.

[Sparse solver interfaces](../../docs/sparse_solver_c_api.md) add
`api.sparse.linalg`: iterative and direct solves, owned LU/ILU factors,
least squares, selected eigenpairs/singular triplets, matrix powers/inverses and
norms. Numerical completion codes are retained separately from call-level errors.

[Persistent sparse solver bases](../../docs/sparse_recycling_c_api.md) add
`recycle_state()`, `lgmres` and `gcrotmk`, including ILU combinations, copied
directions and transactional state updates.

[Complex sparse solver interfaces](../../docs/sparse_complex_solver_c_api.md)
use the same `api.sparse.linalg` methods for complex CSR/CSC owners, including
transpose/adjoint factor solves and rectangular LSMR/LSQR problems.

[Complex sparse spectra and actions](../../docs/sparse_complex_actions_c_api.md)
add `eigsh`, `eigs`, `svds`, reusable shift caches, matrix-free eigensolvers and
exponential/analytic matrix-function actions with explicit callbacks.

[Real sparse actions](../../docs/sparse_real_actions_c_api.md) add real CSR
`expm_multiply`, analytic Krylov callbacks, norm-estimator witnesses and owned
sparse exponential results to `api.sparse.linalg`.
