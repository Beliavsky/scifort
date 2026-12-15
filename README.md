# SciFort

SciFort is a modern Fortran library for statistics and scientific computing,
with native Fortran APIs and a Fortran Package Manager (FPM) build. It provides
probability distributions, special functions, statistical methods, and numerical
tools for integration, interpolation, optimization, linear algebra, and signals.

The project follows SciPy conventions for shared functionality while keeping
Fortran interfaces. Coverage and numerical guarantees vary by routine; consult
the linked guides for supported options, validation, and limitations. SciFort
is under active development and is not a complete replacement for SciPy. Code
was written primarily by ChatGPT with Extra High thinking effort.

## What is included

| Area | Capabilities and documentation |
| --- | --- |
| Statistics and probability | Continuous and discrete distributions, descriptive statistics, hypothesis tests, random sampling, and fitting. Start with the [API reference](docs/api.md). |
| Special functions | Functions supporting distributions and numerical methods, including gamma, beta, Bessel, and related families. See the [API reference](docs/api.md). |
| Integration | Quadrature including [Lebedev sphere rules](docs/lebedev.md), initial-value solvers, and adaptive real/complex [boundary-value ODEs](docs/bvp.md); see the [examples](example/) and [validation records](validation/). |
| Interpolation | [Splines](docs/interpolate_bspline.md), [regular grids](docs/interpolate_regular_grid.md), [scattered data](docs/interpolate_scattered.md), [radial basis functions](docs/interpolate_rbf_interp1d.md), and [AAA rational approximation](docs/interpolate_aaa.md). |
| Optimization | Root finding, local minimization, least squares, and global optimization. Guides include [linear least squares](docs/optimize_linear_least_squares.md), [differential evolution](docs/optimize_differential_evolution.md), and [SHGO](docs/optimize_shgo.md). |
| Linear algebra | Dense and banded systems, matrix decompositions, matrix functions, and sparse solvers. See the [API reference](docs/api.md) and [banded-system guide](docs/linalg_banded.md). |
| Fourier transforms | 1D, 2D, and multidimensional FFTs and cosine/sine transforms, FFTLog fast Hankel transforms, axis selection, frequency bins, shifts, and fast-length helpers. See the [FFT guide](docs/fft.md). |
| Signals and images | Filtering, spectral analysis, streaming transforms, and multidimensional image operations. See [signal processing](docs/signal.md), [C/Python digital filtering](docs/filtering_c_api.md), [C/Python resampling and signal utilities](docs/signal_utilities_c_api.md), and [image filtering and morphology](docs/ndimage.md). |
| Clustering and spatial methods | [Hierarchical clustering](docs/cluster_hierarchy.md), [vector quantization](docs/cluster_vq.md), distances, and geometric methods; see the [source modules](src/) and [examples](example/). |

## Build and run

Install Git, FPM, and a Fortran compiler with Fortran 2018 support.
The first build fetches the QUADPACK, MINPACK, L-BFGS-B, and SLSQP dependencies
declared in [fpm.toml](fpm.toml).

The full native test suite passed locally on Windows on 2026-11-22 with
GNU Fortran 17.0.0 (experimental, build 20260510) and fpm reporting
`Version: 0.12.0, alpha`.

The [CI workflow](.github/workflows/ci.yml) requests GNU Fortran 16 on Ubuntu
and GNU Fortran 14 on macOS and Windows. The Ubuntu change tests whether a newer
compiler resolves the failing Linux run; it is not yet a confirmed passing
configuration. Each job logs the selected Fortran, C and C++ compiler versions.
Linux and Windows use `setup-fpm@v11` with fpm pinned to 0.14.0, which avoids
the Linux shell-argument length limit when archiving the library's many object
files. macOS uses the Homebrew version of fpm.

From the repository directory, run these commands in CMD or a Unix shell:

```text
fpm build
fpm test
fpm run --example distributions_demo
```

`fpm test` rebuilds changed sources before running the tests, so a separate
`fpm build` is unnecessary when testing changes. Tests run without keyboard
input. The full suite is extensive and can take several minutes.

For an optimized build, use `fpm build --profile release`. To run the tests
with debug checks explicitly enabled, use `fpm test --profile debug`.
With GNU Fortran, array-temporary runtime warnings can be suppressed while
retaining the other debug checks:

```text
fpm test --profile debug --flag "-fcheck=no-array-temps"
```

Changing compilation flags triggers a separate build. Reference comparisons
driven by Python are documented under [validation](validation/) and are
separate from the native FPM test suite.

For matching native Fortran and SciPy timing comparisons, see the
[benchmark guide](benchmarks/README_scipy_speed.md).

## Use from Fortran

Add SciFort to another project's `fpm.toml`:

```toml
[dependencies]
scifort = { git = "https://github.com/Beliavsky/scifort.git" }
```

This follows the default branch. Pin a known commit with `rev` when a
reproducible dependency version is needed.

For example, evaluate a normal CDF for scalars or arrays and compute a quantile:

```fortran
program normal_example
    use scifort_stats, only : dp, normal_cdf, normal_ppf
    implicit none

    real(dp) :: x(3)

    x = [-1.0_dp, 0.0_dp, 1.0_dp]
    print *, normal_cdf(1.96_dp)
    print *, normal_cdf(x)
    print *, normal_ppf(0.975_dp)
end program normal_example
```

Censored likelihoods and bounded fits are available for all 109 named continuous
families in the fitting registry, subject to documented parameter and fitting
restrictions. See the [distribution coverage and limitations](docs/censored_distribution_gaps.md)
for the full list, and [censored likelihoods and fitting](docs/censored_fitting.md)
for usage and numerical contracts.

See [runnable examples](example/) for other APIs and [numerical policy](docs/numerical-policy.md)
for parameter validation, endpoint behavior, precision, and error handling.

## Compatibility and language bindings

For shared distribution functionality, SciFort aims to follow SciPy's names,
parameterizations, parameter order, and mathematical behavior. Intentional
differences and restricted subsets are documented in the API guides.
Additional capabilities are labeled **SciFort extension**.

An experimental C ABI is declared in [include/scifort.h](include/scifort.h).
It provides distribution entry points using interoperable types, explicit
lengths, caller-owned output memory, and integer status codes. Its coverage
is smaller than the native Fortran API. A generated Python interface provides
all eight probability methods for all 109 native continuous families and
[all 20 scalar-parameter discrete families](docs/discrete_probability.md).
Continuous-family contracts cover
[location/scale families](docs/location_scale_probability.md),
[single-shape families](docs/single_shape_probability.md),
[the remaining single-shape families](docs/remaining_shape_probability.md), and
[20 families with multiple shape parameters](docs/multi_shape_probability.md), and
[the final nine continuous families](docs/final_probability.md).

The generated `api.special` group provides
[140 probability special functions](docs/distribution_special.md).
These cover distribution CDFs and inverses for variates, shapes and noncentrality,
[core beta/gamma, normal, logistic and entropy kernels](docs/core_probability_special.md),
[stable elementary functions and Box-Cox transforms](docs/stability_special.md), and
[gamma, combinatorial and hypergeometric kernels](docs/gamma_probability_special.md), plus
[error/Bessel functions and logarithmic normalizers](docs/bessel_probability_special.md).
The [zeta and exponential-integral guide](docs/zeta_integral_special.md) also covers
paired scalar/array `sici` and `shichi` results through `api.integrals`.

[Named probability plots, PPCC searches/grids and normality plots](docs/probability_plot_c_api.md)
are available through `api.plots` with integer status returns.
Probability plots and PPCC searches/grids also accept
[custom inverse-CDF callbacks](docs/probability_plot_callbacks_c_api.md), through
generated C/Python interfaces with explicit read-only parameter vectors.

[Custom-reference KS and Cramer-von Mises tests](docs/hypothesis_cdf_c_api.md)
accept scalar Python CDFs through `api.hypothesis`, including native `kstest`
dispatch. Their C adapters and callback transport are generated.

[Box-Cox/Yeo-Johnson fitting, likelihood reductions and normality optimization](docs/power_transform_c_api.md)
are available through `api.power_transform`, including
[rank-1 through rank-15 likelihood reductions](docs/power_transform_nd_c_api.md)
with Python axes, keepdims and all-elements options.

[Bootstrap, permutation tests, Monte Carlo tests and simulated t-test power](docs/resampling_c_api.md)
are available through `api.resampling`, with built-in statistics/generators,
explicit RNG state, array axes and caller-owned results.
Bootstrap and permutation methods also accept
[custom statistics through generated callbacks](docs/resampling_callbacks_c_api.md),
with exception rollback for RNG state and outputs.
Four additional [generated simulation interfaces](docs/resampling_simulation_c_api.md)
expose custom sample generators and statistic/test callbacks for Monte Carlo
tests and power, through C and `api.resampling_simulation_callbacks`.
The same [callable simulations](docs/resampling_simulation_c_api.md) are available
through `api.resampling.monte_carlo_test` and `power`, with mixed built-in/custom
callbacks, explicit-state generators and broadcast sample-size grids.

[Association and regression interfaces](docs/association_c_api.md) provide
ordinal correlations, Somers' D, ordinary/robust line fits, Brunner-Munzel
and Page tests through `api.association`, including explicit-state inference.

[Contingency and meta-analysis interfaces](docs/contingency_c_api.md) provide
exact binomial/Barnard/Boschloo tests, odds ratios, relative risks, independent
confidence intervals, association, margins, p-value combination and FDR
adjustment through `api.contingency`.

[Multiple-comparison interfaces](docs/multiple_comparisons_c_api.md) provide
Alexander-Govern, Tukey/Tukey-Kramer, Games-Howell, Dunnett and Poisson means
tests through `api.multiple_comparisons`, with simultaneous intervals computed
from saved summaries.

[Binned-statistic interfaces](docs/binned_statistic_c_api.md) provide native
1D, 2D and multidimensional binning through `api.binned`, with built-in/custom
statistics, shared-coordinate value batches and caller-owned bin metadata.

Other interfaces cover multivariate normal/Student-t densities,
Dirichlet, Wishart/inverse-Wishart, matrix-normal/matrix-t and discrete
multivariate distributions, Poisson-binomial methods, empirical CDF/Kaplan-Meier
estimation, logrank comparisons, [censored likelihoods for 109 families](docs/censored_shapes.md),
[bounded C/Python fits for 109 continuous and 21 discrete families](docs/fit_shapes.md),
[ordinary likelihoods for 109 continuous](docs/continuous_likelihood_shapes.md)
(with [axis-aware reductions](docs/continuous_likelihood_nd_c_api.md))
and [21 discrete families](docs/discrete_likelihood_shapes.md)
(with [typed axis-aware reductions](docs/discrete_likelihood_nd_c_api.md)),
[bulk sampling for all 130 univariate families](docs/sampling_shapes.md),
and eight matrix procedures. R, MATLAB, and Octave
wrappers are planned; see
[language bindings](bindings/README.md).

A [C ABI generator prototype](tools/cabi_generator/README.md) produces
scalar, bulk and explicit-shape array interfaces from project-specific
configuration. Reviewed interfaces cover distributions, linear algebra,
integration, signal processing and other numerical modules, including
[N-dimensional spline transforms and reusable plans](docs/nd_spline_c_api.md)
and [image measurements, morphology and distance transforms](docs/ndimage_c_api.md).
[Image-filter interfaces](docs/ndimage_filters_c_api.md) cover Gaussian,
neighborhood, Fourier and grayscale filters, including Python callbacks.
[Clustering interfaces](docs/cluster_c_api.md) cover whitening, VQ, k-means and
hierarchical clustering, including explicit RNG streams and copied tree results.
[Spatial distance interfaces](docs/spatial_distance_c_api.md) cover 19 metrics,
condensed/cross-distance batches and square-matrix conversion.
[Owned transform interfaces](docs/spatial_transform_c_api.md) cover scalar rotations,
rotation stacks, explicit rotation RNGs and rigid transforms, including borrowed
object lists, Slerp output slots, rank-two grids and vector alignment.
`api.spatial.transform` provides owned Python rotation and rigid-transform objects
over the generated interfaces. [Spline and tensor interfaces](docs/spatial_spline_nd_c_api.md)
add cubic attitude interpolation and arbitrary-rank rotation/rigid arrays.
[Symmetry and point geometry](docs/spatial_geometry_c_api.md) add finite rotation
groups and reduction, Hausdorff distances, Procrustes fits and great-circle paths.
[Owned spatial objects](docs/spatial_objects_c_api.md) add KD-tree queries and
copied hull, halfspace and spherical-Voronoi geometry with native C/Python owners.
[Regular-grid interpolation interfaces](docs/interpolate_regular_grid_c_api.md) add
real/complex rectilinear models, channels, partial derivatives and `interpn`.
[AAA rational approximation interfaces](docs/interpolate_aaa_c_api.md) add
real/complex construction, evaluation, spectra, cleanup and retained diagnostics.
[Bivariate and spherical spline interfaces](docs/interpolate_bivariate_c_api.md)
add owned tuples, fitting, calculus, pole controls and rank diagnostics.
[Core sparse interfaces](docs/sparse_core_c_api.md) add owned real CSR/CSC/DIA/BSR
and complex CSR/CSC matrices, copied fields, construction, conversion and native operations.
[COO and multidimensional sparse interfaces](docs/sparse_coo_c_api.md) add
coordinate storage, tensor reductions/products, selectors, masks and transactional edits.
[Boolean and editable sparse interfaces](docs/sparse_storage_c_api.md) add
complement-aware masks, exact counts, DOK/LIL editing, random CSR construction
and grid Laplacians.
[Sparse graph interfaces](docs/sparse_graph_c_api.md) add owned adjacency,
traversals, shortest paths, graph Laplacians, exact flow totals and bipartite matching.
[Sparse solver interfaces](docs/sparse_solver_c_api.md) add iterative and direct
systems, owned LU/ILU factors, least squares, selected spectra and matrix norms.
[Persistent sparse solver bases](docs/sparse_recycling_c_api.md) retain LGMRES
and GCROT directions in independent caller-owned states.

[Complex sparse solver interfaces](docs/sparse_complex_solver_c_api.md) add
complex CSR/CSC systems, adjoint solves, least squares and owned LU/ILU factors.
[Complex sparse spectra and actions](docs/sparse_complex_actions_c_api.md) add
selected eigenpairs/SVD, shift caches and callback-driven matrix actions.

[Real sparse actions](docs/sparse_real_actions_c_api.md) add exponential and
analytic Krylov actions, norm witnesses and owned sparse exponentials.

[Scalar solver interfaces](docs/scalar_solvers_c_api.md) provide root finding,
minimization and bracket search with Python callbacks and native result records.

[Elementwise bracketing interfaces](docs/elementwise_bracketing_c_api.md) preserve
grid shapes, native broadcasting and per-lane diagnostics through
`api.optimize.elementwise`.

[Elementwise refinement interfaces](docs/elementwise_refinement_c_api.md) add
root/minimum refinement, broadcast tolerances and named stopping callbacks.

[Packed elementwise interfaces](docs/elementwise_vectorized_c_api.md) add vector
objectives, broadcast parameter stacks and expansion factors for all four methods.

[Independently shaped arguments](docs/elementwise_argument_c_api.md) add owned
parameter snapshots and per-parameter broadcasting for the same four methods.

[Typed and indexed objectives](docs/elementwise_typed_c_api.md) add exact foreign
values, independently broadcast shapes and original-source index callbacks.

[Aggregate distribution scores](docs/aggregate_scores_c_api.md) expose native
log-likelihood gradients for all 130 families, with named component order.
Generated wrappers and a module-ordered development build plan are checked in;
ordinary builds do not require the generator. A single command regenerates or
checks C/Python artifacts, build inputs and interface coverage.

SciFort is independent of SciPy, NumFOCUS, and the Python Software Foundation.
Development has used OpenAI and Anthropic language models; implementation
sources and adaptations are recorded in [code provenance](CODE_PROVENANCE.md).

## External packages and acknowledgments

SciFort builds on the following external packages. The tables distinguish
dependencies fetched by FPM from implementations adapted into SciFort's source.
Exact versions, source files, modifications, authorship, and retained notices
are recorded in [code provenance](CODE_PROVENANCE.md) and
[third-party licenses](THIRD_PARTY_LICENSES.md).

**FPM dependencies** (declared in [fpm.toml](fpm.toml)):

| Package | Use in SciFort |
| --- | --- |
| [Modern QUADPACK](https://github.com/jacobwilliams/quadpack) | One-dimensional numerical quadrature. |
| [Modern MINPACK](https://github.com/fortran-lang/minpack) | Nonlinear equation and least-squares kernels. |
| [L-BFGS-B](https://github.com/jacobwilliams/lbfgsb), tag `1.0.0` | Bound-constrained minimization. |
| [SLSQP](https://github.com/jacobwilliams/slsqp), tag `1.6.0` | Constrained optimization and least-squares adapters. |

**Adapted implementations, recurrences, and coefficients** included in SciFort:

| Package or source | Use in SciFort |
| --- | --- |
| [SciPy](https://github.com/scipy/scipy) | Selected optimization, differentiation, interpolation, sparse-solver, signal, spatial-transform, special-function, and FFTLog fast Hankel kernels. |
| [Cephes](https://github.com/scipy/scipy/tree/v1.15.3/scipy/special/xsf/cephes) (Stephen L. Moshier, through SciPy) | Direct inverse-normal rational approximations for normal quantiles and inverse survival probabilities. |
| [Chebfun](https://chebfun.org/) | AAA rational approximation, adapted through SciPy with Oxford/Chebfun notices retained. |
| [Reference-LAPACK](https://github.com/Reference-LAPACK/lapack) | Real QZ and block reordering; complex QZ and support kernels for AAA poles, zeros, residues, and cleanup through 512 support points. |
| [perazz/FITPACK](https://github.com/perazz/fitpack) (Paul Dierckx / Federico Perini) | Native `make_splrep` / [`make_splprep`](docs/interpolate_make_splprep.md) object construction with [periodic boundaries](docs/interpolate_periodic_constructors.md), scalar/parametric automatic-knot `splrep`/`splprep` smoothing, periodic scalar/parametric `splrep`/`splprep` fitting, plus spherical spline constraints and banded adaptive solvers for [scattered](docs/interpolate_smooth_sphere.md) and [rectangular](docs/interpolate_rect_sphere.md) data. |
| [Riemann_zeta-and-Gamma](https://github.com/Alexey-Kuznetsov-math/Riemann_zeta-and-Gamma) (Alexey Kuznetsov) | Complex zeta Euler-Maclaurin kernel and Bernoulli coefficients, adapted from its BSD-licensed Fortran implementation. |
| [PRIMA](https://github.com/libprima/prima) | COBYLA implementation adapted primarily through SciPy's `pyprima` translation. |
| [ODEPACK](https://github.com/jacobwilliams/odepack) | Selected LSODA operations, coefficients, and control logic. |
| [MATH77](https://netlib.org/math/) | Selected Bessel and sine/cosine-integral kernels. |
| [carlson-elliptic-integrals](https://github.com/jacobwilliams/carlson-elliptic-integrals) | Real Carlson symmetric elliptic-integral kernels. |
| [rklib](https://github.com/jacobwilliams/rklib) | Bogacki-Shampine and Dormand-Prince Runge-Kutta tableaux. |
| [DOP853](https://github.com/jacobwilliams/dop853) | Eighth-order Runge-Kutta coefficients, error estimator, and dense output. |
| [ForDiff](https://github.com/gha3mi/fordiff) | Scalar complex-step differentiation identity. |
| [roots-fortran](https://github.com/jacobwilliams/roots-fortran) | Bisection, Brent, and Ridders scalar root-finding kernels. |
| [fmin](https://github.com/jacobwilliams/fmin) | Bounded Brent scalar minimization. |
| [Fong-Saunders LSMR](THIRD_PARTY_LICENSES.md#lsmr-fong-saunders) | Iterative least squares, adapted through SciPy's LSMR implementation. |

**Optional backends**, built separately from the default project:

| Package | Integration |
| --- | --- |
| [perazz/FITPACK](https://github.com/perazz/fitpack) | Spline smoothing and fitting through [the optional FITPACK adapter](optional/fitpack_backend/). |
| [polyroots-fortran](https://github.com/jacobwilliams/polyroots-fortran) | Polynomial root finding through [the optional root backend](optional/polyroots_backend/). |

The provenance records also credit design, algorithmic, and cross-check
references, including
[nlesolver-fortran](https://github.com/jacobwilliams/nlesolver-fortran),
[kiss](https://github.com/ivan-pi/kiss),
[NumDiff](https://github.com/jacobwilliams/NumDiff),
[TRLIB](https://github.com/felixlen/trlib),
[Spectrum](https://github.com/jchristopherson/spectrum),
[PEAKS](https://github.com/jchristopherson/peaks), and
[Ian Morrall's differential-evolution example](https://github.com/ian-mmm/differential-evolution_f95).
These acknowledgments do not
imply that those packages are linked dependencies or that their source was
copied. SciPy and [mpmath](https://mpmath.org/) also supply independent numerical reference values
for many validation workflows.

## Documentation and development

- [API reference](docs/api.md) and [topic guides](docs/)
- [Architecture](docs/architecture.md) and [roadmap](ROADMAP.md)
- [Validation record](docs/validation.md) and [comparison reports](validation/)
- [Contributing](CONTRIBUTING.md) and [repository rules](AGENTS.md)
- [Changelog](CHANGELOG.md) and [historical README notes](README_HISTORY.md)

The historical notes preserve earlier feature announcements, implementation
details, and validation reports. They describe the project at the time each
entry was written; use the current API guides for supported behavior.

The generated [quadrature C/Python interfaces](docs/quadrature_c_api.md) expose
sampled-data integration, fixed Gaussian quadrature and Newton-Cotes rules.
[Adaptive scalar/vector interfaces](docs/adaptive_quadrature_c_api.md) add native
weighted and infinite-interval integration, with explicit external build inputs.
[Tanh-sinh, QMC and cubature interfaces](docs/multidimensional_integration_c_api.md)
cover explicit-state stochastic and multidimensional integration.

## License and provenance

Original SciFort code uses the [MIT License](LICENSE). Adapted third-party
components retain their own applicable notices and license terms. See
[code provenance](CODE_PROVENANCE.md), [third-party licenses](THIRD_PARTY_LICENSES.md),
and [license texts](LICENSES/) for their sources and obligations.
