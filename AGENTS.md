# SciFort repository rules for coding agents

These instructions apply to Codex, Claude Code, and every other automated or
human contributor. Read them before changing the repository.

## Project objective

Build a trustworthy modern Fortran statistics library that:

1. has an idiomatic native Fortran API;
2. builds with the Fortran Package Manager;
3. exposes a small, stable C ABI for Python, R, MATLAB, and Octave;
4. uses permissively licensed code with complete provenance; and
5. treats numerical behavior as a documented public contract.

The immediate scope is probability distributions and their required special
functions. Do not expand into unrelated SciPy areas without an approved issue
or roadmap change.

## SciPy compatibility and SciFort extensions

SciPy compatibility is a convention for shared functionality, not a limit on
SciFort's scope within the project objective.

- For functionality implemented by both libraries, follow SciPy's distribution
  names, mathematical notation, parameter names and ordering, parameterizations,
  and mathematical behavior while preserving an idiomatic Fortran interface.
- Document intentional differences and compatibility limitations explicitly.
  Preserve existing public API commitments when reconciling differences.
- Additional distributions, methods, and capabilities are welcome even when
  SciPy does not provide them, subject to the same correctness, testing, and
  provenance requirements.
- Clearly label functionality absent from SciPy as "SciFort extension" in the
  API documentation. For additions to a shared distribution, label the specific
  method or option rather than the entire distribution.

## Priority order

When goals conflict, use this order:

1. mathematical and numerical correctness;
2. licensing and provenance correctness;
3. API and ABI stability;
4. portability and reproducibility;
5. clarity and maintainability;
6. performance;
7. breadth of features.

Never trade away correctness or provenance merely to add more functions.

## Licensing and provenance

- Original SciFort code uses `SPDX-License-Identifier: MIT`.
- Preserve every applicable third-party copyright and license notice.
- Record imported, translated, or substantially adapted code in
  `CODE_PROVENANCE.md` before merging it.
- Record full third-party license text in `THIRD_PARTY_LICENSES.md` or an
  appropriate file under `LICENSES/`.
- Do not import GPL, AGPL, or LGPL implementation code into the permissive core.
- Do not assume code is reusable merely because it is online, old, on Netlib,
  or described as public domain by an unrelated source.
- Do not remove attribution from BSD, MIT, Apache, Boost, or other permissive
  components.
- A clean implementation from a paper or mathematical specification must cite
  the paper or specification in provenance documentation.
- Never invent a source URL, commit hash, author, test result, or license.
- When provenance is uncertain, stop the import and leave a documented issue.

### Reuse of established Fortran implementations

- Prefer reusing established Fortran implementations over writing new ones
  when their numerical behavior, portability, maintainability, and license meet
  SciFort's requirements. Inspect the exact upstream source and license before
  adoption; a compatible license alone does not establish numerical quality.
- Refactor adopted code to meet SciFort's style and API conventions while
  preserving applicable copyright notices, license notices, and attribution.
  Style changes do not make third-party code an original SciFort implementation.
- Include attribution in adapted source files. Record the upstream project,
  source URL, version or commit, license, imported files, and significant
  modifications in `CODE_PROVENANCE.md`. Retain full required license texts in
  `THIRD_PARTY_LICENSES.md` or `LICENSES/`.
- Validate adapted implementations against upstream tests where available and
  SciFort's numerical tests. Keep refactoring separate from algorithmic changes
  where practical to simplify review and future upstream comparisons.

## AI-generated implementation policy

- Do not ask a model to reproduce a known library routine from memory and then
  label the result as an original implementation.
- When a task names an upstream routine, inspect the exact upstream source and
  license before adapting it, or implement independently from a cited public
  mathematical specification.
- Treat close structural or textual correspondence to third-party code as an
  adaptation requiring provenance and retained notices, even when an AI tool
  produced the intermediate draft.
- Review generated constants, coefficients, stopping rules, and edge cases
  against authoritative references. Never accept plausible-looking numerical
  coefficients without verification.
- Do not introduce generated vendored code, downloaded archives, or binary
  artifacts unless the task explicitly requires them and their origin and
  license are recorded.
- Never change the repository license or remove a notice merely to make an
  imported implementation appear MIT licensed.

## Fortran style

- Use lowercase Fortran.
- Use ASCII characters only in source code, comments, and identifiers.
- Use `implicit none` in modules, programs, external procedures, and interface
  bodies where needed. Contained procedures inherit their host's implicit typing rules; omit a redundant
  `implicit none` when the host already has it.
- Put shared `use` statements at module level. Use procedure-local imports only
  when local scoping is needed; avoid repeating identical imports in procedures.
- Define the working real kind once as `dp = kind(1.0d0)` in
  `scifort_kinds`; do not use `kind=8`.
- Use explicit `public` lists and make modules `private` by default.
- Prefix public modules with `scifort_`.
- Prefer one distribution family per module.
- Use `result(...)` on functions.
- Document every dummy argument with a trailing FORD comment on its
  declaration, for example
  `real(dp), intent(in) :: scale !! standard deviation, > 0 (default 1)`.
  State what the argument means for that procedure, with its valid range,
  default, or units where they apply; do not restate the type or the name.
  For every procedure with constrained assumed-shape array arguments, document
  each array's required shape in that trailing comment, for example
  `!! shape (n,n); lower-triangular matrix`. This applies to public and private
  procedures, whether or not a C wrapper exists or is planned. Define dimension
  names, relationships such as `n = size(b)`, minimum sizes, permitted empty
  extents, and any capacity inequalities in the procedure documentation. Do not
  invent restrictions for arrays whose lengths are unrestricted. When generating
  a wrapper, also review these requirements against its configuration.
  Structured `@dimension`, `@require`, and `@when` annotations are currently an
  opt-in prototype for reviewed linalg/matrix helpers, multivariate normal/Student t
  densities, Dirichlet, multinomial, multivariate hypergeometric and Dirichlet-multinomial
  functions, plus Wishart, inverse-Wishart, matrix-normal, matrix-t and
  Poisson-binomial methods, real orthogonal/correlation matrix samplers,
  fixed-margin random tables, uniform directions, von Mises-Fisher methods,
  unitary-group sampling, paired normal-inverse-gamma samples and summaries, and Gaussian-KDE
  bridge procedures, reviewed empirical-distribution bridge procedures, and reviewed
  censored-likelihood, ordinary continuous/discrete-likelihood, univariate-sampling
  and bounded-fitting bridge procedures, plus reviewed paired real-integral
  bridge procedures, reviewed sampled/fixed, adaptive and multidimensional integration bridge procedures,
  reviewed probability-plot bridge procedures, and reviewed
  power-transform bridge procedures and reviewed distribution-summary, density and
  multivariate-sampling batch bridges, reviewed QMC array utility, engine and sampler bridges,
  and reviewed Airy/Bessel zero result procedures, Airy-value/Bessel-derivative bridges,
  complex-Bessel/Hankel value bridges, spherical-Bessel bridges, Riccati-Bessel results,
  reviewed Legendre/Carlson/Jacobi elliptic bridges, orthogonal-polynomial evaluator
  bridges, associated-Legendre/spherical-harmonic bridges, and parabolic-cylinder/complex
  hypergeometric bridges, Kelvin/Mathieu value, zero and coefficient bridges,
  spheroidal/ellipsoidal value and characteristic-sequence bridges, and reviewed
  orthogonal-polynomial coefficient and quadrature bridges, Bessel-integral,
  complex erf/Fresnel-zero and integer-number-sequence bridges, and reviewed
  Struve/Wright-Bessel/Bessel-misc value and Lambda-sequence bridges, and reviewed
  complex error/Fresnel and complex exponential/sine-integral value bridges,
  plus reviewed nested-integration, Lebedev-rule, real/complex ODE and
  real/complex boundary-value solver bridge procedures,
  plus reviewed complex gamma/digamma/zeta value bridges and complex elementary
  and real/complex Spence value bridges, Lambert/Wright value bridges and
  reviewed rank-one through rank-fifteen real/complex reduction bridges, including
  kept-dimension and explicit-axis-list methods.
  Reviewed structural inspection, packed band reduction and indefinite-system
  solve procedures also opt into the prototype.
  Reviewed dense interpolative decomposition/reconstruction, interpolative SVD
  and their bounded adaptive-result bridges also opt into the prototype.
  Reviewed paired incomplete-beta value/inverse bridges also opt into the prototype.
  Reviewed descriptive-statistics slice bridges also opt into the prototype.
  Reviewed hypothesis-test, built-in/custom-statistic/custom-generator resampling,
  association/regression and contingency/meta-analysis bridges
  also opt into the prototype. Reviewed multiple-comparison and simultaneous-interval
  bridges also opt into the prototype. Reviewed binned-statistic bridges also opt in.
  Reviewed real/complex RBF interpolation constructor and evaluation bridges
  also opt into the prototype.
  Reviewed nearest/linear/Clough-Tocher interpolation, griddata and Delaunay
  triangulation bridges also opt into the prototype.
  Reviewed one-dimensional real/complex spectral-estimator record bridges also opt in.
  Reviewed multidimensional spectral, inverse-STFT and overlap-check bridges also opt in.
  Reviewed owned single/multichannel STFT, spectrogram and inverse-stream bridges
  also opt into the prototype.
  Reviewed ShortTimeFFT constructor, coordinate, one-/multidimensional transform,
  inverse-method and owned-component getter bridges also opt into the prototype.
  Reviewed convolution/correlation function-result and rank-dispatch bridges also
  opt into the prototype.
  Reviewed CZT/zoom-FFT point, plan and rank-one through rank-fifteen transform
  bridges also opt into the prototype.
  Reviewed wavelet sample, CWT and ridge-peak callback/capacity bridges also opt
  into the prototype.
  Reviewed relative-extrema predicate/mask, two-dimensional FIR and Remez design
  bridges also opt into the prototype.
  Reviewed one-/two-dimensional signal-spline coefficient, evaluation, grid and
  symmetric-IIR bridge procedures also opt into the prototype.
  Reviewed spatial order/separable filters, SciPy-style symmetric-IIR and
  Whittaker-Henderson result bridges also opt into the prototype.
  Reviewed matrix-free ID/SVD capacity bridges and dense/operator spectral-norm
  and randomized-rank estimator procedures also opt into the prototype.
  Reviewed Fourier/real-to-real/Hankel forwarding bridges and owned FFT-plan
  bridge procedures also opt into the prototype.
  Reviewed signal-window forwarding and allocated DPSS-result capacity bridges
  also opt into the prototype.
  Reviewed direct-form/SOS filtering, state initialization and real/complex
  forward/backward filtering bridges also opt into the prototype, including
  optional runtime-rank state arrays and packed SOS state vectors.
  Reviewed real/complex native SVD and QR overloads also opt into the prototype.
  Reviewed real/complex native LU and ordinary/generalized eigenvalue overloads
  also opt into the prototype.
  Reviewed real/complex symmetric/Hermitian eigenvalue overloads also opt in.
  Reviewed dense triangular, reusable LU/Cholesky and determinant/inverse overloads
  also opt into the prototype.
  Reviewed packed-band solves and reusable band LU/Cholesky overloads also opt in.
  Reviewed Toeplitz constructors/solvers and tridiagonal/banded eigenvalue overloads
  also opt into the prototype.
  Reviewed Hessenberg, polar, Hermitian pseudoinverse, matrix exponential and
  exponential Frechet derivative overloads also opt into the prototype.
  Reviewed matrix root/sign/logarithm/power and exponential-condition overloads,
  including their public dense backend helpers, also opt into the prototype.
  Reviewed matrix trigonometric, Sylvester/Lyapunov and algebraic Riccati overloads
  also opt into the prototype.
  Reviewed Schur/QZ decompositions, real-factor conversion/checking and copied
  generalized-Schur ordering bridges also opt into the prototype.
  Reviewed balancing, Procrustes, analytic matrix-function overloads and bounded
  subspace result bridges also opt into the prototype.
  Reviewed structured-matrix numeric constructors, native constructor batches,
  circulant solves and Toeplitz/Hankel/convolution products also opt in.
  Reviewed Khatri-Rao overloads, tagged block shape queries and block-assembly
  bridge procedures also opt in.
  Reviewed LDL/RQ factorization and QR update/insertion/deletion overloads also
  opt into the prototype.
  Reviewed compact QR application/multiplication, cosine-sine decomposition,
  real eigenbasis conversion and SVD diagonal construction overloads also opt in.
  Reviewed multirate/Fourier-resampling, Hilbert, detrending and
  Savitzky-Golay utility bridge procedures also opt into the prototype.
  Reviewed filter-design, analog-prototype, frequency-response/transform and
  TF/ZPK/SOS conversion bridge procedures also opt into the prototype.
  Reviewed analog-frequency-grid and polynomial-root capacity bridges also opt in.
  Reviewed state-space, transfer-function/ABCD normalization, continuous-to-discrete
  and matrix-exponential bridges also opt in.
  Reviewed LTI frequency/Bode, MIMO-plan preparation, evaluation and property
  bridges also opt in.
  Reviewed native LTI model, balanced-result and continuous/discrete simulation
  bridges also opt into the prototype.
  Reviewed pole-placement, partial-fraction/root-grouping, peak measurement and
  waveform/periodic-signal bridges also opt into the prototype.
  Reviewed cubic and real/complex power-/Bernstein-basis polynomial ownership,
  construction, evaluation, calculus, conversion, extension and native-root
  bridge procedures also opt into the prototype.
  Reviewed B-spline construction, evaluation, calculus, knot insertion, design
  matrix and PPoly conversion bridge procedures also opt into the prototype.
  Reviewed real/complex barycentric, Krogh and Floater-Hormann construction,
  evaluation, derivative, getter and transactional-update bridges also opt in.
  Reviewed real/complex legacy interpolation, smoothing with selected-penalty
  outputs and snapshot polynomial-root callback bridges also opt in.
  Reviewed FITPACK tuple construction/getters, fitting, evaluation, scalar
  calculus and explicit-continuation bridges also opt into the prototype.
  Reviewed real/complex AAA construction, evaluation, copied-field, spectrum
  and cleanup bridges also opt into the prototype.
  Reviewed grid-axis record, real/complex regular-grid construction/evaluation
  and interpn bridges also opt into the prototype.
  Reviewed real CSR/CSC/DIA/BSR, complex CSR/CSC, complex COO-ND record and
  copied sparse-field constructor/getter bridges also opt into the prototype.
  Reviewed real COO, real/complex ND COO, tensor operations, opaque selectors,
  real masks/filtering/editing and copied COO-field bridges also opt in.
  Reviewed Boolean/count COO, DOK/LIL, random/diagonal constructor and grid
  Laplacian forwarding and copied-field bridges also opt in.
  Reviewed graph ownership, traversal/path, Laplacian/flow, bipartite matching
  and copied CSR graph-field bridges also opt in.
  Reviewed real sparse iterative/least-squares, direct-solve, LU/ILU factor,
  selected spectral, matrix-function and matrix-norm bridges also opt in.
  Reviewed persistent sparse solver basis/state bridges also opt in.

  Reviewed complex sparse iterative, least-squares, direct/triangular and LU/ILU
  factor bridges also opt into the prototype.
  Reviewed complex sparse eigenvalue/SVD, reusable shift-cache, exponential and
  analytic matrix-action bridges also opt into the prototype.

  Reviewed real sparse exponential, analytic-action and norm-estimator bridges
  also opt into the prototype.

  Reviewed aggregate distribution-score bridges also opt into the prototype.
  Reviewed scalar root-finding and scalar-minimization result/callback bridges
  also opt into the prototype.
  Reviewed flat elementwise bracketing, refinement and packed objective bridges
  also opt into the prototype.
  Reviewed vector nonlinear solver, root-dispatch and Newton-Krylov ownership,
  callback and copied-result bridges also opt into the prototype.
  Reviewed nonlinear least-squares ownership, solver/callback and copied-result
  bridges also opt into the prototype.
  Reviewed linear-optimization, assignment and monotone-regression ownership,
  solver and copied-result bridges also opt into the prototype.
  Reviewed independently shaped real and foreign-identifier argument ownership,
  typed/indexed callback and flat solver bridges also opt into the prototype.
  Keep readable shape comments
  and follow `tools/cabi_generator/README.md`. Do not apply the prototype broadly or treat
  conditional prose as verified assertions.
- Keep C ABI generator implementation project-independent. SciFort,
  fstatsmodels and fscikit-learn are compatibility targets; project-specific
  names, numerical policies, bridge procedures and Python facades belong in
  each consuming project's configuration/integration layer. Follow the
  cross-project requirements in `tools/cabi_generator/README.md`; do not claim
  support for another project without a representative compiled integration.
  Current ABI work is limited to SciFort; defer the other projects' integrations
  until explicitly requested. Preserve the tool directory as the boundary for
  eventual extraction into a separately versioned standalone generator.
- Use `newunit=` for file I/O and `i0` for unrestricted integer output.
- Put one statement on each line.
- Keep lines at or below 100 columns when practical and never exceed the
  standard free-form limit without a compelling reason.
- Avoid preprocessor use in numerical source unless portability requires it.
- Do not rely on compiler-specific name mangling, module files, or descriptors
  in the C ABI.
- Do not add global mutable state.
- Initialize procedure-local buffer pointers in the executable part with
  `nullify`, rather than declaration initializers such as `=> null()`, which
  imply `save` even in recursive procedures. Keep foreign-callable numerical
  call chains recursive so independent calls have independent local storage.
- Random-number APIs must use explicit state objects; never hide an RNG in a
  module variable.
- Do not use `stop` or `error stop` inside library code. Return NaN, status
  information, or a documented error object as appropriate.

## Numerical API rules

- Scalar distribution functions should be `pure elemental` when practical.
- Add separate bulk procedures when they reduce foreign-function overhead or
  permit better vectorized implementations.
- Use explicit and consistent parameterizations. Document `loc`, `scale`,
  shape parameters, support, and endpoint behavior.
- Invalid scalar parameters return a quiet NaN unless an API explicitly
  documents another behavior.
- Procedural and C ABI routines use integer status codes for call-level errors.
- Implement `sf`, `logcdf`, and `logsf` directly or through stable identities.
  Do not generally compute them as `1-cdf`, `log(cdf)`, or `log(1-cdf)` in
  cancellation-prone regions.
- Use log-domain formulas for densities and likelihoods where overflow or
  underflow is plausible.
- Handle NaN, positive infinity, negative infinity, support endpoints, and
  probability endpoints deliberately.
- Do not silently change behavior by compiler or optimization level.
- Binary64 is the initial public precision. Do not add generic multi-kind APIs
  until their ABI, testing, and maintenance costs are addressed.

## API and ABI rules

- The native Fortran API may use modules, generics, optional arguments, and
  derived types.
- The C ABI may use interoperable scalar types, explicit lengths,
  interoperable explicit-shape or assumed-size arrays, caller-owned memory,
  opaque `c_ptr` handles, and stable symbol names.
- Prefer thin `bind(c)` adapters with explicit-shape arrays for straightforward
  array procedures; retain assumed-shape arrays in the native numerical API.
  Document dimensions, column-major layout, buffer validity, aliasing, and error
  behavior. Use pointer-based adapters when null-buffer checks or other memory
  handling require them. Preserve existing C symbols and buffer contracts.
- Do not expose allocatable arrays, assumed-shape descriptors, Fortran
  `logical`, compiler-dependent character data, or noninteroperable derived
  types through `bind(c)`.
- Existing public Fortran names and C symbols are compatibility commitments.
  Change them only with a documented deprecation or major-version decision.
- Keep language-specific conventions such as NumPy broadcasting, R `NA`
  handling, and MATLAB dimensions in their wrapper layers.

## Testing requirements

Every numerical change must add or update tests covering the relevant subset
of:

- ordinary reference values;
- support and probability endpoints;
- invalid parameters;
- NaN and infinity behavior;
- extreme tails;
- monotonicity and nonnegativity;
- CDF/PPF and SF/ISF round trips;
- scalar and array agreement;
- identities between related distributions;
- native Fortran and C ABI agreement.

Use absolute, relative, and tail-appropriate error measures. Do not use one
blanket tolerance for every regime.

Choose test scope according to the impact of the change:

- For isolated module or test changes, run the focused tests for the changed
  behavior and relevant dependent modules and integration paths. Inspect the
  dependencies before choosing the scope. Unchanged modules do not need their
  tests rerun unless the change can affect them.
- Run the full test suite for changes to shared numerical code, dependencies,
  build configuration, scripts affecting the overall build or test process,
  broad refactoring, or changes whose effects cannot be confidently bounded.
  For isolated executable scripts, run focused checks of the affected behavior.
- Before a release or merge, run the full suite once on the final code state.
  A successful full run already covering that state satisfies this requirement;
  do not repeat it solely for subsequent documentation-only edits.

The full-suite command is:

```text
fpm test
```

When available, also run the selected tests in a debug configuration with bounds
and runtime checks. Report the test scope, why it covers the affected behavior,
and the exact compiler and commands used. If a required command could not be
run, say so plainly.

Documentation-only changes, including edits to contributor or agent
instructions, do not require `fpm build` or `fpm test`. Check the affected
content, local links, and formatting instead. Compile or run new or changed
code examples when practical, and validate changed build commands with a
focused check when needed; neither requires the full suite solely because it
appears in documentation. Do not rerun the numerical suite unless executable
behavior is also affected. Report the checks actually performed.

## Change workflow

1. Read the relevant implementation, tests, documentation, and provenance.
2. Make the smallest coherent change that satisfies the task.
3. Update tests before or with implementation changes.
4. Update API documentation, changelog, and provenance when applicable.
5. Perform the checks required by the Testing requirements section above,
   choosing focused tests or the full suite according to the change's impact.
6. Inspect the diff for accidental generated files, build artifacts, copied
   notices, API changes, and non-ASCII text.
7. Summarize what changed, what was tested, and any remaining numerical or
   portability limitations.

Do not rewrite unrelated files, perform broad formatting churn, or add a new
dependency without a clear technical and licensing justification.
