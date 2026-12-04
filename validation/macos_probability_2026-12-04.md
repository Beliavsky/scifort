# macOS hypergeometric and Pochhammer failures, 2026-12-04

## Hypergeometric quantile

The reported macOS failure returned 156 for
`hypergeom_ppf(1-1e-10,10000,2500,400)`, whose reference is 157.
An integer quantile discrepancy is not fixed by allowing an absolute error of
one. Exact binomial-coefficient sums confirm the reference:

| Quantity | Value, rounded for display |
| --- | ---: |
| Binary64 `1-p`, where `p=1-1e-10` | 1.000000082740371e-10 |
| Exact combinatorial `SF(156)` | 1.010965655475270e-10 |
| Exact combinatorial `SF(157)` | 4.967856064702752e-11 |

Thus `SF(156) > 1-p >= SF(157)`, so the smallest valid quantile is 157.
The checker performs this proof with Python integers and `Fraction`; only
the displayed table uses rounded floating-point numbers. The defining
[hypergeometric PMF](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.hypergeom.html)
is its independent mathematical reference.

Previously, PPF always compared a computed CDF against the supplied probability,
and ISF always compared a computed survival function. Each finite tail is
accumulated independently through log-gamma identities. Small platform-dependent
absolute errors near one can then change the selected integer. The correction
uses the smaller computed tail at each candidate count: a CDF comparison if
`CDF <= SF`, otherwise an SF comparison. This choice is independent of the
input probability, preserving a consistent predicate when adjacent
probabilities straddle one half. Endpoints, location handling and tail
accumulation are unchanged.

The independent checker also exposed the inverse-survival version of the bug
on Windows gfortran 17 before the fix. For the same parameters and probability
with location `-17.25`, the old ISF returned `31.75` instead of `32.75`.
The corrected implementation passes that case and the reported PPF regression.

## Pochhammer test

`poch(3,-2)` is mathematically `Gamma(1)/Gamma(3)=0.5`. Its native path computes
the log-gamma difference and then `exp`; it does not use an exact reciprocal
integer product. Requiring zero error was therefore too strict for differing
math libraries. The single check now uses relative tolerance `4e-15`, matching
the scale of the neighboring ordinary Pochhammer gamma-ratio checks. At 0.5
this permits absolute error `2e-15`.

The Pochhammer implementation, its other tests, gamma algorithms and coefficients
are unchanged. This adjustment does not relax the hypergeometric integer checks.

## Tests and results

The new native [quantile test](../test/test_hypergeom_quantile_tails.f90)
passes 72 checks, covering six upper-tail probabilities through
`nearest(1,-1)`, exact PPF and ISF results, predecessor bracketing in the small
tail, complementary-tail agreement, shifted and elemental calls, point masses,
endpoints, NaNs, uniform/elementwise C ABI paths and monotonicity around one half
for symmetric distributions. Existing family-reference
expectations are unchanged, and a scalar C ABI check requires 157 explicitly.

The independent
[checker](check_hypergeom_quantile_tails.py) and
[driver](hypergeom_quantile_driver.f90) verify 294 PPF/ISF pairs across seven
parameter sets, fourteen binary64 probabilities, and three locations. They
include endpoint laws, rare tails and degenerate supports. No SciPy or mpmath
dependency is needed for these exact combinatorial references.

| Environment | Configuration | Results |
| --- | --- | --- |
| Windows, WinLibs gfortran 16.2.0 r3 | checked and optimized | 72 quantile checks, gamma tests, 294 exact pairs and dependent random-table native/C tests passed in each profile |
| Windows, Equation gfortran 17.0.0 20260510 experimental | checked and optimized | Same focused checks passed; original beta-binomial/hypergeometric/negative-hypergeometric/Boltzmann family test also passed |
| Linux x86-64, Compiler Explorer gfortran 14.2 | checked | 72 quantile checks and gamma tests passed |
| Linux x86-64, Compiler Explorer gfortran 16.2 | checked | 72 quantile checks and gamma tests passed |

Checked builds used `-O0 -g`; optimized builds used `-O3`. All used
`-fcheck=all -fbacktrace -Werror=implicit-interface -std=f2018`.
Compiler executables were `C:\gcc16\mingw64\bin\gfortran.exe` and
`C:\equation\bin\gfortran.exe`; each process prepended its own compiler
directory to PATH.

The four Windows builds freshly compiled the dependency closure of the gamma
combinatorics, hypergeometric probability, multivariate hypergeometric and
random-table generated interfaces: 20 source files from the current build plan.
They include the changed native module and the dependent multivariate
hypergeometric/table samplers. Objects and modules were isolated under
`build/macos-probability-gcc16-debug`, `...-gcc16-release`,
`...-gcc17-debug` and `...-gcc17-release`.

The gamma test was copied to the ignored build directory, changing only the
umbrella import to direct imports of `scifort_gamma_combinatorics` and
`scifort_special_elementary`. Its calculations and assertions were retained.
For the original family test, the new gfortran 17 hypergeometric object was
linked before the existing unchanged FPM archive
`build/gfortran_3C159EB802C22FB9/scifort/libscifort.a`, with module search
path `build/gfortran_2806A042DAA8BBF7`. Cached dependencies retain their
existing build configuration; the changed module was compiled with the stated
options. That test includes scalar RNG, fitting and original C ABI paths.

Linux checks concatenated each focused dependency closure and test into one
source for the documented
[Compiler Explorer API](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md),
using IDs `gfortran142` and `gfortran162`, checked options above,
`executorRequest: true`, `execute: true` and `allowStoreCodeDebug: false`.
Compilation and execution returned zero. These are Linux checks, not execution
on the GitHub macOS runner; macOS confirmation remains for the next Actions run.

To run the affected native tests through FPM in CMD:

```bat
fpm test --profile debug --target test_hypergeom_quantile_tails
fpm test --profile debug --target test_special_gamma_combinatorics
fpm test --profile debug --target test_betabinom_hypergeom_nhypergeom_boltzmann
```

The standalone reference command used for every Windows compiler/profile was:

```bat
python validation\check_hypergeom_quantile_tails.py build\macos-probability-gcc17-debug\hypergeom_quantile_driver.exe
```

The other three invocations substituted their corresponding directory names.
The driver was linked from `validation/hypergeom_quantile_driver.f90` and the
fresh dependency objects with the compiler/options listed above.

The C/Python catalog was regenerated and all 964 artifacts read back against
the computed artifact plan. After the final candidate-based tail selection,
the native-source fingerprint was refreshed only after checking that module
and USE dependencies were unchanged; all 635 final source hashes matched.
Generated wrappers, Python runtime code and numerical dependency declarations
were unchanged. Source ASCII/line lengths, local documentation links, unattended
test layout and diff whitespace were checked.

The finite-tail algorithms are unchanged. In particular, exact inverse decisions
for probabilities within the existing tail-sum error of a CDF jump are not newly
guaranteed. The median regressions check monotonicity, not correct rounding of
every symmetric CDF tie. Improving those original tail sums is separate work.

The full FPM suite was not rerun for this bounded native-module/test change.
Unchanged gamma implementation and unrelated modules were not modified. The
existing CI debug step will run the full suite, including the new native test.

## Follow-up: beta integer cancellation assertion

The subsequent macOS job reported `beta integer cancellation one`. Its
`beta(-2,1) = -0.5` reference is mathematically exact, but the implementation
evaluates `exp(gammaln(1)-gammaln(3)+gammaln(2))` and applies a negative sign.
The intermediate logarithms and exponential need not recover an exact binary
half across math libraries. The supplied log did not include the actual value,
so the magnitude of the macOS discrepancy has not yet been measured.

An audit of all remaining zero-tolerance assertions in this test found four
finite gamma-ratio cases: `beta(-2,1)`, `beta(-2,2)`, `poch(-2.5,1)` and
`poch(-2.5,2)`. They now use relative tolerances `3e-15` for beta and `4e-15`
for Pochhammer, matching neighboring reference checks. Explicit zero/one
branches and the small integer binomial direct-product check remain exact.
Elemental cancellation and both beta argument orders have added coverage.
Test helpers now report every failing assertion before returning nonzero,
including actual and expected values for numerical failures.

Only the test and documentation changed in this follow-up. No implementation,
coefficients, public interface, build plan or provenance notices changed.
The updated gamma test passed on Windows gfortran 16.2.0 r3 and
17.0.0 20260510 experimental at both `-O0 -g` and `-O3`, with
`-fcheck=all -fbacktrace -Werror=implicit-interface -std=f2018` in all cases.
These checks recompiled the updated test, using the direct imports described
above, and linked the unchanged dependency objects from the four isolated
build directories. The compile command for each directory was:

```text
<compiler> <optimization> -fcheck=all -fbacktrace -Werror=implicit-interface -std=f2018 -I <directory> <directory>/test_gamma.f90 <directory>/*.o -o <directory>/test_gamma.exe
<directory>/test_gamma.exe
```

The object wildcard above describes the expanded object list passed to the
compiler by the validation script; it is not a CMD command to copy verbatim.
Compiler Explorer Linux gfortran 14.2 and 16.2 also passed the updated test
with the checked options and API configuration described above. These checks
cover the only changed executable, so unrelated numerical tests were not rerun.
Actual macOS behavior still needs confirmation from the next Actions run.
