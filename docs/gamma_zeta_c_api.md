# Gamma, digamma and zeta C/Python interfaces

Twelve new interfaces complete the existing native complex gamma, digamma/psi
and Riemann-zeta overloads. The real gamma, beta, generalized binomial,
Pochhammer, polygamma and zeta methods already have C/Python interfaces in
`api.special`; their public names and behavior are preserved.

| Python group | Single-point methods and corresponding `_array` methods | New interfaces |
| --- | --- | ---: |
| `complex_gamma_values` | `gamma`, `loggamma`, `rgamma` | 6 |
| `complex_digamma_values` | `digamma`, `psi` | 4 |
| `complex_zeta_values` | `zeta` | 2 |

The existing real methods checked alongside them are `gamma`, `gammasgn`,
`loggamma`, `multigammaln`, `rgamma`, `beta`, `binom`, `poch`, `polygamma`,
`riemann_zeta`, `zeta`, `zetac`, `hurwitz_zeta` and
`hurwitz_zeta_derivative`. Each has scalar, uniform-parameter vector and
elementwise C paths. The checked legacy names are unchanged.

## Python arguments and results

Complex single-point methods accept rank-one arrays of length one. Bulk
methods evaluate each element of a rank-one array; empty inputs are valid.
Each method returns an `ArrayResult` with `status` and a complex128 `value`
array of the input length. Real numeric arrays are promoted to complex128.

```python
import scifort

api = scifort.API("path/to/scifort.dll")
gamma = api.complex_gamma_values.gamma([2.5 + 1j])
loggamma = api.complex_gamma_values.loggamma_array([2.5 + 1j, -3.2 + 0.7j])
psi = api.complex_digamma_values.psi([3 + 4j])
zeta = api.complex_zeta_values.zeta_array([2 + 3j, 0.5 + 14j])
```

Use explicit complex inputs when the sign of an imaginary zero matters:
`complex(-3.2, 0.0)` and `complex(-3.2, -0.0)` select opposite sides of the
log-gamma cut. The new groups expose the existing native scalar overloads;
they do not add complex beta, polygamma or Hurwitz-zeta implementations.

The native modules inspected for this batch have no assumed-shape dummy
arrays. Every new bridge array documents its shape, dimension relationship,
minimum extent and permitted empty bulk calls. Single-point bridges explicitly
require length one. Generated explicit-shape declarations omit redundant shape
annotations and inherit module imports and implicit typing rules.

- [Gamma bridge shape contracts](complex_gamma_values_shapes.md)
- [Digamma bridge shape contracts](complex_digamma_values_shapes.md)
- [Zeta bridge shape contracts](complex_zeta_values_shapes.md)

## Gamma and log-gamma conventions

The numerical implementations are unchanged. `gamma` evaluates Gamma,
`rgamma` its reciprocal, and `loggamma` the analytic logarithm of Gamma with
its native cut on the negative real axis. This logarithm need not equal the
principal logarithm of the complex Gamma value.

For finite negative noninteger `x`, let `k=floor(-x)+1`. Exact-axis
`loggamma(complex(x,+0.0))` has imaginary part `-k*pi`, and the negative-zero
side has imaginary part `+k*pi`. At positive real inputs all three routines
preserve the sign of the input imaginary zero. Complex gamma and log-gamma
return complex NaN at nonpositive integer poles, including zero; reciprocal
gamma returns zero with the input imaginary zero. These complex pole rules
are distinct from the existing real gamma signed-infinity behavior at zero.

Gamma and log-gamma return complex NaNs for nonfinite input components.
Reciprocal gamma retains the native special case of zero at negative real
infinity, and otherwise returns complex NaNs for nonfinite components.
Overflow and underflow retain native component signs and numerical results.

Finite nonreal inputs to these three ABI methods require
`abs(real(z))<=1e6`. This SciFort bridge policy prevents unsafe conversion in
the native default-integer recurrence-shift calculation. It is not a native
API restriction or an accuracy guarantee near the limit. Exact-real inputs
bypass that helper and this ABI bound; nonfinite inputs retain native handling.
If any bulk element violates the bound, status is one, no native element is
evaluated and the whole caller-owned complex output remains unchanged.

## Digamma and psi

`psi` is an alias of `digamma`. The native implementation uses recurrence,
reflection and an asymptotic expansion, with the existing real kernel on the
finite nonpole real axis. Exact real-axis imaginary zeros retain their sign.
Nonpositive integer poles return complex NaN. Nonfinite cases retain native
limits, including `digamma(i*infinity)=(infinity,pi/2)` and positive real
infinity with finite imaginary component giving an infinite real component
and signed-zero imaginary component. NaN input components give complex NaN.

The new wrappers impose no extra parameter range on digamma/psi. Numerical
accuracy and extreme-argument limitations remain those of the native routines.

## Riemann and Hurwitz zeta

The new complex `zeta` overload supports Riemann zeta only. Exact-real inputs
dispatch to the existing real Riemann implementation and preserve imaginary
signed zero. Examples include `zeta(0j)=-1/2`, the negative-even trivial zeros,
the positive-infinite real pole at one and `zeta(+infinity+0j)=1+0j`.
An exact-axis NaN real input retains the real kernel's NaN plus imaginary zero.

For nonreal inputs the native complex kernel requires finite components,
`abs(real(z))<=1e4` and `abs(aimag(z))<=1e5`. It returns complex NaNs outside
those bounds, in its tiny overflow-guard disk around the pole, and for
unrepresentable reflected values. Those are native numerical results with
status zero, rather than bridge range errors. No new accuracy claim is made at
the limits. The bounded Euler-Maclaurin work and reflection formula are unchanged.

The existing real `api.special.zeta(s,q)` retains its SciPy-style real Hurwitz
conventions; `riemann_zeta(s)` omits the shift. The existing
`hurwitz_zeta(s,q)` and `hurwitz_zeta_derivative(s,q)` use the positive-shift
native kernel, requiring finite `s>1` and finite `q>0`. The latter differentiates
with respect to the exponent `s` and is a **SciFort extension**. These real
methods retain their numerical NaNs for invalid parameters. Existing real
polygamma and multivariate-gamma integer-valued parameter conversion guards
also remain unchanged.

## C layout, status and caller buffers

C symbols are `scifort_complex_METHOD_f64` and
`scifort_complex_METHOD_array_f64`. Complex arrays use pairs of doubles, real
component first, corresponding to physical Fortran shape `(2,one)` or
`(2,count)`. C supplies the extent as an interoperable integer. Single-point
extents must equal one; bulk extents may be zero. No complex ABI layout,
allocatable result or compiler descriptor is exposed.

Status zero means a valid native call, including numerical NaNs/infinities.
Status one means an invalid extent, bridge shape or gamma ABI range. Complex
outputs are staged and published only on status zero. C callers must supply
contiguous, nonoverlapping buffers and valid non-null pointers, including
empty array calls and scalar status outputs. Negative extents are rejected
before native bridge execution and preserve output buffers.

Python `out={"value": buffer}` accepts writable native-endian complex128 arrays
with the exact result shape. Overlap with inputs, wrong shape/dtype and
read-only outputs are rejected. A successful call returns the same buffer
object; a gamma range error preserves every entry.

## Provenance and validation

The bridges are original MIT transport around existing kernels. Gamma and
digamma retain their independently implemented DLMF provenance. Complex zeta
retains its adaptation from Alexey Kuznetsov's implementation, including the
BSD-3-Clause header, upstream commit and
[full license](../LICENSES/kuznetsov-zeta-BSD-3-Clause.txt) recorded in
[CODE_PROVENANCE.md](../CODE_PROVENANCE.md). MIT transport does not relicense
that numerical dependency. No third-party implementation or dependency is added.

Eight focused tests pass in checked and optimized builds. They cover all 12
new native/C paths, the 42 legacy real C paths above, C11/C++11 clients,
ordinary and stored high-precision references, poles, branch cuts, signed zero,
NaN/infinity behavior, gamma/zeta range policies, real/complex agreement,
identities, derivatives, empty calls and caller-owned buffers. Six unchanged
native regression programs also pass: complex gamma, complex digamma, complex
zeta, real gamma family, gamma combinatorics and real zeta/Spence. A test-only
overload module reproduces the required umbrella imports without rebuilding
unrelated modules.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Checked flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Exact local CMD commands:

```bat
set SCIFORT_GAMMA_ZETA_PYTHON=%CD%\build\gamma-zeta-work\python\_generated.py
set SCIFORT_GAMMA_ZETA_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_gamma_zeta_c_api.py -v
set SCIFORT_GAMMA_ZETA_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_gamma_zeta_c_api.py -v
set SCIFORT_GAMMA_ZETA_PYTHON=
set SCIFORT_GAMMA_ZETA_BASELINE=
```

The local focused builds recompile gamma, digamma, real/complex zeta,
combinatorics, Spence, the factorial/Bessel/hypergeometric dependencies needed
by the shared real adapter, bridges, adapters and clients with the compiler
above. Other unchanged dependencies use cached DLLs built with gfortran
17.0.0 20260510. Without overrides, the harness uses the normal binding build
helper and repository-generated Python classes. Local policy files and scripts
under `build/` are work products; maintained manifests and tests are checked in.

The numerical kernels, shared real bridge and reusable generator implementation
are unchanged, so this integration uses bounded focused checks. Full `fpm test`
and the unchanged generator unit suite are not rerun. Linux/macOS checks are
not performed. Repository regeneration is checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The generated-artifact check covers 1152 pipeline artifacts. The scoped audit
includes the existing real bridge to trace both real and complex call chains:
152 configured bridges and 16 reachable native exports, with zero remaining
candidates, unresolved exports or source-inspection errors. The 152 include
the full shared real bridge, rather than 152 newly added interfaces. Source
ASCII, Fortran line lengths, local links, notices and the final diff are checked.
The historical whole-project API inventory is not refreshed.
