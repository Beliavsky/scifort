# Zeta and exponential-integral interfaces

Eight required-argument methods extend `api.special` to 140 methods and 420 C
symbols. Two paired integrals have scalar and array adapters in `api.integrals`,
adding four C symbols. No generator backend or numerical algorithm changed.

| Python call | Meaning and domain |
| --- | --- |
| `special.zeta(s,q)` | Native SciPy-style two-argument real Hurwitz zeta. Requires s>=1; s=1 gives infinity. Positive q is the usual domain; nonpositive noninteger q is also supported for integral s. |
| `special.riemann_zeta(s)` | Required-argument spelling of native zeta(s), including real analytic continuation. This is the one-argument SciPy zeta operation. |
| `special.zetac(s)` | Riemann zeta minus one, retaining the small positive tail at large s. |
| `special.hurwitz_zeta(s,q)` | Stricter native positive-shift kernel: finite s>1 and finite q>0. |
| `special.hurwitz_zeta_derivative(s,q)` | Exponent derivative for finite s>1, q>0; **SciFort extension**. |
| `special.exp1(x)` | Real E1 for x>=0, including positive infinity. |
| `special.expi(x)` | Principal real Ei on the extended real line. |
| `special.expn(n,x)` | Generalized E_n, finite exact integer n>=0 and x>=0. |
| `integrals.sici(x)` | Scalar paired sine and real cosine integrals. |
| `integrals.shichi(x)` | Scalar paired hyperbolic sine and real cosine integrals. |
| `integrals.sici_array(x)` | Matching one-dimensional paired output arrays. |
| `integrals.shichi_array(x)` | Matching one-dimensional paired output arrays. |

## Numerical contracts

The wrappers preserve the existing native limits and NaN/infinity behavior.
They do not establish uniform relative accuracy over all binary64 inputs.
The positive-shift zeta kernel and exponent derivative use a fixed
Euler-Maclaurin budget; extreme parameter combinations can overflow native
intermediates. Negative-q continuation can lose relative accuracy near a zero.

Riemann zeta has value -1/2 at zero, zeros at negative even integers, a positive
infinite pole at one, and limit one at positive infinity. Negative infinity
gives NaN. Zetac retains zeta(s)-1 after zeta(s) has rounded to one.
The stricter positive-shift helpers reject s<=1, q<=0 and nonfinite inputs,
whereas the SciPy-style `zeta(s,q)` retains its broader native endpoint rules.
In particular, its poles at nonpositive integral q give positive infinity;
invalid nonintegral negative-base powers give NaN. Its extreme infinite-order
conventions are those of the native source and are not broadened here.

E1 gives positive infinity at zero and zero at positive infinity; negative
inputs give NaN. Ei gives negative infinity at zero, positive infinity at
positive infinity and negative zero at negative infinity. Large positive Ei
can overflow. E_n at zero gives infinity for n=0 or 1 and 1/(n-1) otherwise.
At positive infinity E_n is zero.

The E_n adapter checks finite exact integrality and
0<=n<=min(huge(default_integer),2147483647) before conversion. Invalid orders
give numerical NaN with call-level status zero. The native integer API is
unchanged; native iteration budgets still limit extreme finite parameters.

Sici uses the real even Ci branch at finite negative x. Si is odd, with limits
+/-pi/2 at signed infinity. Ci gives negative infinity at zero, zero at positive
infinity and NaN at negative infinity under the native contract. Shi is odd;
real Chi is even at finite arguments. At zero Shi retains signed zero and Chi
is negative infinity; signed infinite inputs give signed infinite Shi and
positive infinite Chi. NaNs propagate. Shichi retains the existing Ei/E1
identity and its cancellation limits for very small arguments.

## Array and status contracts

Each `special` method has scalar, pointer-bulk and explicit-shape elementwise
symbols. Bulk varies the first mathematical argument; the others are scalar.
Python supports broadcasting, contiguous binary64 `out`, empty arrays and
conversion of strided/read-only/nonnative-endian inputs. Numerical NaNs and
infinities are results rather than call-level errors. Existing
[special-function buffer rules](distribution_special.md) apply.

Paired C symbols are `scifort_sici_f64`, `scifort_shichi_f64`,
`scifort_sici_array_f64` and `scifort_shichi_array_f64`; see the
[generated header](../include/scifort_generated_integrals.h). Array lengths use
C int, with n>=0. The input and both separate outputs require n contiguous
doubles and must not overlap. All array buffers must be valid and non-NULL, even for zero extents, as stated
in the generated header; use dummy storage for empty C arrays. Explicit-shape
adapters do not validate NULL pointers.
Negative lengths return status 1 before numerical evaluation; valid calls give
status zero, including numerical NaNs/infinities.

Python paired calls return `ArrayResult`, with `status` and an `outputs`
dictionary keyed by `si`/`ci` or `shi`/`chi`. Scalar calls take one scalar;
array calls take one rank-one input and optionally an `out` dictionary of
matching writable contiguous binary64 outputs. Arrays preserve their length;
these paired methods do not add NumPy broadcasting. Layout conversion and
output alias/shape/type checks use the existing array runtime.

```python
z = api.special.zeta(2.5, [1.0, 2.0])
r = api.special.riemann_zeta([-2.0, 0.0, 2.0])
t = api.special.zetac(100.0)
e = api.special.expn(2.0, [0.0, 1.0, 100.0])
pair = api.integrals.sici_array([0.0, 1.0, 10.0])
si, ci = pair.outputs["si"], pair.outputs["ci"]
```

## Shape documentation and provenance

The paired native bridges document n=size(x)>=0 and matching shape-(n)
outputs, including empty calls and mismatched-length status. The native
Chebyshev helper now states d=degree>=0, size(p)>=d+3 and p(2)/=0, explaining
the transform and coefficient entries. This native change is comments only.
The zeta source has no assumed-shape dummy arrays. The new paired bridge is
a reviewed opt-in for the existing structured shape prototype: its dimension,
minimum and empty behavior are checked against the manifest. No numerical
source helper is opted in.

The zeta, exponential-integral and MATH77 provenance and notices remain
unchanged; see [CODE_PROVENANCE.md](../CODE_PROVENANCE.md). Forwarders,
configuration and interface tests are original MIT SciFort code. No upstream
implementation, coefficient or dependency was imported. Fixed exponent-
derivative references were computed with mpmath 1.3.0 at 70 decimal digits
for exact binary64 inputs. Other independent references use installed public
SciPy APIs and recurrence/continuation identities. Saved references add no
runtime or test dependency.

The tail tests use the independent 70-digit mpmath value
E_100(50)=1.2915478777847485e-24: installed SciPy 1.15.3 differs by about
1.3e-7 relative, whereas the native result differs by one binary64 rounding
unit. At s=1000, the zeta-minus-one reference is 2^-1000; the remaining
positive Dirichlet series is below 1e-175 relative to this leading term.
SciPy 1.15.3 returns zero there despite a representable normal binary64 result.
These independent references preserve the existing error budgets.
