# Generated filter-design interfaces

Thirteen configured providers expose 121 C symbols and raw NumPy/ctypes methods:

| Python group | Methods | Coverage |
| --- | ---: | --- |
| `signal_design` | 36 | FIR/Kaiser design, digital responses, group delay, Butterworth and Chebyshev I |
| `signal_analog_design` | 1 | Analog Butterworth/Chebyshev transfer functions and roots |
| `signal_analog_prototypes` | 4 | Butterworth, Chebyshev I/II and Bessel prototypes |
| `signal_bessel_design` | 2 | Scalar/vector Bessel design |
| `signal_frequency_transforms` | 16 | Real/complex lowpass, highpass and band transformations |
| `signal_zpk_conversion` | 14 | Real/complex TF/ZPK/SOS conversion |
| `signal_iir_extra` | 20 | Chebyshev II, elliptic, order selection, notch/peak/comb and gammatone |
| `signal_analog_sos` | 6 | Analog root/SOS design, conversion and response |
| `signal_elliptic` | 3 | Complete elliptic integrals and analog elliptic roots |
| `signal_zpk_design` | 1 | Analog/digital IIR design retaining roots directly |
| `signal_analog` | 13 | Analog TF/ZPK responses, frequency grids and polynomial roots |
| `signal_bilinear` | 4 | Real/complex bilinear TF and ZPK maps |
| `signal_ellipap` | 1 | Normalized elliptic analog prototype |

The reusable generator creates native forwarding bridges and explicit-shape C
adapters from [forwarding recipes](../bindings/cabi_config/forwarding) and
[C policies](../bindings/cabi_config). Numerical algorithms stay native.
These raw Python groups preserve native names, defaults, status codes and records.
The 56 convenience methods under `api.signal` choose capacities, validate Python inputs
and return cropped, independently owned arrays or tuples.
The [analog-response guide](analog_response_c_api.md) describes analog grids,
bilinear maps, elliptic prototypes and the separate polynomial-root success flag.
The [state-space guide](state_space_c_api.md) covers TF/SS/ZPK conversions,
coefficient and ABCD normalization, and discretization.

## Python convenience methods

```python
b, a = api.signal.butter(4, 0.3)
sos = api.signal.ellip(4, 1.0, 40.0, [0.2, 0.5], btype="bandpass", output="sos")
z, p, k = api.signal.butter(12, 0.3, output="zpk")
w, h = api.signal.freqz(b, a, worN=512)
```

The facade covers FIR/Kaiser design; Butterworth, Chebyshev I/II, elliptic,
Bessel and generic IIR design; order selection; analog prototypes; frequency
responses and group delay; analog TF/ZPK frequency transformations; TF/ZPK/SOS
conversion; notch, peak, comb and gammatone design. Native analog, elliptic and
direct SOS/ZPK group-delay helpers are labeled SciFort extensions in docstrings.

Ordinary calls use derived buffer bounds and need no capacity-query evaluation.
Composite operations such as order-selected ZPK design invoke the corresponding
native stages. `output="zpk"` designs use root-domain prototypes, frequency maps
and the bilinear transform directly. They retain repeated zeros without a
polynomial root-recovery step. `tf2zpk` and `tf2sos` necessarily find roots from
their supplied coefficients and retain the native conditioning limitations.

The root-preserving native entry point is a SciFort extension named
`scifort_signal_zpk_design:iirfilter_zpk`. It accepts orders 1..20 and Bessel
phase/delay/magnitude normalization. Its existing `analog_zpk_result` record
holds s-plane or z-plane roots according to the `analog` flag. It follows the
existing analog designer's
real-gain rule: reject an imaginary gain exceeding
`1e-8 * max(1, abs(real(gain)))`, then store the real gain. Prewarping rejects an
unrepresentable digital scale before multiplying it. The existing native
prototype and transform bounds still apply.
The pole count is `N` for low/highpass and `2*N` for band filters. Digital zeros
have the same count as poles; analog zero counts can be smaller, including zero.

The convenience `iirdesign` default is `ftype="ellip"`, following SciPy. Its raw
counterpart retains native Butterworth default behavior. Public band aliases
such as `"low"` map to native full names. Zero frequency-bin counts map to an
explicit empty grid. Complex values are retained; only root-solver roundoff in
`tf2sos` results from mathematically real coefficient inputs is passed through
`numpy.real_if_close(tol=1000)`. Complex input coefficients never use that cleanup.
The native `sos2tf` and analog `sosfreqs` paths require real SOS arrays; complex
SOS response and root-conversion methods remain available separately.

## Python calls and result capacities

Build and load the development library using the [Python guide](../bindings/python/README.md).
For an already loaded `api`:

```python
result = api.signal_design.freqz_real(
    [0.2, 0.1], a=[1.0, -0.4], worn=32,
    n_out_frequencies1=32, n_out_response1=32,
)
if result.status:
    raise ValueError(result.status)
used = result.outputs["out_response_used1"]
response = result.outputs["out_response"][:used]

# family remains required despite the preceding optional btype input.
roots = api.signal_analog_design.analog_iir(
    1, [2.0], family="butter", roots_only=True,
    n_out_b1=0, n_out_a1=0, n_out_zeros1=0, n_out_poles1=1,
)
```

Capacity arguments are keyword-only and default to zero. Supply sufficient
extents before calling. Record arrays use caller-owned buffers;
`out_<field>_used<axis>` reports native used extents. Crop each axis accordingly.
Scalar fields use `out_<field>`. Insufficient capacity returns status 9 and
reports required extents. Check status before consuming numerical output.
Native failures retain their nonzero status; Python transport errors raise.

Only legitimately absent record fields may remain unallocated: SOS fields for
transfer-function-only or analog designs, and BA fields for analog
`roots_only=True`. Their used extents are zero. Other successful arrays must
be allocated, including zero-length arrays. Calls have independent local
storage. Inputs may be read-only; outputs must not alias inputs or be shared
between concurrent callers.

## Native conventions and dimensions

Constrained native assumed-shape arguments document shapes next to their
declarations, including private helpers. Numerator and denominator lengths are
independent. Empty root lists represent constant transfer functions where
permitted. Explicit frequency grids may be empty; default grids need positive
bin counts. SOS matrices have six columns. Response/group-delay methods require
at least one row; digital `sos2tf` accepts zero rows and returns unit polynomials.
Low/highpass design needs one critical frequency; band design needs two
increasing frequencies. FIR design permits more band edges. Minimal root-to-SOS
pairing requires no more zeros than poles; other pairings may pad root lists.

The raw `iirdesign` default is Butterworth; SciPy defaults to elliptic. Digital
frequencies use native `fs` units; analog frequencies use rad/s. TF/ZPK
conversion uses descending polynomial powers. Digital filtering SOS rows use
ascending delay powers; analog SOS rows use descending powers of `s`. Minimal
SOS factors may have leading zeros and need not be valid digital filtering
inputs. Native order bounds and status checks still apply.

C headers use explicit lengths, column-major caller-owned arrays and paired
real/imaginary complex transport. No compiler array descriptor or complex
representation crosses C. Generated contracts specify argument order, presence
flags, string enumerations and shapes:

- [Digital design](signal_design_shapes.md)
- [Analog design](signal_analog_design_shapes.md)
- [Prototypes](signal_analog_prototypes_shapes.md)
- [Bessel design](signal_bessel_design_shapes.md)
- [Frequency transforms](signal_frequency_transforms_shapes.md)
- [ZPK conversion](signal_zpk_conversion_shapes.md)
- [Additional IIR design](signal_iir_extra_shapes.md)
- [Analog SOS](signal_analog_sos_shapes.md)
- [Elliptic helpers](signal_elliptic_shapes.md)
- [Root-preserving design](signal_zpk_design_shapes.md)
- [Analog responses and roots](signal_analog_shapes.md)
- [Bilinear maps](signal_bilinear_shapes.md)
- [Elliptic prototype](signal_ellipap_shapes.md)

The production integration tests cover all 121 methods against public SciPy
outputs, independent threads, empty arrays, optional fields, invalid inputs,
capacities, band filters, NumPy layouts and strict C11/C++11 clients. Reference
tests call installed SciPy; they copy no SciPy numerical implementation.
Facade tests additionally exercise family/output combinations, all four band
types, Bessel normalizations, exact repeated roots, automatic capacities and
read-only inputs shared by independent threads. A compiled native client checks
root-design endpoints and invalids with bounds checks and floating-point traps.
