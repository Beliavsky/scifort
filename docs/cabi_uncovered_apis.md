# Public API coverage candidates

Explicit module-level public exports in the requested native sources only.

Incomplete: false

| Classification | Count |
| --- | ---: |
| configured | 186 |
| reachable_from_c | 1155 |
| candidate | 317 |
| unresolved_export | 147 |
| source_errors | 0 |
| public_exports | 1805 |

## Interpretation

- C reachability is an observed call path, not a reviewed native-to-C argument contract.
- Same-module calls and explicit ONLY imports/renames are followed conservatively; generic overloads are not selected.
- Wildcard imports, external procedures, procedure pointers and type-bound calls are not resolved.
- Unresolved exports (including public types/constants/reexports) and unparsed files are not declared missing APIs.
- Array declarations are reported; mathematical shape constraints require a separate manual review.
- Audit-only projections may omit long literal integer table values; declarations and original source hashes are retained.
- Audit-only syntax projections preserve assumed-rank metadata and visit all SELECT RANK branches; they never feed wrapper generation.
- Default-public modules expose known local/ONLY declarations; wildcard reexports remain unresolved.

## Candidates without configured or observed C reachability

| Source | Module | Export | Kind | Declared arrays (shape review required) |
| --- | --- | --- | --- | --- |
| [src/special/airy.f90](../src/special/airy.f90) | scifort_airy | ai_zeros | subroutine | a: :, ap: :, ai: :, aip: : |
| [src/special/airy.f90](../src/special/airy.f90) | scifort_airy | airy | generic |  |
| [src/special/airy.f90](../src/special/airy.f90) | scifort_airy | airye | generic |  |
| [src/special/airy.f90](../src/special/airy.f90) | scifort_airy | bi_zeros | subroutine | b: :, bp: :, bi: :, bip: : |
| [src/special/airy.f90](../src/special/airy.f90) | scifort_airy | itairy | subroutine |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | assoc_legendre_p | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | assoc_legendre_p_all | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | assoc_legendre_p_derivatives | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | legendre_p | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | legendre_p_all | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | legendre_p_derivatives | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | lpmv | function |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | lqmn | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | lqn | generic |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | sph_harm_y | function |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | sph_harm_y_all | subroutine | values: :, :, :, : |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | sph_harm_y_derivatives | subroutine | values: 0 : diff_n, 0 : diff_n |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | sph_legendre_p | function |  |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | sph_legendre_p_all | subroutine | values: :, :, : |
| [src/special/associated_legendre.f90](../src/special/associated_legendre.f90) | scifort_associated_legendre | sph_legendre_p_derivatives | subroutine | values: 0 : diff_n |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | iv_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | ive_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | ivp_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | jn_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | jv_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | jve_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | jvp_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | kv_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | kve_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | kvp_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | yv_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | yve_complex | function |  |
| [src/special/bessel_complex.f90](../src/special/bessel_complex.f90) | scifort_bessel_complex | yvp_complex | function |  |
| [src/special/bessel_derivatives.f90](../src/special/bessel_derivatives.f90) | scifort_bessel_derivatives | ivp | function |  |
| [src/special/bessel_derivatives.f90](../src/special/bessel_derivatives.f90) | scifort_bessel_derivatives | jvp | function |  |
| [src/special/bessel_derivatives.f90](../src/special/bessel_derivatives.f90) | scifort_bessel_derivatives | kvp | function |  |
| [src/special/bessel_derivatives.f90](../src/special/bessel_derivatives.f90) | scifort_bessel_derivatives | yvp | function |  |
| [src/special/bessel_integrals.f90](../src/special/bessel_integrals.f90) | scifort_bessel_integrals | it2i0k0 | subroutine |  |
| [src/special/bessel_integrals.f90](../src/special/bessel_integrals.f90) | scifort_bessel_integrals | it2j0y0 | subroutine |  |
| [src/special/bessel_integrals.f90](../src/special/bessel_integrals.f90) | scifort_bessel_integrals | iti0k0 | subroutine |  |
| [src/special/bessel_integrals.f90](../src/special/bessel_integrals.f90) | scifort_bessel_integrals | itj0y0 | subroutine |  |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | jn | function |  |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | jve | function |  |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | yv | function |  |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | yve | function |  |
| [src/special/bessel_misc.f90](../src/special/bessel_misc.f90) | scifort_bessel_misc | besselpoly | function |  |
| [src/special/bessel_misc.f90](../src/special/bessel_misc.f90) | scifort_bessel_misc | lmbda | subroutine | values: :, derivatives: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | jn_zeros | subroutine | zeros: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | jnjnp_zeros | subroutine | zeros: :, orders: :, serials: :, kinds: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | jnp_zeros | subroutine | zeros: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | jnyn_zeros | subroutine | jzeros: :, jpzeros: :, yzeros: :, ypzeros: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | y0_zeros | subroutine | zeros: :, derivatives: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | y1_zeros | subroutine | zeros: :, derivatives: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | y1p_zeros | subroutine | zeros: :, values: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | yn_zeros | subroutine | zeros: : |
| [src/special/bessel_zeros.f90](../src/special/bessel_zeros.f90) | scifort_bessel_zeros | ynp_zeros | subroutine | zeros: : |
| [src/special/carlson_elliptic.f90](../src/special/carlson_elliptic.f90) | scifort_carlson_elliptic | elliprc | generic |  |
| [src/special/carlson_elliptic.f90](../src/special/carlson_elliptic.f90) | scifort_carlson_elliptic | elliprd | generic |  |
| [src/special/carlson_elliptic.f90](../src/special/carlson_elliptic.f90) | scifort_carlson_elliptic | elliprf | generic |  |
| [src/special/carlson_elliptic.f90](../src/special/carlson_elliptic.f90) | scifort_carlson_elliptic | elliprg | generic |  |
| [src/special/carlson_elliptic.f90](../src/special/carlson_elliptic.f90) | scifort_carlson_elliptic | elliprj | generic |  |
| [src/special/complex_digamma.f90](../src/special/complex_digamma.f90) | scifort_complex_digamma | digamma_complex | function |  |
| [src/special/complex_digamma.f90](../src/special/complex_digamma.f90) | scifort_complex_digamma | psi_complex | function |  |
| [src/special/complex_elementary.f90](../src/special/complex_elementary.f90) | scifort_complex_elementary | expm1_complex | function |  |
| [src/special/complex_elementary.f90](../src/special/complex_elementary.f90) | scifort_complex_elementary | log1p_complex | function |  |
| [src/special/complex_elementary.f90](../src/special/complex_elementary.f90) | scifort_complex_elementary | log_ndtr_complex | function |  |
| [src/special/complex_elementary.f90](../src/special/complex_elementary.f90) | scifort_complex_elementary | ndtr_complex | function |  |
| [src/special/complex_elementary.f90](../src/special/complex_elementary.f90) | scifort_complex_elementary | xlog1py_complex | function |  |
| [src/special/complex_elementary.f90](../src/special/complex_elementary.f90) | scifort_complex_elementary | xlogy_complex | function |  |
| [src/special/complex_exponential_integrals.f90](../src/special/complex_exponential_integrals.f90) | scifort_complex_exponential_integrals | exp1_complex | function |  |
| [src/special/complex_exponential_integrals.f90](../src/special/complex_exponential_integrals.f90) | scifort_complex_exponential_integrals | expi_complex | function |  |
| [src/special/complex_sine_integrals.f90](../src/special/complex_sine_integrals.f90) | scifort_complex_sine_integrals | shichi_complex | subroutine |  |
| [src/special/complex_sine_integrals.f90](../src/special/complex_sine_integrals.f90) | scifort_complex_sine_integrals | sici_complex | subroutine |  |
| [src/special/ellipsoidal_harmonics.f90](../src/special/ellipsoidal_harmonics.f90) | scifort_ellipsoidal_harmonics | ellip_harm | function |  |
| [src/special/ellipsoidal_harmonics.f90](../src/special/ellipsoidal_harmonics.f90) | scifort_ellipsoidal_harmonics | ellip_harm_2 | function |  |
| [src/special/ellipsoidal_harmonics.f90](../src/special/ellipsoidal_harmonics.f90) | scifort_ellipsoidal_harmonics | ellip_normal | function |  |
| [src/special/erf_zeros.f90](../src/special/erf_zeros.f90) | scifort_erf_zeros | erf_zeros | subroutine | zeros: : |
| [src/special/error_fresnel.f90](../src/special/error_fresnel.f90) | scifort_error_fresnel | fresnel | subroutine |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | dawsn_complex | function |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | erf_complex | function |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | erfc_complex | function |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | erfcx_complex | function |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | erfi_complex | function |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | fresnel_complex | subroutine |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | modfresnelm | subroutine |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | modfresnelp | subroutine |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | voigt_profile | function |  |
| [src/special/faddeeva.f90](../src/special/faddeeva.f90) | scifort_faddeeva | wofz | function |  |
| [src/special/fresnel_zeros.f90](../src/special/fresnel_zeros.f90) | scifort_fresnel_zeros | fresnel_zeros | subroutine | zeros_sine: :, zeros_cosine: : |
| [src/special/fresnel_zeros.f90](../src/special/fresnel_zeros.f90) | scifort_fresnel_zeros | fresnelc_zeros | subroutine | zeros: : |
| [src/special/fresnel_zeros.f90](../src/special/fresnel_zeros.f90) | scifort_fresnel_zeros | fresnels_zeros | subroutine | zeros: : |
| [src/stats/gausshyper.f90](../src/stats/gausshyper.f90) | scifort_gausshyper | gausshyper_logkernel_integral | function |  |
| [src/special/hankel.f90](../src/special/hankel.f90) | scifort_hankel | h1vp | generic |  |
| [src/special/hankel.f90](../src/special/hankel.f90) | scifort_hankel | h2vp | generic |  |
| [src/special/hankel.f90](../src/special/hankel.f90) | scifort_hankel | hankel1 | generic |  |
| [src/special/hankel.f90](../src/special/hankel.f90) | scifort_hankel | hankel1e | generic |  |
| [src/special/hankel.f90](../src/special/hankel.f90) | scifort_hankel | hankel2 | generic |  |
| [src/special/hankel.f90](../src/special/hankel.f90) | scifort_hankel | hankel2e | generic |  |
| [src/special/integer_sequences.f90](../src/special/integer_sequences.f90) | scifort_integer_sequences | bernoulli | subroutine | values: : |
| [src/special/integer_sequences.f90](../src/special/integer_sequences.f90) | scifort_integer_sequences | euler | subroutine | values: : |
| [src/special/integer_sequences.f90](../src/special/integer_sequences.f90) | scifort_integer_sequences | stirling2 | function |  |
| [src/special/jacobi_elliptic.f90](../src/special/jacobi_elliptic.f90) | scifort_jacobi_elliptic | ellipj | subroutine |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | bei | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | bei_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | beip | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | beip_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | ber | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | ber_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | berp | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | berp_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | kei | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | kei_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | keip | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | keip_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | kelvin | subroutine |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | kelvin_zeros | subroutine | berz: :, beiz: :, kerz: :, keiz: :, berpz: :, beipz: :, kerpz: :, keipz: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | ker | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | ker_zeros | subroutine | zeros: : |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | kerp | function |  |
| [src/special/kelvin.f90](../src/special/kelvin.f90) | scifort_kelvin | kerp_zeros | subroutine | zeros: : |
| [src/special/lambert_w.f90](../src/special/lambert_w.f90) | scifort_lambert_w | lambertw | generic |  |
| [src/special/lambert_w.f90](../src/special/lambert_w.f90) | scifort_lambert_w | wrightomega | generic |  |
| [src/special/legendre_elliptic.f90](../src/special/legendre_elliptic.f90) | scifort_legendre_elliptic | ellipe | function |  |
| [src/special/legendre_elliptic.f90](../src/special/legendre_elliptic.f90) | scifort_legendre_elliptic | ellipeinc | function |  |
| [src/special/legendre_elliptic.f90](../src/special/legendre_elliptic.f90) | scifort_legendre_elliptic | ellipk | function |  |
| [src/special/legendre_elliptic.f90](../src/special/legendre_elliptic.f90) | scifort_legendre_elliptic | ellipkinc | function |  |
| [src/special/legendre_elliptic.f90](../src/special/legendre_elliptic.f90) | scifort_legendre_elliptic | ellipkm1 | function |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_a | function |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_b | function |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_cem | subroutine |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_even_coef | subroutine | coeff: : |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_modcem1 | subroutine |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_modcem2 | subroutine |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_modsem1 | subroutine |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_modsem2 | subroutine |  |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_odd_coef | subroutine | coeff: : |
| [src/special/mathieu.f90](../src/special/mathieu.f90) | scifort_mathieu | mathieu_sem | subroutine |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | chebyc | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | chebys | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | chebyt | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | chebyu | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | gegenbauer | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | genlaguerre | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | hermite | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | hermitenorm | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | jacobi | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | laguerre | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | legendre | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | sh_chebyt | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | sh_chebyu | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | sh_jacobi | function |  |
| [src/special/orthogonal_constructors.f90](../src/special/orthogonal_constructors.f90) | scifort_orthogonal_constructors | sh_legendre | function |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | assoc_laguerre | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_chebyc | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_chebys | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_chebyt | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_chebyu | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_gegenbauer | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_genlaguerre | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_hermite | function |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_hermitenorm | function |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_jacobi | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_laguerre | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_legendre | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_sh_chebyt | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_sh_chebyu | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_sh_jacobi | generic |  |
| [src/special/orthogonal_polynomials.f90](../src/special/orthogonal_polynomials.f90) | scifort_orthogonal_polynomials | eval_sh_legendre | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | c_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | cg_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | h_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | he_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | j_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | js_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | l_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | la_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | p_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | ps_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_chebyc | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_chebys | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_chebyt | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_chebyu | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_gegenbauer | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_genlaguerre | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_hermite | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_hermitenorm | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_jacobi | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_laguerre | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_legendre | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_sh_chebyt | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_sh_chebyu | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_sh_jacobi | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | roots_sh_legendre | subroutine | nodes: :, weights: : |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | s_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | t_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | ts_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | u_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | us_roots | generic |  |
| [src/special/parabolic_cylinder.f90](../src/special/parabolic_cylinder.f90) | scifort_parabolic_cylinder | pbdn_seq | subroutine | dn: :, dpdz: : |
| [src/special/parabolic_cylinder.f90](../src/special/parabolic_cylinder.f90) | scifort_parabolic_cylinder | pbdv | subroutine |  |
| [src/special/parabolic_cylinder.f90](../src/special/parabolic_cylinder.f90) | scifort_parabolic_cylinder | pbdv_seq | subroutine | dv: :, dpdx: : |
| [src/special/parabolic_cylinder.f90](../src/special/parabolic_cylinder.f90) | scifort_parabolic_cylinder | pbvv | subroutine |  |
| [src/special/parabolic_cylinder.f90](../src/special/parabolic_cylinder.f90) | scifort_parabolic_cylinder | pbvv_seq | subroutine | vv: :, vp: : |
| [src/special/parabolic_cylinder.f90](../src/special/parabolic_cylinder.f90) | scifort_parabolic_cylinder | pbwa | subroutine |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | boxcox_llf | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | boxcox_llf_all | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | boxcox_llf_keepdims | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | yeojohnson_llf | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | yeojohnson_llf_all | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | yeojohnson_llf_keepdims | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | boxcox_llf | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | boxcox_llf_all | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | boxcox_llf_keepdims | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | yeojohnson_llf | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | yeojohnson_llf_all | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | yeojohnson_llf_keepdims | generic |  |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | boxcox_llf_all_assumed_rank | function | data: .. |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | boxcox_llf_reduce_assumed_rank | subroutine | data: .., reduced: :, out_shape: : |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | yeojohnson_llf_all_assumed_rank | function | data: .. |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | yeojohnson_llf_reduce_assumed_rank | subroutine | data: .., reduced: :, out_shape: : |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_halton_init | subroutine |  |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_latin_hypercube_init | subroutine |  |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_multinomial_init | subroutine | pvals: : |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_multivariate_normal_init | subroutine | mean: :, cov: :, :, cov_root: :, : |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_poisson_disk_init | subroutine | lower: :, upper: : |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_sobol_init | subroutine |  |
| [src/stats/qmc.f90](../src/stats/qmc.f90) | scifort_qmc | qmc_to_integers | subroutine | sample: :, :, lower: :, upper: :, values: :, : |
| [src/stats/qmc_sobol_data.f90](../src/stats/qmc_sobol_data.f90) | scifort_qmc_sobol_data | sobol_poly_value | function |  |
| [src/stats/qmc_sobol_data.f90](../src/stats/qmc_sobol_data.f90) | scifort_qmc_sobol_data | sobol_vinit_value | function |  |
| [src/stats/rice.f90](../src/stats/rice.f90) | scifort_rice | rice_i1_i0_ratio | function |  |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | energy_distance | function | u_values: :, v_values: :, u_weights: :, v_weights: : |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | wasserstein_distance | function | u_values: :, v_values: :, u_weights: :, v_weights: : |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | wasserstein_distance_nd | generic |  |
| [src/stats/sensitivity_analysis.f90](../src/stats/sensitivity_analysis.f90) | scifort_sensitivity_analysis | sobol_indices | generic |  |
| [src/stats/sensitivity_analysis.f90](../src/stats/sensitivity_analysis.f90) | scifort_sensitivity_analysis | sobol_uniform_distribution | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | agm | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | cbrt | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | cosdg | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | cosm1 | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | cotdg | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | diric | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | exp10 | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | exp2 | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | huber | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | pseudo_huber | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | radian | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | round | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | sinc | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | sindg | function |  |
| [src/special/elementary.f90](../src/special/elementary.f90) | scifort_special_elementary | tandg | function |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | log_softmax | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | logsumexp | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | logsumexp_keepdims | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | logsumexp_signed | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | logsumexp_signed_keepdims | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | softmax | generic |  |
| [src/special/reductions_high_rank_weighted_11_15.f90](../src/special/reductions_high_rank_weighted_11_15.f90) | scifort_special_reductions_high_rank_weighted_11_15 | logsumexp | generic |  |
| [src/special/reductions_high_rank_weighted_11_15.f90](../src/special/reductions_high_rank_weighted_11_15.f90) | scifort_special_reductions_high_rank_weighted_11_15 | logsumexp_keepdims | generic |  |
| [src/special/reductions_high_rank_weighted_11_15.f90](../src/special/reductions_high_rank_weighted_11_15.f90) | scifort_special_reductions_high_rank_weighted_11_15 | logsumexp_signed | generic |  |
| [src/special/reductions_high_rank_weighted_11_15.f90](../src/special/reductions_high_rank_weighted_11_15.f90) | scifort_special_reductions_high_rank_weighted_11_15 | logsumexp_signed_keepdims | generic |  |
| [src/special/reductions_high_rank_weighted_6_10.f90](../src/special/reductions_high_rank_weighted_6_10.f90) | scifort_special_reductions_high_rank_weighted_6_10 | logsumexp | generic |  |
| [src/special/reductions_high_rank_weighted_6_10.f90](../src/special/reductions_high_rank_weighted_6_10.f90) | scifort_special_reductions_high_rank_weighted_6_10 | logsumexp_keepdims | generic |  |
| [src/special/reductions_high_rank_weighted_6_10.f90](../src/special/reductions_high_rank_weighted_6_10.f90) | scifort_special_reductions_high_rank_weighted_6_10 | logsumexp_signed | generic |  |
| [src/special/reductions_high_rank_weighted_6_10.f90](../src/special/reductions_high_rank_weighted_6_10.f90) | scifort_special_reductions_high_rank_weighted_6_10 | logsumexp_signed_keepdims | generic |  |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | complex_log_from_phase | function |  |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | complex_nan | function |  |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | drop_dimension_shape | subroutine | xshape: :, outshape: size(xshape) - 1 |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | flatten_complex_weights | subroutine | b: .., flat: :, bshape: : |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | flatten_real_weights | subroutine | b: .., flat: :, bshape: : |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | weighted_complex_prepared | subroutine | x: :, xshape: :, dims: :, b: :, bshape: :, logabs: :, phase: :, outshape: size(xshape) |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | weighted_real_prepared | subroutine | x: :, xshape: :, dims: :, b: :, bshape: :, logabs: :, sign_value: :, outshape: size(xshape) |
| [src/special/reductions_low.f90](../src/special/reductions_low.f90) | scifort_special_reductions_low | log_softmax | generic |  |
| [src/special/reductions_low.f90](../src/special/reductions_low.f90) | scifort_special_reductions_low | logsumexp | generic |  |
| [src/special/reductions_low.f90](../src/special/reductions_low.f90) | scifort_special_reductions_low | logsumexp_keepdims | generic |  |
| [src/special/reductions_low.f90](../src/special/reductions_low.f90) | scifort_special_reductions_low | logsumexp_signed | generic |  |
| [src/special/reductions_low.f90](../src/special/reductions_low.f90) | scifort_special_reductions_low | logsumexp_signed_keepdims | generic |  |
| [src/special/reductions_low.f90](../src/special/reductions_low.f90) | scifort_special_reductions_low | softmax | generic |  |
| [src/special/statistical_legacy.f90](../src/special/statistical_legacy.f90) | scifort_special_statistical_legacy | kolmogi | function |  |
| [src/special/statistical_legacy.f90](../src/special/statistical_legacy.f90) | scifort_special_statistical_legacy | kolmogorov | function |  |
| [src/special/statistical_legacy.f90](../src/special/statistical_legacy.f90) | scifort_special_statistical_legacy | smirnov | function |  |
| [src/special/statistical_legacy.f90](../src/special/statistical_legacy.f90) | scifort_special_statistical_legacy | smirnovi | function |  |
| [src/special/statistical_legacy.f90](../src/special/statistical_legacy.f90) | scifort_special_statistical_legacy | tklmbda | function |  |
| [src/special/spence.f90](../src/special/spence.f90) | scifort_spence | spence | generic |  |
| [src/special/spherical_bessel.f90](../src/special/spherical_bessel.f90) | scifort_spherical_bessel | riccati_jn | subroutine | values: :, derivatives: : |
| [src/special/spherical_bessel.f90](../src/special/spherical_bessel.f90) | scifort_spherical_bessel | riccati_yn | subroutine | values: :, derivatives: : |
| [src/special/spherical_bessel.f90](../src/special/spherical_bessel.f90) | scifort_spherical_bessel | spherical_in | function |  |
| [src/special/spherical_bessel.f90](../src/special/spherical_bessel.f90) | scifort_spherical_bessel | spherical_jn | function |  |
| [src/special/spherical_bessel.f90](../src/special/spherical_bessel.f90) | scifort_spherical_bessel | spherical_kn | function |  |
| [src/special/spherical_bessel.f90](../src/special/spherical_bessel.f90) | scifort_spherical_bessel | spherical_yn | function |  |
| [src/special/spherical_bessel_complex.f90](../src/special/spherical_bessel_complex.f90) | scifort_spherical_bessel_complex | spherical_in_complex | function |  |
| [src/special/spherical_bessel_complex.f90](../src/special/spherical_bessel_complex.f90) | scifort_spherical_bessel_complex | spherical_jn_complex | function |  |
| [src/special/spherical_bessel_complex.f90](../src/special/spherical_bessel_complex.f90) | scifort_spherical_bessel_complex | spherical_kn_complex | function |  |
| [src/special/spherical_bessel_complex.f90](../src/special/spherical_bessel_complex.f90) | scifort_spherical_bessel_complex | spherical_yn_complex | function |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_ang1 | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_ang1_cv | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_cv | function |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_cv_seq | subroutine | values: : |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_rad1 | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_rad1_cv | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_rad2 | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | obl_rad2_cv | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_ang1 | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_ang1_cv | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_cv | function |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_cv_seq | subroutine | values: : |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_rad1 | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_rad1_cv | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_rad2 | subroutine |  |
| [src/special/spheroidal.f90](../src/special/spheroidal.f90) | scifort_spheroidal | pro_rad2_cv | subroutine |  |
| [src/special/struve.f90](../src/special/struve.f90) | scifort_struve | it2struve0 | function |  |
| [src/special/struve.f90](../src/special/struve.f90) | scifort_struve | itmodstruve0 | function |  |
| [src/special/struve.f90](../src/special/struve.f90) | scifort_struve | itstruve0 | function |  |
| [src/special/struve.f90](../src/special/struve.f90) | scifort_struve | modstruve | function |  |
| [src/special/struve.f90](../src/special/struve.f90) | scifort_struve | struve | function |  |
| [src/stats/vonmises.f90](../src/stats/vonmises.f90) | scifort_vonmises | vonmises_i1_i0_ratio | function |  |
| [src/special/wright_bessel.f90](../src/special/wright_bessel.f90) | scifort_wright_bessel | log_wright_bessel | function |  |
| [src/special/wright_bessel.f90](../src/special/wright_bessel.f90) | scifort_wright_bessel | wright_bessel | function |  |

## Audit-only syntax projections

- `src/special/hankel.f90`: two_argument_atan
- `src/special/reductions_high_rank_weighted_11_15.f90`: assumed_rank
- `src/special/reductions_high_rank_weighted_6_10.f90`: assumed_rank
- `src/special/reductions_high_rank_weighted_support.f90`: assumed_rank, select_rank_all_branches
- `src/special/reductions_low.f90`: assumed_rank, select_rank_all_branches
- `src/stats/foldcauchy.f90`: two_argument_atan
- `src/stats/power_transform_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/stats/probability_plot.f90`: quiet_error_stop
- `src/stats/qmc_sobol_data.f90`: integer_literal_values_omitted
- `src/stats/sample_distance.f90`: quiet_error_stop
- `src/stats/skewcauchy.f90`: two_argument_atan

## Inspection errors

None.

The JSON companion contains every inspected export, observed symbols and source hashes.
