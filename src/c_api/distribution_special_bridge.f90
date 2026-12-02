! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_distribution_special_bridge
    !! Required-argument adapters preserving native distribution-helper contracts.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_special_distribution_helpers, only : &
        native_bdtr => bdtr, &
        native_bdtrc => bdtrc, &
        native_bdtri => bdtri, &
        native_bdtrik => bdtrik, &
        native_bdtrin => bdtrin, &
        native_chdtr => chdtr, &
        native_chdtrc => chdtrc, &
        native_btdtria => btdtria, &
        native_btdtrib => btdtrib, &
        native_chdtri => chdtri, &
        native_chdtriv => chdtriv, &
        native_fdtr => fdtr, &
        native_fdtrc => fdtrc, &
        native_fdtri => fdtri, &
        native_fdtridfd => fdtridfd, &
        native_gdtr => gdtr, &
        native_gdtrc => gdtrc, &
        native_gdtria => gdtria, &
        native_gdtrib => gdtrib, &
        native_gdtrix => gdtrix, &
        native_nbdtr => nbdtr, &
        native_nbdtrc => nbdtrc, &
        native_nbdtri => nbdtri, &
        native_nbdtrik => nbdtrik, &
        native_nbdtrin => nbdtrin, &
        native_pdtr => pdtr, &
        native_pdtrc => pdtrc, &
        native_pdtri => pdtri, &
        native_pdtrik => pdtrik, &
        native_nrdtrimn => nrdtrimn, &
        native_nrdtrisd => nrdtrisd, &
        native_stdtr => stdtr, &
        native_stdtridf => stdtridf, &
        native_stdtrit => stdtrit
    use scifort_special_noncentral_distribution_helpers, only : &
        native_chndtr => chndtr, &
        native_chndtridf => chndtridf, &
        native_chndtrinc => chndtrinc, &
        native_chndtrix => chndtrix, &
        native_ncfdtr => ncfdtr, &
        native_ncfdtri => ncfdtri, &
        native_ncfdtridfd => ncfdtridfd, &
        native_ncfdtridfn => ncfdtridfn, &
        native_ncfdtrinc => ncfdtrinc, &
        native_nctdtr => nctdtr, &
        native_nctdtridf => nctdtridf, &
        native_nctdtrinc => nctdtrinc, &
        native_nctdtrit => nctdtrit
    use scifort_incomplete_beta, only : &
        native_betainc => betainc, &
        native_betaincc => betaincc, &
        native_betaincinv => betaincinv, &
        native_betainccinv => betainccinv
    use scifort_incomplete_gamma, only : &
        native_gammainc => gammainc, &
        native_gammaincc => gammaincc, &
        native_gammaincinv => gammaincinv, &
        native_gammainccinv => gammainccinv, &
        native_log_gammainc => log_gammainc, &
        native_log_gammaincc => log_gammaincc
    use scifort_special_elementary, only : &
        native_betaln => betaln, &
        native_gammaln => gammaln, &
        native_digamma => digamma, &
        native_psi => psi, &
        native_ndtr => ndtr, &
        native_ndtri => ndtri, &
        native_log_ndtr => log_ndtr, &
        native_ndtri_exp => ndtri_exp, &
        native_expit => expit, &
        native_logit => logit, &
        native_log_expit => log_expit, &
        native_entr => entr, &
        native_rel_entr => rel_entr, &
        native_kl_div => kl_div, &
        native_erf => erf, &
        native_erfc => erfc, &
        native_erfinv => erfinv, &
        native_erfcinv => erfcinv, &
        native_i0e => i0e, &
        native_i1e => i1e, &
        native_expm1 => expm1, &
        native_log1p => log1p, &
        native_exprel => exprel, &
        native_powm1 => powm1, &
        native_softplus => softplus, &
        native_xlogy => xlogy, &
        native_xlog1py => xlog1py, &
        native_boxcox => boxcox, &
        native_boxcox1p => boxcox1p, &
        native_inv_boxcox => inv_boxcox, &
        native_inv_boxcox1p => inv_boxcox1p
    use scifort_gamma_family, only : &
        native_gamma => gamma, &
        native_gammasgn => gammasgn, &
        native_loggamma => loggamma, &
        native_multigammaln => multigammaln, &
        native_rgamma => rgamma
    use scifort_gamma_combinatorics, only : &
        native_beta => beta, &
        native_binom => binom, &
        native_poch => poch, &
        native_polygamma => polygamma
    use scifort_factorials, only : &
        native_comb => comb, &
        native_factorial => factorial, &
        native_factorial2 => factorial2, &
        native_factorialk => factorialk, &
        native_perm => perm
    use scifort_hypergeometric, only : &
        native_hyp0f1 => hyp0f1, &
        native_hyp1f1 => hyp1f1, &
        native_hyp2f1 => hyp2f1, &
        native_hyperu => hyperu
    use scifort_owens_t, only : &
        native_owens_t => owens_t
    use scifort_error_fresnel, only : &
        native_dawsn => dawsn, &
        native_erfi => erfi, &
        native_erfcx => erfcx
    use scifort_bessel_classic, only : &
        native_i0 => i0, &
        native_i1 => i1, &
        native_j0 => j0, &
        native_j1 => j1, &
        native_k0 => k0, &
        native_k0e => k0e, &
        native_k1 => k1, &
        native_k1e => k1e, &
        native_y0 => y0, &
        native_y1 => y1
    use scifort_bessel_order, only : &
        native_iv => iv, &
        native_ive => ive, &
        native_kn => kn, &
        native_kv => kv, &
        native_kve => kve, &
        native_yn => yn
    use scifort_bessel_i, only : &
        native_besseli_ratio => besseli_ratio, &
        native_log_besseli_scaled => log_besseli_scaled
    use scifort_bessel_k, only : &
        native_log_besselk => log_besselk, &
        native_log_besselk_scaled => log_besselk_scaled, &
        native_log_besselk_order_derivative => log_besselk_order_derivative, &
        native_besselk_log_derivative_x => besselk_log_derivative_x
    use scifort_zeta, only : native_zeta => zeta
    use scifort_zeta, only : native_riemann_zeta => zeta
    use scifort_zeta, only : native_zetac => zetac
    use scifort_zeta, only : native_hurwitz_zeta => hurwitz_zeta
    use scifort_zeta, only : native_hurwitz_zeta_derivative => hurwitz_zeta_derivative
    use scifort_exponential_integrals, only : native_exp1 => exp1
    use scifort_exponential_integrals, only : native_expi => expi
    use scifort_exponential_integrals, only : native_expn => expn
    implicit none
    private
    public :: special_bdtr
    public :: special_bdtrc
    public :: special_bdtri
    public :: special_bdtrik
    public :: special_bdtrin
    public :: special_chdtr
    public :: special_chdtrc
    public :: special_btdtria
    public :: special_btdtrib
    public :: special_chdtri
    public :: special_chdtriv
    public :: special_fdtr
    public :: special_fdtrc
    public :: special_fdtri
    public :: special_fdtridfd
    public :: special_gdtr
    public :: special_gdtrc
    public :: special_gdtria
    public :: special_gdtrib
    public :: special_gdtrix
    public :: special_nbdtr
    public :: special_nbdtrc
    public :: special_nbdtri
    public :: special_nbdtrik
    public :: special_nbdtrin
    public :: special_pdtr
    public :: special_pdtrc
    public :: special_pdtri
    public :: special_pdtrik
    public :: special_nrdtrimn
    public :: special_nrdtrisd
    public :: special_stdtr
    public :: special_stdtridf
    public :: special_stdtrit
    public :: special_chndtr
    public :: special_chndtridf
    public :: special_chndtrinc
    public :: special_chndtrix
    public :: special_ncfdtr
    public :: special_ncfdtri
    public :: special_ncfdtridfd
    public :: special_ncfdtridfn
    public :: special_ncfdtrinc
    public :: special_nctdtr
    public :: special_nctdtridf
    public :: special_nctdtrinc
    public :: special_nctdtrit
    public :: special_betainc
    public :: special_betaincc
    public :: special_betaincinv
    public :: special_betainccinv
    public :: special_gammainc
    public :: special_gammaincc
    public :: special_gammaincinv
    public :: special_gammainccinv
    public :: special_log_gammainc
    public :: special_log_gammaincc
    public :: special_betaln
    public :: special_gammaln
    public :: special_digamma
    public :: special_psi
    public :: special_ndtr
    public :: special_ndtri
    public :: special_log_ndtr
    public :: special_ndtri_exp
    public :: special_expit
    public :: special_logit
    public :: special_log_expit
    public :: special_entr
    public :: special_rel_entr
    public :: special_kl_div
    public :: special_erf
    public :: special_erfc
    public :: special_erfinv
    public :: special_erfcinv
    public :: special_i0e
    public :: special_i1e
    public :: special_expm1
    public :: special_log1p
    public :: special_exprel
    public :: special_powm1
    public :: special_softplus
    public :: special_xlogy
    public :: special_xlog1py
    public :: special_boxcox
    public :: special_boxcox1p
    public :: special_inv_boxcox
    public :: special_inv_boxcox1p
    public :: special_gamma
    public :: special_gammasgn
    public :: special_loggamma
    public :: special_multigammaln
    public :: special_rgamma
    public :: special_beta
    public :: special_binom
    public :: special_poch
    public :: special_polygamma
    public :: special_comb
    public :: special_factorial
    public :: special_factorial2
    public :: special_factorialk
    public :: special_perm
    public :: special_hyp0f1
    public :: special_hyp1f1
    public :: special_hyp2f1
    public :: special_hyperu
    public :: special_owens_t
    public :: special_dawsn
    public :: special_erfi
    public :: special_erfcx
    public :: special_i0
    public :: special_i1
    public :: special_j0
    public :: special_j1
    public :: special_k0
    public :: special_k0e
    public :: special_k1
    public :: special_k1e
    public :: special_y0
    public :: special_y1
    public :: special_iv
    public :: special_ive
    public :: special_kn
    public :: special_kv
    public :: special_kve
    public :: special_yn
    public :: special_besseli_ratio
    public :: special_log_besseli_scaled
    public :: special_log_besselk
    public :: special_log_besselk_scaled
    public :: special_log_besselk_order_derivative
    public :: special_besselk_log_derivative_x
    public :: special_zeta
    public :: special_riemann_zeta
    public :: special_zetac
    public :: special_hurwitz_zeta
    public :: special_hurwitz_zeta_derivative
    public :: special_exp1
    public :: special_expi
    public :: special_expn
contains

    pure elemental function special_zeta(s, q) result(value)
        !! Real SciPy-style two-argument Hurwitz zeta.
        real(dp), intent(in) :: s !! real exponent; SciPy-style Hurwitz domain
        real(dp), intent(in) :: q !! real Hurwitz shift; see endpoint contract
        real(dp) :: value

        value = native_zeta(s, q)
    end function special_zeta

    pure elemental function special_riemann_zeta(s) result(value)
        !! Real Riemann zeta; required-argument spelling of native zeta(s).
        real(dp), intent(in) :: s !! real Riemann exponent
        real(dp) :: value

        value = native_riemann_zeta(s)
    end function special_riemann_zeta

    pure elemental function special_zetac(s) result(value)
        !! Riemann zeta minus one, evaluated without subtractive cancellation.
        real(dp), intent(in) :: s !! real Riemann exponent
        real(dp) :: value

        value = native_zetac(s)
    end function special_zetac

    pure elemental function special_hurwitz_zeta(s, q) result(value)
        !! Positive-shift Hurwitz zeta.
        real(dp), intent(in) :: s !! finite exponent, strictly greater than one
        real(dp), intent(in) :: q !! finite positive Hurwitz shift
        real(dp) :: value

        value = native_hurwitz_zeta(s, q)
    end function special_hurwitz_zeta

    pure elemental function special_hurwitz_zeta_derivative(s, q) result(value)
        !! Exponent derivative of positive-shift Hurwitz zeta; SciFort extension.
        real(dp), intent(in) :: s !! finite exponent, strictly greater than one
        real(dp), intent(in) :: q !! finite positive Hurwitz shift
        real(dp) :: value

        value = native_hurwitz_zeta_derivative(s, q)
    end function special_hurwitz_zeta_derivative

    pure elemental function special_exp1(x) result(value)
        !! Real exponential integral E1.
        real(dp), intent(in) :: x !! nonnegative real argument
        real(dp) :: value

        value = native_exp1(x)
    end function special_exp1

    pure elemental function special_expi(x) result(value)
        !! Principal real exponential integral Ei.
        real(dp), intent(in) :: x !! extended real argument
        real(dp) :: value

        value = native_expi(x)
    end function special_expi

    pure elemental function special_expn(n, x) result(value)
        !! Generalized exponential integral E_n with checked integer order.
        real(dp), intent(in) :: n !! integer-valued nonnegative order
        real(dp), intent(in) :: x !! nonnegative real argument
        real(dp) :: value

        if (.not. valid_count(n)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_expn(int(n), x)
    end function special_expn


    pure elemental function special_dawsn(x) result(value)
        !! Dawson integral on the real line.
        real(dp), intent(in) :: x !! real argument of Dawson's integral
        real(dp) :: value

        value = native_dawsn(x)
    end function special_dawsn

    pure elemental function special_erfi(x) result(value)
        !! Real imaginary error function.
        real(dp), intent(in) :: x !! real argument of the imaginary error function
        real(dp) :: value

        value = native_erfi(x)
    end function special_erfi

    pure elemental function special_erfcx(x) result(value)
        !! Exponentially scaled complementary error function.
        real(dp), intent(in) :: x !! real argument of exp(x**2)*erfc(x)
        real(dp) :: value

        value = native_erfcx(x)
    end function special_erfcx

    pure elemental function special_i0(x) result(value)
        !! Modified Bessel I0.
        real(dp), intent(in) :: x !! finite real argument for I0
        real(dp) :: value

        value = native_i0(x)
    end function special_i0

    pure elemental function special_i1(x) result(value)
        !! Modified Bessel I1.
        real(dp), intent(in) :: x !! finite real argument for I1
        real(dp) :: value

        value = native_i1(x)
    end function special_i1

    pure elemental function special_j0(x) result(value)
        !! Bessel J0.
        real(dp), intent(in) :: x !! real argument of the order-zero Bessel J function
        real(dp) :: value

        value = native_j0(x)
    end function special_j0

    pure elemental function special_j1(x) result(value)
        !! Bessel J1.
        real(dp), intent(in) :: x !! real argument of the order-one Bessel J function
        real(dp) :: value

        value = native_j1(x)
    end function special_j1

    pure elemental function special_k0(x) result(value)
        !! Modified Bessel K0.
        real(dp), intent(in) :: x !! nonnegative real argument for K0
        real(dp) :: value

        value = native_k0(x)
    end function special_k0

    pure elemental function special_k0e(x) result(value)
        !! Exponentially scaled modified Bessel K0.
        real(dp), intent(in) :: x !! nonnegative real argument; returns exp(x)*K0(x)
        real(dp) :: value

        value = native_k0e(x)
    end function special_k0e

    pure elemental function special_k1(x) result(value)
        !! Modified Bessel K1.
        real(dp), intent(in) :: x !! nonnegative real argument for K1
        real(dp) :: value

        value = native_k1(x)
    end function special_k1

    pure elemental function special_k1e(x) result(value)
        !! Exponentially scaled modified Bessel K1.
        real(dp), intent(in) :: x !! nonnegative real argument; returns exp(x)*K1(x)
        real(dp) :: value

        value = native_k1e(x)
    end function special_k1e

    pure elemental function special_y0(x) result(value)
        !! Bessel Y0.
        real(dp), intent(in) :: x !! nonnegative real argument of the order-zero Bessel Y function
        real(dp) :: value

        value = native_y0(x)
    end function special_y0

    pure elemental function special_y1(x) result(value)
        !! Bessel Y1.
        real(dp), intent(in) :: x !! nonnegative real argument of the order-one Bessel Y function
        real(dp) :: value

        value = native_y1(x)
    end function special_y1

    pure elemental function special_iv(v, x) result(value)
        !! Real ordered modified Bessel I.
        real(dp), intent(in) :: v !! real order of the modified Bessel I function
        real(dp), intent(in) :: x !! real argument; negative values require integer order
        real(dp) :: value

        value = native_iv(v, x)
    end function special_iv

    pure elemental function special_ive(v, x) result(value)
        !! Exponentially scaled real ordered modified Bessel I.
        real(dp), intent(in) :: v !! real order of exp(-abs(x))*I_v(x)
        real(dp), intent(in) :: x !! real argument; negative values require integer order
        real(dp) :: value

        value = native_ive(v, x)
    end function special_ive

    pure elemental function special_kn(n, x) result(value)
        !! Integer-order modified Bessel K.
        real(dp), intent(in) :: n !! integer order of the modified Bessel K function
        real(dp), intent(in) :: x !! nonnegative real argument
        real(dp) :: value

        if (.not. valid_special_integer(n, .false.)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_kn(int(n), x)
    end function special_kn

    pure elemental function special_kv(v, x) result(value)
        !! Real ordered modified Bessel K.
        real(dp), intent(in) :: v !! real order of the modified Bessel K function
        real(dp), intent(in) :: x !! nonnegative real argument
        real(dp) :: value

        value = native_kv(v, x)
    end function special_kv

    pure elemental function special_kve(v, x) result(value)
        !! Exponentially scaled real ordered modified Bessel K.
        real(dp), intent(in) :: v !! real order of exp(x)*K_v(x)
        real(dp), intent(in) :: x !! nonnegative finite real argument
        real(dp) :: value

        value = native_kve(v, x)
    end function special_kve

    pure elemental function special_yn(n, x) result(value)
        !! Integer-order Bessel Y.
        real(dp), intent(in) :: n !! integer order of the real Bessel Y function
        real(dp), intent(in) :: x !! nonnegative real argument
        real(dp) :: value

        if (.not. valid_special_integer(n, .false.)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_yn(int(n), x)
    end function special_yn

    pure elemental function special_besseli_ratio(nu, x) result(value)
        !! Ratio I_(nu+1)/I_nu; SciFort extension.
        real(dp), intent(in) :: nu !! denominator order in I_(nu+1)(x)/I_nu(x), >= 0
        real(dp), intent(in) :: x !! nonnegative finite argument
        real(dp) :: value

        value = native_besseli_ratio(nu, x)
    end function special_besseli_ratio

    pure elemental function special_log_besseli_scaled(nu, x) result(value)
        !! Logarithm of exp(-x)*I_nu(x); SciFort extension.
        real(dp), intent(in) :: nu !! modified-Bessel order, finite and >= 0
        real(dp), intent(in) :: x !! nonnegative finite argument
        real(dp) :: value

        value = native_log_besseli_scaled(nu, x)
    end function special_log_besseli_scaled

    pure elemental function special_log_besselk(nu, x) result(value)
        !! Logarithm of K_nu(x); SciFort extension.
        real(dp), intent(in) :: nu !! real order of K_nu
        real(dp), intent(in) :: x !! positive real argument
        real(dp) :: value

        value = native_log_besselk(nu, x)
    end function special_log_besselk

    pure elemental function special_log_besselk_scaled(nu, x) result(value)
        !! Logarithm of exp(x)*K_nu(x); SciFort extension.
        real(dp), intent(in) :: nu !! real order of exp(x)*K_nu(x)
        real(dp), intent(in) :: x !! positive real argument
        real(dp) :: value

        value = native_log_besselk_scaled(nu, x)
    end function special_log_besselk_scaled

    pure elemental function special_log_besselk_order_derivative(nu, x) result(value)
        !! Order derivative of log(K_nu(x)); SciFort extension.
        real(dp), intent(in) :: nu !! real order at which d log(K_nu(x))/d nu is evaluated
        real(dp), intent(in) :: x !! positive real argument
        real(dp) :: value

        value = native_log_besselk_order_derivative(nu, x)
    end function special_log_besselk_order_derivative

    pure elemental function special_besselk_log_derivative_x(nu, x) result(value)
        !! Argument derivative of log(K_nu(x)); SciFort extension.
        real(dp), intent(in) :: nu !! real order at which d log(K_nu(x))/dx is evaluated
        real(dp), intent(in) :: x !! positive real argument
        real(dp) :: value

        value = native_besselk_log_derivative_x(nu, x)
    end function special_besselk_log_derivative_x


    pure elemental function special_gamma(x) result(value)
        !! Real gamma function.
        real(dp), intent(in) :: x !! real gamma argument
        real(dp) :: value

        value = native_gamma(x)
    end function special_gamma

    pure elemental function special_gammasgn(x) result(value)
        !! Sign of the real gamma function.
        real(dp), intent(in) :: x !! real gamma argument
        real(dp) :: value

        value = native_gammasgn(x)
    end function special_gammasgn

    pure elemental function special_loggamma(x) result(value)
        !! Real log-gamma branch; negative inputs give NaN.
        real(dp), intent(in) :: x !! real argument; negative values use SciPy's NaN real branch
        real(dp) :: value

        value = native_loggamma(x)
    end function special_loggamma

    pure elemental function special_multigammaln(a, d) result(value)
        !! Logarithm of the multivariate gamma function.
        !! Integer inputs are checked before native default-integer conversion.
        real(dp), intent(in) :: a !! multivariate-gamma argument, greater than (d-1)/2
        real(dp), intent(in) :: d !! positive matrix dimension
        real(dp) :: value

        if (.not. valid_special_integer(d, .true.)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_multigammaln(a, int(d))
    end function special_multigammaln

    pure elemental function special_rgamma(x) result(value)
        !! Real reciprocal gamma function.
        real(dp), intent(in) :: x !! real argument of the reciprocal gamma function
        real(dp) :: value

        value = native_rgamma(x)
    end function special_rgamma

    pure elemental function special_beta(a, b) result(value)
        !! Real beta function, including native pole conventions.
        real(dp), intent(in) :: a !! first real beta-function argument
        real(dp), intent(in) :: b !! second real beta-function argument
        real(dp) :: value

        value = native_beta(a, b)
    end function special_beta

    pure elemental function special_binom(n, k) result(value)
        !! Generalized real binomial coefficient.
        real(dp), intent(in) :: n !! generalized upper binomial argument
        real(dp), intent(in) :: k !! generalized lower binomial argument
        real(dp) :: value

        value = native_binom(n, k)
    end function special_binom

    pure elemental function special_poch(a, m) result(value)
        !! Pochhammer rising factorial of real order.
        real(dp), intent(in) :: a !! initial value of the rising factorial
        real(dp), intent(in) :: m !! real increment/order of the rising factorial
        real(dp) :: value

        value = native_poch(a, m)
    end function special_poch

    pure elemental function special_polygamma(n, x) result(value)
        !! Integer-order polygamma on the real axis.
        !! Integer inputs are checked before native default-integer conversion.
        real(dp), intent(in) :: n !! derivative order, nonnegative
        real(dp), intent(in) :: x !! real argument of the polygamma function
        real(dp) :: value

        if (.not. valid_special_integer(n, .true.)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_polygamma(int(n), x)
    end function special_polygamma

    pure elemental function special_comb(n, k) result(value)
        !! Floating combinations without repetition.
        real(dp), intent(in) :: n !! number of available objects in the floating SciPy convention
        real(dp), intent(in) :: k !! number selected in the floating SciPy convention
        real(dp) :: value

        value = native_comb(n, k)
    end function special_comb

    pure elemental function special_factorial(n) result(value)
        !! Floating real-axis factorial with zero negative extension.
        real(dp), intent(in) :: n !! real factorial argument; negative values use zero extension
        real(dp) :: value

        value = native_factorial(n)
    end function special_factorial

    pure elemental function special_factorial2(n) result(value)
        !! Integer double factorial returned in binary64.
        !! Integer inputs are checked before native default-integer conversion.
        real(dp), intent(in) :: n !! integer double-factorial argument; negative values return zero
        real(dp) :: value

        if (.not. valid_special_integer(n, .false.)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_factorial2(int(n))
    end function special_factorial2

    pure elemental function special_factorialk(n, k) result(value)
        !! Integer multifactorial returned in binary64.
        !! Integer inputs are checked before native default-integer conversion.
        real(dp), intent(in) :: n !! integer multifactorial argument; negative values return zero
        real(dp), intent(in) :: k !! positive multifactorial step/order
        real(dp) :: value

        if (.not. valid_special_integer(n, .false.) .or. &
                .not. valid_special_integer(k, .false.)) then
            value = quiet_nan(0.0_dp)
            return
        end if
        value = native_factorialk(int(n), int(k))
    end function special_factorialk

    pure elemental function special_perm(n, k) result(value)
        !! Floating permutations without repetition.
        real(dp), intent(in) :: n !! number of available objects in the floating SciPy convention
        real(dp), intent(in) :: k !! number selected in the floating SciPy convention
        real(dp) :: value

        value = native_perm(n, k)
    end function special_perm

    pure elemental function special_hyp0f1(v, z) result(value)
        !! Real hypergeometric 0F1.
        real(dp), intent(in) :: v !! denominator parameter; nonpositive integers are poles
        real(dp), intent(in) :: z !! real hypergeometric argument
        real(dp) :: value

        value = native_hyp0f1(v, z)
    end function special_hyp0f1

    pure elemental function special_hyp1f1(a, b, z) result(value)
        !! Real Kummer hypergeometric 1F1.
        real(dp), intent(in) :: a !! real numerator parameter
        real(dp), intent(in) :: b !! real denominator parameter
        real(dp), intent(in) :: z !! real hypergeometric argument
        real(dp) :: value

        value = native_hyp1f1(a, b, z)
    end function special_hyp1f1

    pure elemental function special_hyp2f1(a, b, c, z) result(value)
        !! Real Gauss hypergeometric 2F1.
        real(dp), intent(in) :: a !! first real numerator parameter
        real(dp), intent(in) :: b !! second real numerator parameter
        real(dp), intent(in) :: c !! real denominator parameter; nonpositive integers are poles
        real(dp), intent(in) :: z !! real Gauss-hypergeometric argument
        real(dp) :: value

        value = native_hyp2f1(a, b, c, z)
    end function special_hyp2f1

    pure elemental function special_hyperu(a, b, x) result(value)
        !! Real Tricomi confluent hypergeometric U.
        real(dp), intent(in) :: a !! first real parameter
        real(dp), intent(in) :: b !! second real parameter
        real(dp), intent(in) :: x !! real argument; x >= 0 is on the principal real branch
        real(dp) :: value

        value = native_hyperu(a, b, x)
    end function special_hyperu

    pure elemental function special_owens_t(h, a) result(value)
        !! Owen T function of a threshold and slope.
        real(dp), intent(in) :: h !! first Owen-T argument
        real(dp), intent(in) :: a !! slope parameter; any real value
        real(dp) :: value

        value = native_owens_t(h, a)
    end function special_owens_t


    pure elemental function special_erf(x) result(value)
        !! Error function.
        real(dp), intent(in) :: x !! real argument of the error function
        real(dp) :: value

        value = native_erf(x)
    end function special_erf

    pure elemental function special_erfc(x) result(value)
        !! Complementary error function, evaluated directly.
        real(dp), intent(in) :: x !! real argument of the complementary error function
        real(dp) :: value

        value = native_erfc(x)
    end function special_erfc

    pure elemental function special_erfinv(y_arg) result(value)
        !! Inverse error function on [-1,1].
        real(dp), intent(in) :: y_arg !! value in [-1, 1] whose inverse error function is required
        real(dp) :: value

        value = native_erfinv(y_arg)
    end function special_erfinv

    pure elemental function special_erfcinv(y_arg) result(value)
        !! Inverse complementary error function on [0,2].
        real(dp), intent(in) :: y_arg !! value in [0, 2] whose inverse erfc is required
        real(dp) :: value

        value = native_erfcinv(y_arg)
    end function special_erfcinv

    pure elemental function special_i0e(x) result(value)
        !! Exponentially scaled modified Bessel I0.
        real(dp), intent(in) :: x !! real argument; returns exp(-abs(x))*I0(x)
        real(dp) :: value

        value = native_i0e(x)
    end function special_i0e

    pure elemental function special_i1e(x) result(value)
        !! Exponentially scaled modified Bessel I1.
        real(dp), intent(in) :: x !! real argument; returns exp(-abs(x))*I1(x)
        real(dp) :: value

        value = native_i1e(x)
    end function special_i1e

    pure elemental function special_expm1(x) result(value)
        !! Exponential minus one with small-argument accuracy.
        real(dp), intent(in) :: x !! real exponent in exp(x)-1
        real(dp) :: value

        value = native_expm1(x)
    end function special_expm1

    pure elemental function special_log1p(x) result(value)
        !! Logarithm of one plus the argument.
        real(dp), intent(in) :: x !! real argument in log(1+x), with x >= -1
        real(dp) :: value

        value = native_log1p(x)
    end function special_log1p

    pure elemental function special_exprel(x) result(value)
        !! Relative exponential (exp(x)-1)/x, continued at zero.
        real(dp), intent(in) :: x !! argument of (exp(x) - 1) / x
        real(dp) :: value

        value = native_exprel(x)
    end function special_exprel

    pure elemental function special_powm1(x, exponent_arg) result(value)
        !! Real power minus one with cancellation control.
        real(dp), intent(in) :: x !! real base in x**exponent_arg - 1
        real(dp), intent(in) :: exponent_arg !! real exponent
        real(dp) :: value

        value = native_powm1(x, exponent_arg)
    end function special_powm1

    pure elemental function special_softplus(x) result(value)
        !! Stable log(1+exp(x)).
        real(dp), intent(in) :: x !! real argument of log(1+exp(x))
        real(dp) :: value

        value = native_softplus(x)
    end function special_softplus

    pure elemental function special_xlogy(x, y_arg) result(value)
        !! Product x*log(y), with a zero-multiplier convention.
        real(dp), intent(in) :: x !! multiplier
        real(dp), intent(in) :: y_arg !! logarithm argument
        real(dp) :: value

        value = native_xlogy(x, y_arg)
    end function special_xlogy

    pure elemental function special_xlog1py(x, y_arg) result(value)
        !! Product x*log(1+y), with a zero-multiplier convention.
        real(dp), intent(in) :: x !! multiplier
        real(dp), intent(in) :: y_arg !! argument in log(1 + y_arg), >= -1
        real(dp) :: value

        value = native_xlog1py(x, y_arg)
    end function special_xlog1py

    pure elemental function special_boxcox(x, lmbda) result(value)
        !! Box-Cox power transform.
        real(dp), intent(in) :: x !! nonnegative Box-Cox input
        real(dp), intent(in) :: lmbda !! Box-Cox power parameter
        real(dp) :: value

        value = native_boxcox(x, lmbda)
    end function special_boxcox

    pure elemental function special_boxcox1p(x, lmbda) result(value)
        !! Box-Cox transform of one plus the input.
        real(dp), intent(in) :: x !! Box-Cox input shifted by one, x >= -1
        real(dp), intent(in) :: lmbda !! Box-Cox power parameter
        real(dp) :: value

        value = native_boxcox1p(x, lmbda)
    end function special_boxcox1p

    pure elemental function special_inv_boxcox(y_arg, lmbda) result(value)
        !! Inverse Box-Cox power transform.
        real(dp), intent(in) :: y_arg !! transformed Box-Cox value
        real(dp), intent(in) :: lmbda !! Box-Cox power parameter
        real(dp) :: value

        value = native_inv_boxcox(y_arg, lmbda)
    end function special_inv_boxcox

    pure elemental function special_inv_boxcox1p(y_arg, lmbda) result(value)
        !! Inverse shifted Box-Cox power transform.
        real(dp), intent(in) :: y_arg !! transformed Box-Cox value
        real(dp), intent(in) :: lmbda !! Box-Cox power parameter
        real(dp) :: value

        value = native_inv_boxcox1p(y_arg, lmbda)
    end function special_inv_boxcox1p


    pure elemental function special_betainc(a, b, x) result(value)
        !! Regularized lower incomplete beta I_x(a,b).
        real(dp), intent(in) :: a !! first shape, finite and > 0
        real(dp), intent(in) :: b !! second shape, finite and > 0
        real(dp), intent(in) :: x !! upper limit of integration in [0, 1]
        real(dp) :: value

        value = native_betainc(a, b, x)
    end function special_betainc

    pure elemental function special_betaincc(a, b, x) result(value)
        !! Regularized upper incomplete beta, evaluated directly.
        real(dp), intent(in) :: a !! first shape, finite and > 0
        real(dp), intent(in) :: b !! second shape, finite and > 0
        real(dp), intent(in) :: x !! lower limit of integration in [0, 1]
        real(dp) :: value

        value = native_betaincc(a, b, x)
    end function special_betaincc

    pure elemental function special_betaincinv(a, b, p) result(value)
        !! Inverse of the lower incomplete beta with respect to x.
        real(dp), intent(in) :: a !! first shape, finite and > 0
        real(dp), intent(in) :: b !! second shape, finite and > 0
        real(dp), intent(in) :: p !! value of I_x(a, b) in [0, 1]
        real(dp) :: value

        value = native_betaincinv(a, b, p)
    end function special_betaincinv

    pure elemental function special_betainccinv(a, b, q) result(value)
        !! Inverse of the upper incomplete beta with respect to x.
        real(dp), intent(in) :: a !! first shape, finite and > 0
        real(dp), intent(in) :: b !! second shape, finite and > 0
        real(dp), intent(in) :: q !! value of 1 - I_x(a, b) in [0, 1]
        real(dp) :: value

        value = native_betainccinv(a, b, q)
    end function special_betainccinv

    pure elemental function special_gammainc(a, x) result(value)
        !! Regularized lower incomplete gamma P(a,x).
        real(dp), intent(in) :: a !! shape, >= 0
        real(dp), intent(in) :: x !! upper limit of integration, >= 0
        real(dp) :: value

        value = native_gammainc(a, x)
    end function special_gammainc

    pure elemental function special_gammaincc(a, x) result(value)
        !! Regularized upper incomplete gamma Q(a,x).
        real(dp), intent(in) :: a !! shape, >= 0
        real(dp), intent(in) :: x !! lower limit of integration, >= 0
        real(dp) :: value

        value = native_gammaincc(a, x)
    end function special_gammaincc

    pure elemental function special_gammaincinv(a, p) result(value)
        !! Inverse of P(a,x) with respect to x.
        real(dp), intent(in) :: a !! shape, finite and > 0
        real(dp), intent(in) :: p !! value of P(a, x) in [0, 1]
        real(dp) :: value

        value = native_gammaincinv(a, p)
    end function special_gammaincinv

    pure elemental function special_gammainccinv(a, q) result(value)
        !! Inverse of Q(a,x) with respect to x.
        real(dp), intent(in) :: a !! shape, finite and > 0
        real(dp), intent(in) :: q !! value of Q(a, x) in [0, 1]
        real(dp) :: value

        value = native_gammainccinv(a, q)
    end function special_gammainccinv

    pure elemental function special_log_gammainc(a, x) result(value)
        !! Logarithm of P(a,x); SciFort extension.
        real(dp), intent(in) :: a !! shape, >= 0
        real(dp), intent(in) :: x !! upper limit of integration, >= 0
        real(dp) :: value

        value = native_log_gammainc(a, x)
    end function special_log_gammainc

    pure elemental function special_log_gammaincc(a, x) result(value)
        !! Logarithm of Q(a,x); SciFort extension.
        real(dp), intent(in) :: a !! shape, >= 0
        real(dp), intent(in) :: x !! lower limit of integration, >= 0
        real(dp) :: value

        value = native_log_gammaincc(a, x)
    end function special_log_gammaincc

    pure elemental function special_betaln(a, b) result(value)
        !! Logarithm of the absolute beta function.
        real(dp), intent(in) :: a !! first real beta-function argument
        real(dp), intent(in) :: b !! second real beta-function argument
        real(dp) :: value

        value = native_betaln(a, b)
    end function special_betaln

    pure elemental function special_gammaln(x) result(value)
        !! Logarithm of the absolute gamma function.
        real(dp), intent(in) :: x !! real argument; returns log(abs(Gamma(x)))
        real(dp) :: value

        value = native_gammaln(x)
    end function special_gammaln

    pure elemental function special_digamma(x) result(value)
        !! Logarithmic derivative of the gamma function.
        real(dp), intent(in) :: x !! real argument of the digamma function
        real(dp) :: value

        value = native_digamma(x)
    end function special_digamma

    pure elemental function special_psi(x) result(value)
        !! Alias of digamma.
        real(dp), intent(in) :: x !! real argument; alias of digamma
        real(dp) :: value

        value = native_psi(x)
    end function special_psi

    pure elemental function special_ndtr(x) result(value)
        !! Standard-normal cumulative probability.
        real(dp), intent(in) :: x !! standard-normal variate
        real(dp) :: value

        value = native_ndtr(x)
    end function special_ndtr

    pure elemental function special_ndtri(p) result(value)
        !! Standard-normal lower-tail quantile.
        real(dp), intent(in) :: p !! probability in [0, 1]
        real(dp) :: value

        value = native_ndtri(p)
    end function special_ndtri

    pure elemental function special_log_ndtr(x) result(value)
        !! Logarithm of the standard-normal CDF.
        real(dp), intent(in) :: x !! standard-normal variate
        real(dp) :: value

        value = native_log_ndtr(x)
    end function special_log_ndtr

    pure elemental function special_ndtri_exp(y) result(value)
        !! Standard-normal quantile from a log probability.
        real(dp), intent(in) :: y !! logarithm of a probability in (-infinity, 0]
        real(dp) :: value

        value = native_ndtri_exp(y)
    end function special_ndtri_exp

    pure elemental function special_expit(x) result(value)
        !! Logistic sigmoid, evaluated without overflow.
        real(dp), intent(in) :: x !! logistic-transform argument
        real(dp) :: value

        value = native_expit(x)
    end function special_expit

    pure elemental function special_logit(p) result(value)
        !! Inverse logistic sigmoid on [0,1].
        real(dp), intent(in) :: p !! probability in [0, 1]
        real(dp) :: value

        value = native_logit(p)
    end function special_logit

    pure elemental function special_log_expit(x) result(value)
        !! Logarithm of the logistic sigmoid.
        real(dp), intent(in) :: x !! logistic-transform argument
        real(dp) :: value

        value = native_log_expit(x)
    end function special_log_expit

    pure elemental function special_entr(x) result(value)
        !! Entropy contribution -x*log(x), with endpoint conventions.
        real(dp), intent(in) :: x !! nonnegative argument of -x*log(x)
        real(dp) :: value

        value = native_entr(x)
    end function special_entr

    pure elemental function special_rel_entr(x, y_arg) result(value)
        !! Relative entropy contribution x*log(x/y), with endpoint conventions.
        real(dp), intent(in) :: x !! first relative-entropy argument
        real(dp), intent(in) :: y_arg !! second relative-entropy argument
        real(dp) :: value

        value = native_rel_entr(x, y_arg)
    end function special_rel_entr

    pure elemental function special_kl_div(x, y_arg) result(value)
        !! Generalized KL contribution x*log(x/y)-x+y.
        real(dp), intent(in) :: x !! first Kullback-Leibler argument
        real(dp), intent(in) :: y_arg !! second Kullback-Leibler argument
        real(dp) :: value

        value = native_kl_div(x, y_arg)
    end function special_kl_div


    pure elemental function special_bdtr(k, n, p) result(value)
        !! Evaluate native bdtr; see its parameter/endpoint contract.
        !! Count inputs are integer-valued binary64 in [0,2147483647].
        real(dp), intent(in) :: k !! success-count threshold, finite and >= 0
        real(dp), intent(in) :: n !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: p !! event probability in [0, 1]
        real(dp) :: value

        if (.not. valid_count(n)) then
            value = quiet_nan(k)
            return
        end if
        value = native_bdtr(k, int(n), p)
    end function special_bdtr

    pure elemental function special_bdtrc(k, n, p) result(value)
        !! Evaluate native bdtrc; see its parameter/endpoint contract.
        !! Count inputs are integer-valued binary64 in [0,2147483647].
        real(dp), intent(in) :: k !! success-count threshold, finite and >= 0
        real(dp), intent(in) :: n !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: p !! event probability in [0, 1]
        real(dp) :: value

        if (.not. valid_count(n)) then
            value = quiet_nan(k)
            return
        end if
        value = native_bdtrc(k, int(n), p)
    end function special_bdtrc

    pure elemental function special_bdtri(k, n, y) result(value)
        !! Evaluate native bdtri; see its parameter/endpoint contract.
        !! Count inputs are integer-valued binary64 in [0,2147483647].
        real(dp), intent(in) :: k !! success-count threshold, finite and >= 0
        real(dp), intent(in) :: n !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: y !! target binomial CDF in [0, 1]
        real(dp) :: value

        if (.not. valid_count(n)) then
            value = quiet_nan(k)
            return
        end if
        value = native_bdtri(k, int(n), y)
    end function special_bdtri

    pure elemental function special_bdtrik(y, n, p) result(value)
        !! Evaluate native bdtrik; see its parameter/endpoint contract.
        real(dp), intent(in) :: y !! target binomial CDF in [0, 1]
        real(dp), intent(in) :: n !! number of trials, finite and >= 0
        real(dp), intent(in) :: p !! Bernoulli success probability in [0, 1]
        real(dp) :: value

        value = native_bdtrik(y, n, p)
    end function special_bdtrik

    pure elemental function special_bdtrin(k, y, p) result(value)
        !! Evaluate native bdtrin; see its parameter/endpoint contract.
        real(dp), intent(in) :: k !! success threshold, finite and >= 0
        real(dp), intent(in) :: y !! target binomial CDF in [0, 1]
        real(dp), intent(in) :: p !! Bernoulli success probability in [0, 1]
        real(dp) :: value

        value = native_bdtrin(k, y, p)
    end function special_bdtrin

    pure elemental function special_chdtr(v, x) result(value)
        !! Evaluate native chdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: v !! degrees of freedom, > 0
        real(dp), intent(in) :: x !! variate, >= 0; +infinity allowed
        real(dp) :: value

        value = native_chdtr(v, x)
    end function special_chdtr

    pure elemental function special_chdtrc(v, x) result(value)
        !! Evaluate native chdtrc; see its parameter/endpoint contract.
        real(dp), intent(in) :: v !! degrees of freedom, > 0
        real(dp), intent(in) :: x !! variate, >= 0; +infinity allowed
        real(dp) :: value

        value = native_chdtrc(v, x)
    end function special_chdtrc

    pure elemental function special_btdtria(p, b, x) result(value)
        !! Evaluate native btdtria; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! target regularized beta value in [0, 1]
        real(dp), intent(in) :: b !! second beta shape, finite and > 0
        real(dp), intent(in) :: x !! beta argument, strictly between 0 and 1
        real(dp) :: value

        value = native_btdtria(p, b, x)
    end function special_btdtria

    pure elemental function special_btdtrib(a, p, x) result(value)
        !! Evaluate native btdtrib; see its parameter/endpoint contract.
        real(dp), intent(in) :: a !! first beta shape, finite and > 0
        real(dp), intent(in) :: p !! target regularized beta value in [0, 1]
        real(dp), intent(in) :: x !! beta argument, strictly between 0 and 1
        real(dp) :: value

        value = native_btdtrib(a, p, x)
    end function special_btdtrib

    pure elemental function special_chdtri(v, p) result(value)
        !! Evaluate native chdtri; see its parameter/endpoint contract.
        real(dp), intent(in) :: v !! degrees of freedom, finite and > 0
        real(dp), intent(in) :: p !! upper-tail probability in [0, 1]
        real(dp) :: value

        value = native_chdtri(v, p)
    end function special_chdtri

    pure elemental function special_chdtriv(p, x) result(value)
        !! Evaluate native chdtriv; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! target chi-square CDF in [0, 1]
        real(dp), intent(in) :: x !! positive chi-square variate
        real(dp) :: value

        value = native_chdtriv(p, x)
    end function special_chdtriv

    pure elemental function special_fdtr(dfn, dfd, x) result(value)
        !! Evaluate native fdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: x !! variate, >= 0; +infinity allowed
        real(dp) :: value

        value = native_fdtr(dfn, dfd, x)
    end function special_fdtr

    pure elemental function special_fdtrc(dfn, dfd, x) result(value)
        !! Evaluate native fdtrc; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: x !! variate, >= 0; +infinity allowed
        real(dp) :: value

        value = native_fdtrc(dfn, dfd, x)
    end function special_fdtrc

    pure elemental function special_fdtri(dfn, dfd, p) result(value)
        !! Evaluate native fdtri; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp) :: value

        value = native_fdtri(dfn, dfd, p)
    end function special_fdtri

    pure elemental function special_fdtridfd(dfn, p, x) result(value)
        !! Evaluate native fdtridfd; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
        real(dp), intent(in) :: p !! target F CDF in [0, 1]
        real(dp), intent(in) :: x !! positive finite F variate
        real(dp) :: value

        value = native_fdtridfd(dfn, p, x)
    end function special_fdtridfd

    pure elemental function special_gdtr(a, b, x) result(value)
        !! Evaluate native gdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: a !! rate parameter, finite and > 0
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: x !! variate, >= 0; +infinity allowed
        real(dp) :: value

        value = native_gdtr(a, b, x)
    end function special_gdtr

    pure elemental function special_gdtrc(a, b, x) result(value)
        !! Evaluate native gdtrc; see its parameter/endpoint contract.
        real(dp), intent(in) :: a !! rate parameter, finite and > 0
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: x !! variate, >= 0; +infinity allowed
        real(dp) :: value

        value = native_gdtrc(a, b, x)
    end function special_gdtrc

    pure elemental function special_gdtria(p, b, x) result(value)
        !! Evaluate native gdtria; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: x !! variate, finite and > 0
        real(dp) :: value

        value = native_gdtria(p, b, x)
    end function special_gdtria

    pure elemental function special_gdtrib(a, p, x) result(value)
        !! Evaluate native gdtrib; see its parameter/endpoint contract.
        real(dp), intent(in) :: a !! gamma rate, finite and > 0
        real(dp), intent(in) :: p !! target gamma CDF in [0, 1]
        real(dp), intent(in) :: x !! positive finite variate
        real(dp) :: value

        value = native_gdtrib(a, p, x)
    end function special_gdtrib

    pure elemental function special_gdtrix(a, b, p) result(value)
        !! Evaluate native gdtrix; see its parameter/endpoint contract.
        real(dp), intent(in) :: a !! rate parameter, finite and > 0
        real(dp), intent(in) :: b !! shape parameter, finite and > 0
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp) :: value

        value = native_gdtrix(a, b, p)
    end function special_gdtrix

    pure elemental function special_nbdtr(k, n, p) result(value)
        !! Evaluate native nbdtr; see its parameter/endpoint contract.
        !! Count inputs are integer-valued binary64 in [0,2147483647].
        real(dp), intent(in) :: k !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: n !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: p !! Bernoulli success probability in [0, 1]
        real(dp) :: value

        if (.not. valid_count(k) .or. .not. valid_count(n)) then
            value = quiet_nan(k)
            return
        end if
        value = native_nbdtr(int(k), int(n), p)
    end function special_nbdtr

    pure elemental function special_nbdtrc(k, n, p) result(value)
        !! Evaluate native nbdtrc; see its parameter/endpoint contract.
        !! Count inputs are integer-valued binary64 in [0,2147483647].
        real(dp), intent(in) :: k !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: n !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: p !! Bernoulli success probability in [0, 1]
        real(dp) :: value

        if (.not. valid_count(k) .or. .not. valid_count(n)) then
            value = quiet_nan(k)
            return
        end if
        value = native_nbdtrc(int(k), int(n), p)
    end function special_nbdtrc

    pure elemental function special_nbdtri(k, n, y) result(value)
        !! Evaluate native nbdtri; see its parameter/endpoint contract.
        !! Count inputs are integer-valued binary64 in [0,2147483647].
        real(dp), intent(in) :: k !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: n !! integer-valued count; native domain restrictions apply
        real(dp), intent(in) :: y !! target negative-binomial CDF in [0, 1]
        real(dp) :: value

        if (.not. valid_count(k) .or. .not. valid_count(n)) then
            value = quiet_nan(k)
            return
        end if
        value = native_nbdtri(int(k), int(n), y)
    end function special_nbdtri

    pure elemental function special_nbdtrik(y, n, p) result(value)
        !! Evaluate native nbdtrik; see its parameter/endpoint contract.
        real(dp), intent(in) :: y !! target negative-binomial CDF in [0, 1]
        real(dp), intent(in) :: n !! success-shape parameter, finite and > 0
        real(dp), intent(in) :: p !! Bernoulli success probability in [0, 1]
        real(dp) :: value

        value = native_nbdtrik(y, n, p)
    end function special_nbdtrik

    pure elemental function special_nbdtrin(k, y, p) result(value)
        !! Evaluate native nbdtrin; see its parameter/endpoint contract.
        real(dp), intent(in) :: k !! failure threshold, finite and >= 0
        real(dp), intent(in) :: y !! target negative-binomial CDF in [0, 1]
        real(dp), intent(in) :: p !! Bernoulli success probability in [0, 1]
        real(dp) :: value

        value = native_nbdtrin(k, y, p)
    end function special_nbdtrin

    pure elemental function special_pdtr(k, m) result(value)
        !! Evaluate native pdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: k !! occurrence-count threshold, >= 0; +infinity allowed
        real(dp), intent(in) :: m !! Poisson mean, >= 0; +infinity allowed
        real(dp) :: value

        value = native_pdtr(k, m)
    end function special_pdtr

    pure elemental function special_pdtrc(k, m) result(value)
        !! Evaluate native pdtrc; see its parameter/endpoint contract.
        real(dp), intent(in) :: k !! occurrence-count threshold, >= 0; +infinity allowed
        real(dp), intent(in) :: m !! Poisson mean, >= 0; +infinity allowed
        real(dp) :: value

        value = native_pdtrc(k, m)
    end function special_pdtrc

    pure elemental function special_pdtri(k, y) result(value)
        !! Evaluate native pdtri; see its parameter/endpoint contract.
        real(dp), intent(in) :: k !! occurrence-count threshold, finite and >= 0
        real(dp), intent(in) :: y !! target Poisson CDF in [0, 1]
        real(dp) :: value

        value = native_pdtri(k, y)
    end function special_pdtri

    pure elemental function special_pdtrik(p, m) result(value)
        !! Evaluate native pdtrik; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! target Poisson CDF in [0, 1]
        real(dp), intent(in) :: m !! Poisson mean, finite and >= 0
        real(dp) :: value

        value = native_pdtrik(p, m)
    end function special_pdtrik

    pure elemental function special_nrdtrimn(p, std, x) result(value)
        !! Evaluate native nrdtrimn; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! normal CDF value in [0, 1]
        real(dp), intent(in) :: std !! standard deviation, finite and > 0
        real(dp), intent(in) :: x !! finite quantile
        real(dp) :: value

        value = native_nrdtrimn(p, std, x)
    end function special_nrdtrimn

    pure elemental function special_nrdtrisd(mn, p, x) result(value)
        !! Evaluate native nrdtrisd; see its parameter/endpoint contract.
        real(dp), intent(in) :: mn !! finite normal mean
        real(dp), intent(in) :: p !! normal CDF value strictly between 0 and 1
        real(dp), intent(in) :: x !! finite quantile
        real(dp) :: value

        value = native_nrdtrisd(mn, p, x)
    end function special_nrdtrisd

    pure elemental function special_stdtr(df, t) result(value)
        !! Evaluate native stdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: df !! degrees of freedom, > 0; +infinity gives normal
        real(dp), intent(in) :: t !! Student-t variate
        real(dp) :: value

        value = native_stdtr(df, t)
    end function special_stdtr

    pure elemental function special_stdtridf(p, t) result(value)
        !! Evaluate native stdtridf; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! target Student-t CDF in [0, 1]
        real(dp), intent(in) :: t !! finite Student-t variate
        real(dp) :: value

        value = native_stdtridf(p, t)
    end function special_stdtridf

    pure elemental function special_stdtrit(df, p) result(value)
        !! Evaluate native stdtrit; see its parameter/endpoint contract.
        real(dp), intent(in) :: df !! degrees of freedom, > 0; +infinity gives normal
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp) :: value

        value = native_stdtrit(df, p)
    end function special_stdtrit

    pure elemental function special_chndtr(x, df, nc) result(value)
        !! Evaluate native chndtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: x !! nonnegative chi-square variate; +infinity allowed
        real(dp), intent(in) :: df !! positive finite degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp) :: value

        value = native_chndtr(x, df, nc)
    end function special_chndtr

    pure elemental function special_chndtridf(x, p, nc) result(value)
        !! Evaluate native chndtridf; see its parameter/endpoint contract.
        real(dp), intent(in) :: x !! positive finite chi-square variate
        real(dp), intent(in) :: p !! target lower-tail probability in [0, 1]
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp) :: value

        value = native_chndtridf(x, p, nc)
    end function special_chndtridf

    pure elemental function special_chndtrinc(x, df, p) result(value)
        !! Evaluate native chndtrinc; see its parameter/endpoint contract.
        real(dp), intent(in) :: x !! positive finite chi-square variate
        real(dp), intent(in) :: df !! positive finite degrees of freedom
        real(dp), intent(in) :: p !! target lower-tail probability in [0, 1]
        real(dp) :: value

        value = native_chndtrinc(x, df, p)
    end function special_chndtrinc

    pure elemental function special_chndtrix(p, df, nc) result(value)
        !! Evaluate native chndtrix; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: df !! positive finite degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp) :: value

        value = native_chndtrix(p, df, nc)
    end function special_chndtrix

    pure elemental function special_ncfdtr(dfn, dfd, nc, f) result(value)
        !! Evaluate native ncfdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! positive finite numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive finite denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp), intent(in) :: f !! nonnegative F variate; +infinity allowed
        real(dp) :: value

        value = native_ncfdtr(dfn, dfd, nc, f)
    end function special_ncfdtr

    pure elemental function special_ncfdtri(dfn, dfd, nc, p) result(value)
        !! Evaluate native ncfdtri; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! positive finite numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive finite denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp) :: value

        value = native_ncfdtri(dfn, dfd, nc, p)
    end function special_ncfdtri

    pure elemental function special_ncfdtridfd(dfn, p, nc, f) result(value)
        !! Evaluate native ncfdtridfd; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! positive finite numerator degrees of freedom
        real(dp), intent(in) :: p !! target lower-tail probability in (0, 1)
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp), intent(in) :: f !! positive finite F variate
        real(dp) :: value

        value = native_ncfdtridfd(dfn, p, nc, f)
    end function special_ncfdtridfd

    pure elemental function special_ncfdtridfn(p, dfd, nc, f) result(value)
        !! Evaluate native ncfdtridfn; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! target lower-tail probability in (0, 1)
        real(dp), intent(in) :: dfd !! positive finite denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative finite noncentrality parameter
        real(dp), intent(in) :: f !! positive finite F variate
        real(dp) :: value

        value = native_ncfdtridfn(p, dfd, nc, f)
    end function special_ncfdtridfn

    pure elemental function special_ncfdtrinc(dfn, dfd, p, f) result(value)
        !! Evaluate native ncfdtrinc; see its parameter/endpoint contract.
        real(dp), intent(in) :: dfn !! positive finite numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive finite denominator degrees of freedom
        real(dp), intent(in) :: p !! target lower-tail probability in [0, 1]
        real(dp), intent(in) :: f !! positive finite F variate
        real(dp) :: value

        value = native_ncfdtrinc(dfn, dfd, p, f)
    end function special_ncfdtrinc

    pure elemental function special_nctdtr(df, nc, t) result(value)
        !! Evaluate native nctdtr; see its parameter/endpoint contract.
        real(dp), intent(in) :: df !! positive finite degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: t !! Student-t variate; infinities allowed
        real(dp) :: value

        value = native_nctdtr(df, nc, t)
    end function special_nctdtr

    pure elemental function special_nctdtridf(p, nc, t) result(value)
        !! Evaluate native nctdtridf; see its parameter/endpoint contract.
        real(dp), intent(in) :: p !! target lower-tail probability in (0, 1)
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: t !! finite Student-t variate
        real(dp) :: value

        value = native_nctdtridf(p, nc, t)
    end function special_nctdtridf

    pure elemental function special_nctdtrinc(df, p, t) result(value)
        !! Evaluate native nctdtrinc; see its parameter/endpoint contract.
        real(dp), intent(in) :: df !! positive finite degrees of freedom
        real(dp), intent(in) :: p !! target lower-tail probability in [0, 1]
        real(dp), intent(in) :: t !! finite Student-t variate
        real(dp) :: value

        value = native_nctdtrinc(df, p, t)
    end function special_nctdtrinc

    pure elemental function special_nctdtrit(df, nc, p) result(value)
        !! Evaluate native nctdtrit; see its parameter/endpoint contract.
        real(dp), intent(in) :: df !! positive finite degrees of freedom
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: p !! lower-tail probability in [0, 1]
        real(dp) :: value

        value = native_nctdtrit(df, nc, p)
    end function special_nctdtrit

    pure elemental logical function valid_count(value) result(valid)
        real(dp), intent(in) :: value !! candidate integer-valued count in [0,2147483647]

        valid = .false.
        if (.not. ieee_is_finite(value)) return
        if (value < 0.0_dp .or. value > real(min(huge(0), 2147483647), dp)) return
        valid = value == aint(value)
    end function valid_count
    pure elemental logical function valid_special_integer(value, reserve_increment) result(valid)
        real(dp), intent(in) :: value !! candidate default-integer argument in binary64
        logical, intent(in) :: reserve_increment !! reserve one unit for native n+1 or loop increment
        real(dp) :: maximum

        valid = .false.
        if (.not. ieee_is_finite(value)) return
        maximum = real(min(huge(0), 2147483647), dp)
        if (reserve_increment) maximum = maximum - 1.0_dp
        if (value < -real(min(huge(0), 2147483647), dp) .or. value > maximum) return
        valid = value == aint(value)
    end function valid_special_integer
end module scifort_distribution_special_bridge
