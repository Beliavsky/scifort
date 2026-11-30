! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_jf_skew_t_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_jf_skew_t, only : &
        native_pdf => jf_skew_t_pdf, &
        native_logpdf => jf_skew_t_logpdf, &
        native_cdf => jf_skew_t_cdf, &
        native_sf => jf_skew_t_sf, &
        native_logcdf => jf_skew_t_logcdf, &
        native_logsf => jf_skew_t_logsf, &
        native_ppf => jf_skew_t_ppf, &
        native_isf => jf_skew_t_isf
    implicit none
    private
    public :: jf_skew_t_pdf
    public :: jf_skew_t_logpdf
    public :: jf_skew_t_cdf
    public :: jf_skew_t_sf
    public :: jf_skew_t_logcdf
    public :: jf_skew_t_logsf
    public :: jf_skew_t_ppf
    public :: jf_skew_t_isf
contains

    pure elemental function jf_skew_t_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function jf_skew_t_pdf

    pure elemental function jf_skew_t_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function jf_skew_t_logpdf

    pure elemental function jf_skew_t_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function jf_skew_t_cdf

    pure elemental function jf_skew_t_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function jf_skew_t_sf

    pure elemental function jf_skew_t_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function jf_skew_t_logcdf

    pure elemental function jf_skew_t_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function jf_skew_t_logsf

    pure elemental function jf_skew_t_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function jf_skew_t_ppf

    pure elemental function jf_skew_t_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native jf_skew_t isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive left-shape parameter
        real(dp), intent(in) :: b !! positive right-shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function jf_skew_t_isf
end module scifort_jf_skew_t_probability_bridge
