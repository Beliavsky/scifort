! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gausshyper_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gausshyper, only : &
        native_pdf => gausshyper_pdf, &
        native_logpdf => gausshyper_logpdf, &
        native_cdf => gausshyper_cdf, &
        native_sf => gausshyper_sf, &
        native_logcdf => gausshyper_logcdf, &
        native_logsf => gausshyper_logsf, &
        native_ppf => gausshyper_ppf, &
        native_isf => gausshyper_isf
    implicit none
    private
    public :: gausshyper_pdf
    public :: gausshyper_logpdf
    public :: gausshyper_cdf
    public :: gausshyper_sf
    public :: gausshyper_logcdf
    public :: gausshyper_logsf
    public :: gausshyper_ppf
    public :: gausshyper_isf
contains

    pure elemental function gausshyper_pdf(x, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, c, z, loc, scale)
    end function gausshyper_pdf

    pure elemental function gausshyper_logpdf(x, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, c, z, loc, scale)
    end function gausshyper_logpdf

    pure elemental function gausshyper_cdf(x, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, c, z, loc, scale)
    end function gausshyper_cdf

    pure elemental function gausshyper_sf(x, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, c, z, loc, scale)
    end function gausshyper_sf

    pure elemental function gausshyper_logcdf(x, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, c, z, loc, scale)
    end function gausshyper_logcdf

    pure elemental function gausshyper_logsf(x, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, c, z, loc, scale)
    end function gausshyper_logsf

    pure elemental function gausshyper_ppf(q, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, c, z, loc, scale)
    end function gausshyper_ppf

    pure elemental function gausshyper_isf(q, a, b, c, z, loc, scale) result(y)
        !! Evaluate native gausshyper isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive first beta-shape parameter
        real(dp), intent(in) :: b !! positive second beta-shape parameter
        real(dp), intent(in) :: c !! finite hypergeometric tilt exponent
        real(dp), intent(in) :: z !! finite tilt parameter greater than -1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, c, z, loc, scale)
    end function gausshyper_isf
end module scifort_gausshyper_probability_bridge
