! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_johnsonsu_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_johnsonsu, only : &
        native_pdf => johnsonsu_pdf, &
        native_logpdf => johnsonsu_logpdf, &
        native_cdf => johnsonsu_cdf, &
        native_sf => johnsonsu_sf, &
        native_logcdf => johnsonsu_logcdf, &
        native_logsf => johnsonsu_logsf, &
        native_ppf => johnsonsu_ppf, &
        native_isf => johnsonsu_isf
    implicit none
    private
    public :: johnsonsu_pdf
    public :: johnsonsu_logpdf
    public :: johnsonsu_cdf
    public :: johnsonsu_sf
    public :: johnsonsu_logcdf
    public :: johnsonsu_logsf
    public :: johnsonsu_ppf
    public :: johnsonsu_isf
contains

    pure elemental function johnsonsu_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function johnsonsu_pdf

    pure elemental function johnsonsu_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function johnsonsu_logpdf

    pure elemental function johnsonsu_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function johnsonsu_cdf

    pure elemental function johnsonsu_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function johnsonsu_sf

    pure elemental function johnsonsu_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function johnsonsu_logcdf

    pure elemental function johnsonsu_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function johnsonsu_logsf

    pure elemental function johnsonsu_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function johnsonsu_ppf

    pure elemental function johnsonsu_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native johnsonsu isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! finite first Johnson SU shape parameter
        real(dp), intent(in) :: b !! positive finite second Johnson SU shape parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function johnsonsu_isf
end module scifort_johnsonsu_probability_bridge
