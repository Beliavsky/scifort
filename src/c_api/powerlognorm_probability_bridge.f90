! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_powerlognorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_powerlognorm, only : &
        native_pdf => powerlognorm_pdf, &
        native_logpdf => powerlognorm_logpdf, &
        native_cdf => powerlognorm_cdf, &
        native_sf => powerlognorm_sf, &
        native_logcdf => powerlognorm_logcdf, &
        native_logsf => powerlognorm_logsf, &
        native_ppf => powerlognorm_ppf, &
        native_isf => powerlognorm_isf
    implicit none
    private
    public :: powerlognorm_pdf
    public :: powerlognorm_logpdf
    public :: powerlognorm_cdf
    public :: powerlognorm_sf
    public :: powerlognorm_logcdf
    public :: powerlognorm_logsf
    public :: powerlognorm_ppf
    public :: powerlognorm_isf
contains

    pure elemental function powerlognorm_pdf(x, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, s, loc, scale)
    end function powerlognorm_pdf

    pure elemental function powerlognorm_logpdf(x, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, s, loc, scale)
    end function powerlognorm_logpdf

    pure elemental function powerlognorm_cdf(x, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, s, loc, scale)
    end function powerlognorm_cdf

    pure elemental function powerlognorm_sf(x, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, s, loc, scale)
    end function powerlognorm_sf

    pure elemental function powerlognorm_logcdf(x, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, s, loc, scale)
    end function powerlognorm_logcdf

    pure elemental function powerlognorm_logsf(x, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, s, loc, scale)
    end function powerlognorm_logsf

    pure elemental function powerlognorm_ppf(q, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, s, loc, scale)
    end function powerlognorm_ppf

    pure elemental function powerlognorm_isf(q, c, s, loc, scale) result(y)
        !! Evaluate native powerlognorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite power shape parameter
        real(dp), intent(in) :: s !! positive finite lognormal shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, s, loc, scale)
    end function powerlognorm_isf
end module scifort_powerlognorm_probability_bridge
