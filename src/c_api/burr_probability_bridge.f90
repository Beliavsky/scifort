! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_burr_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_burr, only : &
        native_pdf => burr_pdf, &
        native_logpdf => burr_logpdf, &
        native_cdf => burr_cdf, &
        native_sf => burr_sf, &
        native_logcdf => burr_logcdf, &
        native_logsf => burr_logsf, &
        native_ppf => burr_ppf, &
        native_isf => burr_isf
    implicit none
    private
    public :: burr_pdf
    public :: burr_logpdf
    public :: burr_cdf
    public :: burr_sf
    public :: burr_logcdf
    public :: burr_logsf
    public :: burr_ppf
    public :: burr_isf
contains

    pure elemental function burr_pdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, d, loc, scale)
    end function burr_pdf

    pure elemental function burr_logpdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, d, loc, scale)
    end function burr_logpdf

    pure elemental function burr_cdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, d, loc, scale)
    end function burr_cdf

    pure elemental function burr_sf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, d, loc, scale)
    end function burr_sf

    pure elemental function burr_logcdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, d, loc, scale)
    end function burr_logcdf

    pure elemental function burr_logsf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, d, loc, scale)
    end function burr_logsf

    pure elemental function burr_ppf(q, c, d, loc, scale) result(y)
        !! Evaluate native burr ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, d, loc, scale)
    end function burr_ppf

    pure elemental function burr_isf(q, c, d, loc, scale) result(y)
        !! Evaluate native burr isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, d, loc, scale)
    end function burr_isf
end module scifort_burr_probability_bridge
