! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_burr12_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_burr12, only : &
        native_pdf => burr12_pdf, &
        native_logpdf => burr12_logpdf, &
        native_cdf => burr12_cdf, &
        native_sf => burr12_sf, &
        native_logcdf => burr12_logcdf, &
        native_logsf => burr12_logsf, &
        native_ppf => burr12_ppf, &
        native_isf => burr12_isf
    implicit none
    private
    public :: burr12_pdf
    public :: burr12_logpdf
    public :: burr12_cdf
    public :: burr12_sf
    public :: burr12_logcdf
    public :: burr12_logsf
    public :: burr12_ppf
    public :: burr12_isf
contains

    pure elemental function burr12_pdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr12 pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, d, loc, scale)
    end function burr12_pdf

    pure elemental function burr12_logpdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr12 logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, d, loc, scale)
    end function burr12_logpdf

    pure elemental function burr12_cdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr12 cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, d, loc, scale)
    end function burr12_cdf

    pure elemental function burr12_sf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr12 sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, d, loc, scale)
    end function burr12_sf

    pure elemental function burr12_logcdf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr12 logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, d, loc, scale)
    end function burr12_logcdf

    pure elemental function burr12_logsf(x, c, d, loc, scale) result(y)
        !! Evaluate native burr12 logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, d, loc, scale)
    end function burr12_logsf

    pure elemental function burr12_ppf(q, c, d, loc, scale) result(y)
        !! Evaluate native burr12 ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, d, loc, scale)
    end function burr12_ppf

    pure elemental function burr12_isf(q, c, d, loc, scale) result(y)
        !! Evaluate native burr12 isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: c !! positive finite first Burr shape parameter
        real(dp), intent(in) :: d !! positive finite second Burr shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, d, loc, scale)
    end function burr12_isf
end module scifort_burr12_probability_bridge
