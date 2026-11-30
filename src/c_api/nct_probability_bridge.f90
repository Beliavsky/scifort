! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_nct_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_nct, only : &
        native_pdf => nct_pdf, &
        native_logpdf => nct_logpdf, &
        native_cdf => nct_cdf, &
        native_sf => nct_sf, &
        native_logcdf => nct_logcdf, &
        native_logsf => nct_logsf, &
        native_ppf => nct_ppf, &
        native_isf => nct_isf
    implicit none
    private
    public :: nct_pdf
    public :: nct_logpdf
    public :: nct_cdf
    public :: nct_sf
    public :: nct_logcdf
    public :: nct_logsf
    public :: nct_ppf
    public :: nct_isf
contains

    pure elemental function nct_pdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native nct pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, df, nc, loc, scale)
    end function nct_pdf

    pure elemental function nct_logpdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native nct logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, df, nc, loc, scale)
    end function nct_logpdf

    pure elemental function nct_cdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native nct cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, df, nc, loc, scale)
    end function nct_cdf

    pure elemental function nct_sf(x, df, nc, loc, scale) result(y)
        !! Evaluate native nct sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, df, nc, loc, scale)
    end function nct_sf

    pure elemental function nct_logcdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native nct logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, df, nc, loc, scale)
    end function nct_logcdf

    pure elemental function nct_logsf(x, df, nc, loc, scale) result(y)
        !! Evaluate native nct logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, df, nc, loc, scale)
    end function nct_logsf

    pure elemental function nct_ppf(q, df, nc, loc, scale) result(y)
        !! Evaluate native nct ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, df, nc, loc, scale)
    end function nct_ppf

    pure elemental function nct_isf(q, df, nc, loc, scale) result(y)
        !! Evaluate native nct isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: df !! positive degrees of freedom; +infinity gives a shifted normal
        real(dp), intent(in) :: nc !! finite noncentrality parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, df, nc, loc, scale)
    end function nct_isf
end module scifort_nct_probability_bridge
