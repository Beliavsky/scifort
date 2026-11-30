! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_pearson3_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_pearson3, only : &
        native_pdf => pearson3_pdf, &
        native_logpdf => pearson3_logpdf, &
        native_cdf => pearson3_cdf, &
        native_sf => pearson3_sf, &
        native_logcdf => pearson3_logcdf, &
        native_logsf => pearson3_logsf, &
        native_ppf => pearson3_ppf, &
        native_isf => pearson3_isf
    implicit none
    private
    public :: pearson3_pdf
    public :: pearson3_logpdf
    public :: pearson3_cdf
    public :: pearson3_sf
    public :: pearson3_logcdf
    public :: pearson3_logsf
    public :: pearson3_ppf
    public :: pearson3_isf
contains

    pure elemental function pearson3_pdf(x, skew, loc, scale) result(y)
        !! Evaluate native pearson3 pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, skew, loc, scale)
    end function pearson3_pdf

    pure elemental function pearson3_logpdf(x, skew, loc, scale) result(y)
        !! Evaluate native pearson3 logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, skew, loc, scale)
    end function pearson3_logpdf

    pure elemental function pearson3_cdf(x, skew, loc, scale) result(y)
        !! Evaluate native pearson3 cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, skew, loc, scale)
    end function pearson3_cdf

    pure elemental function pearson3_sf(x, skew, loc, scale) result(y)
        !! Evaluate native pearson3 sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, skew, loc, scale)
    end function pearson3_sf

    pure elemental function pearson3_logcdf(x, skew, loc, scale) result(y)
        !! Evaluate native pearson3 logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, skew, loc, scale)
    end function pearson3_logcdf

    pure elemental function pearson3_logsf(x, skew, loc, scale) result(y)
        !! Evaluate native pearson3 logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, skew, loc, scale)
    end function pearson3_logsf

    pure elemental function pearson3_ppf(q, skew, loc, scale) result(y)
        !! Evaluate native pearson3 ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, skew, loc, scale)
    end function pearson3_ppf

    pure elemental function pearson3_isf(q, skew, loc, scale) result(y)
        !! Evaluate native pearson3 isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: skew !! finite Pearson III skewness parameter
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, skew, loc, scale)
    end function pearson3_isf
end module scifort_pearson3_probability_bridge
