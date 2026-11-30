! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_skewcauchy_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_skewcauchy, only : &
        native_pdf => skewcauchy_pdf, &
        native_logpdf => skewcauchy_logpdf, &
        native_cdf => skewcauchy_cdf, &
        native_sf => skewcauchy_sf, &
        native_logcdf => skewcauchy_logcdf, &
        native_logsf => skewcauchy_logsf, &
        native_ppf => skewcauchy_ppf, &
        native_isf => skewcauchy_isf
    implicit none
    private
    public :: skewcauchy_pdf
    public :: skewcauchy_logpdf
    public :: skewcauchy_cdf
    public :: skewcauchy_sf
    public :: skewcauchy_logcdf
    public :: skewcauchy_logsf
    public :: skewcauchy_ppf
    public :: skewcauchy_isf
contains

    pure elemental function skewcauchy_pdf(x, a, loc, scale) result(y)
        !! Evaluate native skewcauchy pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function skewcauchy_pdf

    pure elemental function skewcauchy_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native skewcauchy logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function skewcauchy_logpdf

    pure elemental function skewcauchy_cdf(x, a, loc, scale) result(y)
        !! Evaluate native skewcauchy cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function skewcauchy_cdf

    pure elemental function skewcauchy_sf(x, a, loc, scale) result(y)
        !! Evaluate native skewcauchy sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function skewcauchy_sf

    pure elemental function skewcauchy_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native skewcauchy logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function skewcauchy_logcdf

    pure elemental function skewcauchy_logsf(x, a, loc, scale) result(y)
        !! Evaluate native skewcauchy logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function skewcauchy_logsf

    pure elemental function skewcauchy_ppf(q, a, loc, scale) result(y)
        !! Evaluate native skewcauchy ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function skewcauchy_ppf

    pure elemental function skewcauchy_isf(q, a, loc, scale) result(y)
        !! Evaluate native skewcauchy isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! skewness parameter strictly between -1 and 1
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function skewcauchy_isf
end module scifort_skewcauchy_probability_bridge
