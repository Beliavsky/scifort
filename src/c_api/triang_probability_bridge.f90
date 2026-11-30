! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_triang_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_triang, only : &
        native_pdf => triang_pdf, &
        native_logpdf => triang_logpdf, &
        native_cdf => triang_cdf, &
        native_sf => triang_sf, &
        native_logcdf => triang_logcdf, &
        native_logsf => triang_logsf, &
        native_ppf => triang_ppf, &
        native_isf => triang_isf
    implicit none
    private
    public :: triang_pdf
    public :: triang_logpdf
    public :: triang_cdf
    public :: triang_sf
    public :: triang_logcdf
    public :: triang_logsf
    public :: triang_ppf
    public :: triang_isf
contains

    pure elemental function triang_pdf(x, c, loc, scale) result(y)
        !! Evaluate native triang pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function triang_pdf

    pure elemental function triang_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native triang logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function triang_logpdf

    pure elemental function triang_cdf(x, c, loc, scale) result(y)
        !! Evaluate native triang cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function triang_cdf

    pure elemental function triang_sf(x, c, loc, scale) result(y)
        !! Evaluate native triang sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function triang_sf

    pure elemental function triang_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native triang logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function triang_logcdf

    pure elemental function triang_logsf(x, c, loc, scale) result(y)
        !! Evaluate native triang logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function triang_logsf

    pure elemental function triang_ppf(q, c, loc, scale) result(y)
        !! Evaluate native triang ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function triang_ppf

    pure elemental function triang_isf(q, c, loc, scale) result(y)
        !! Evaluate native triang isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! standardized mode in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! support width, finite and > 0
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function triang_isf
end module scifort_triang_probability_bridge
