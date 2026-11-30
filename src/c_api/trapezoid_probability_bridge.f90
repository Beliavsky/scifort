! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_trapezoid_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_trapezoid, only : &
        native_pdf => trapezoid_pdf, &
        native_logpdf => trapezoid_logpdf, &
        native_cdf => trapezoid_cdf, &
        native_sf => trapezoid_sf, &
        native_logcdf => trapezoid_logcdf, &
        native_logsf => trapezoid_logsf, &
        native_ppf => trapezoid_ppf, &
        native_isf => trapezoid_isf
    implicit none
    private
    public :: trapezoid_pdf
    public :: trapezoid_logpdf
    public :: trapezoid_cdf
    public :: trapezoid_sf
    public :: trapezoid_logcdf
    public :: trapezoid_logsf
    public :: trapezoid_ppf
    public :: trapezoid_isf
contains

    pure elemental function trapezoid_pdf(x, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_pdf(x, c, d, loc, scale)
    end function trapezoid_pdf

    pure elemental function trapezoid_logpdf(x, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logpdf(x, c, d, loc, scale)
    end function trapezoid_logpdf

    pure elemental function trapezoid_cdf(x, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_cdf(x, c, d, loc, scale)
    end function trapezoid_cdf

    pure elemental function trapezoid_sf(x, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_sf(x, c, d, loc, scale)
    end function trapezoid_sf

    pure elemental function trapezoid_logcdf(x, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logcdf(x, c, d, loc, scale)
    end function trapezoid_logcdf

    pure elemental function trapezoid_logsf(x, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_logsf(x, c, d, loc, scale)
    end function trapezoid_logsf

    pure elemental function trapezoid_ppf(q, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_ppf(q, c, d, loc, scale)
    end function trapezoid_ppf

    pure elemental function trapezoid_isf(q, c, d, loc, scale) result(y)
        !! Evaluate native trapezoid isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! standardized left edge of the plateau in [0,1]
        real(dp), intent(in) :: d !! standardized right edge of the plateau in [c,1]
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive support width
        real(dp) :: y

        y = native_isf(q, c, d, loc, scale)
    end function trapezoid_isf
end module scifort_trapezoid_probability_bridge
