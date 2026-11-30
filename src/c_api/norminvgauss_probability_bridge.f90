! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_norminvgauss_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_norminvgauss, only : &
        native_pdf => norminvgauss_pdf, &
        native_logpdf => norminvgauss_logpdf, &
        native_cdf => norminvgauss_cdf, &
        native_sf => norminvgauss_sf, &
        native_logcdf => norminvgauss_logcdf, &
        native_logsf => norminvgauss_logsf, &
        native_ppf => norminvgauss_ppf, &
        native_isf => norminvgauss_isf
    implicit none
    private
    public :: norminvgauss_pdf
    public :: norminvgauss_logpdf
    public :: norminvgauss_cdf
    public :: norminvgauss_sf
    public :: norminvgauss_logcdf
    public :: norminvgauss_logsf
    public :: norminvgauss_ppf
    public :: norminvgauss_isf
contains

    pure elemental function norminvgauss_pdf(x, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, b, loc, scale)
    end function norminvgauss_pdf

    pure elemental function norminvgauss_logpdf(x, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, b, loc, scale)
    end function norminvgauss_logpdf

    pure elemental function norminvgauss_cdf(x, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, b, loc, scale)
    end function norminvgauss_cdf

    pure elemental function norminvgauss_sf(x, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, b, loc, scale)
    end function norminvgauss_sf

    pure elemental function norminvgauss_logcdf(x, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, b, loc, scale)
    end function norminvgauss_logcdf

    pure elemental function norminvgauss_logsf(x, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, b, loc, scale)
    end function norminvgauss_logsf

    pure elemental function norminvgauss_ppf(q, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, b, loc, scale)
    end function norminvgauss_ppf

    pure elemental function norminvgauss_isf(q, a, b, loc, scale) result(y)
        !! Evaluate native norminvgauss isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive tail shape with abs(b) < a
        real(dp), intent(in) :: b !! skew shape satisfying abs(b) < a
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, b, loc, scale)
    end function norminvgauss_isf
end module scifort_norminvgauss_probability_bridge
