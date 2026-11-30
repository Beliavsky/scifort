! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_wrapcauchy_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_wrapcauchy, only : &
        native_pdf => wrapcauchy_pdf, &
        native_logpdf => wrapcauchy_logpdf, &
        native_cdf => wrapcauchy_cdf, &
        native_sf => wrapcauchy_sf, &
        native_logcdf => wrapcauchy_logcdf, &
        native_logsf => wrapcauchy_logsf, &
        native_ppf => wrapcauchy_ppf, &
        native_isf => wrapcauchy_isf
    implicit none
    private
    public :: wrapcauchy_pdf
    public :: wrapcauchy_logpdf
    public :: wrapcauchy_cdf
    public :: wrapcauchy_sf
    public :: wrapcauchy_logcdf
    public :: wrapcauchy_logsf
    public :: wrapcauchy_ppf
    public :: wrapcauchy_isf
contains

    pure elemental function wrapcauchy_pdf(x, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function wrapcauchy_pdf

    pure elemental function wrapcauchy_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function wrapcauchy_logpdf

    pure elemental function wrapcauchy_cdf(x, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function wrapcauchy_cdf

    pure elemental function wrapcauchy_sf(x, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function wrapcauchy_sf

    pure elemental function wrapcauchy_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function wrapcauchy_logcdf

    pure elemental function wrapcauchy_logsf(x, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function wrapcauchy_logsf

    pure elemental function wrapcauchy_ppf(q, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function wrapcauchy_ppf

    pure elemental function wrapcauchy_isf(q, c, loc, scale) result(y)
        !! Evaluate native wrapcauchy isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive angular scale
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function wrapcauchy_isf
end module scifort_wrapcauchy_probability_bridge
