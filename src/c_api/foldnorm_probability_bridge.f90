! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_foldnorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_foldnorm, only : &
        native_pdf => foldnorm_pdf, &
        native_logpdf => foldnorm_logpdf, &
        native_cdf => foldnorm_cdf, &
        native_sf => foldnorm_sf, &
        native_logcdf => foldnorm_logcdf, &
        native_logsf => foldnorm_logsf, &
        native_ppf => foldnorm_ppf, &
        native_isf => foldnorm_isf
    implicit none
    private
    public :: foldnorm_pdf
    public :: foldnorm_logpdf
    public :: foldnorm_cdf
    public :: foldnorm_sf
    public :: foldnorm_logcdf
    public :: foldnorm_logsf
    public :: foldnorm_ppf
    public :: foldnorm_isf
contains

    pure elemental function foldnorm_pdf(x, c, loc, scale) result(y)
        !! Evaluate native foldnorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function foldnorm_pdf

    pure elemental function foldnorm_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native foldnorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function foldnorm_logpdf

    pure elemental function foldnorm_cdf(x, c, loc, scale) result(y)
        !! Evaluate native foldnorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function foldnorm_cdf

    pure elemental function foldnorm_sf(x, c, loc, scale) result(y)
        !! Evaluate native foldnorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function foldnorm_sf

    pure elemental function foldnorm_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native foldnorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function foldnorm_logcdf

    pure elemental function foldnorm_logsf(x, c, loc, scale) result(y)
        !! Evaluate native foldnorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function foldnorm_logsf

    pure elemental function foldnorm_ppf(q, c, loc, scale) result(y)
        !! Evaluate native foldnorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function foldnorm_ppf

    pure elemental function foldnorm_isf(q, c, loc, scale) result(y)
        !! Evaluate native foldnorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function foldnorm_isf
end module scifort_foldnorm_probability_bridge
