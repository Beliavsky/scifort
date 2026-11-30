! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_foldcauchy_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_foldcauchy, only : &
        native_pdf => foldcauchy_pdf, &
        native_logpdf => foldcauchy_logpdf, &
        native_cdf => foldcauchy_cdf, &
        native_sf => foldcauchy_sf, &
        native_logcdf => foldcauchy_logcdf, &
        native_logsf => foldcauchy_logsf, &
        native_ppf => foldcauchy_ppf, &
        native_isf => foldcauchy_isf
    implicit none
    private
    public :: foldcauchy_pdf
    public :: foldcauchy_logpdf
    public :: foldcauchy_cdf
    public :: foldcauchy_sf
    public :: foldcauchy_logcdf
    public :: foldcauchy_logsf
    public :: foldcauchy_ppf
    public :: foldcauchy_isf
contains

    pure elemental function foldcauchy_pdf(x, c, loc, scale) result(y)
        !! Evaluate native foldcauchy pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function foldcauchy_pdf

    pure elemental function foldcauchy_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native foldcauchy logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function foldcauchy_logpdf

    pure elemental function foldcauchy_cdf(x, c, loc, scale) result(y)
        !! Evaluate native foldcauchy cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function foldcauchy_cdf

    pure elemental function foldcauchy_sf(x, c, loc, scale) result(y)
        !! Evaluate native foldcauchy sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function foldcauchy_sf

    pure elemental function foldcauchy_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native foldcauchy logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function foldcauchy_logcdf

    pure elemental function foldcauchy_logsf(x, c, loc, scale) result(y)
        !! Evaluate native foldcauchy logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function foldcauchy_logsf

    pure elemental function foldcauchy_ppf(q, c, loc, scale) result(y)
        !! Evaluate native foldcauchy ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function foldcauchy_ppf

    pure elemental function foldcauchy_isf(q, c, loc, scale) result(y)
        !! Evaluate native foldcauchy isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function foldcauchy_isf
end module scifort_foldcauchy_probability_bridge
