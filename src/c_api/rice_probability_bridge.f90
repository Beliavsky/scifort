! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_rice_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_rice, only : &
        native_pdf => rice_pdf, &
        native_logpdf => rice_logpdf, &
        native_cdf => rice_cdf, &
        native_sf => rice_sf, &
        native_logcdf => rice_logcdf, &
        native_logsf => rice_logsf, &
        native_ppf => rice_ppf, &
        native_isf => rice_isf
    implicit none
    private
    public :: rice_pdf
    public :: rice_logpdf
    public :: rice_cdf
    public :: rice_sf
    public :: rice_logcdf
    public :: rice_logsf
    public :: rice_ppf
    public :: rice_isf
contains

    pure elemental function rice_pdf(x, b, loc, scale) result(y)
        !! Evaluate native rice pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, b, loc, scale)
    end function rice_pdf

    pure elemental function rice_logpdf(x, b, loc, scale) result(y)
        !! Evaluate native rice logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, b, loc, scale)
    end function rice_logpdf

    pure elemental function rice_cdf(x, b, loc, scale) result(y)
        !! Evaluate native rice cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, b, loc, scale)
    end function rice_cdf

    pure elemental function rice_sf(x, b, loc, scale) result(y)
        !! Evaluate native rice sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, b, loc, scale)
    end function rice_sf

    pure elemental function rice_logcdf(x, b, loc, scale) result(y)
        !! Evaluate native rice logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, b, loc, scale)
    end function rice_logcdf

    pure elemental function rice_logsf(x, b, loc, scale) result(y)
        !! Evaluate native rice logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, b, loc, scale)
    end function rice_logsf

    pure elemental function rice_ppf(q, b, loc, scale) result(y)
        !! Evaluate native rice ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, b, loc, scale)
    end function rice_ppf

    pure elemental function rice_isf(q, b, loc, scale) result(y)
        !! Evaluate native rice isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: b !! nonnegative finite Rice shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, b, loc, scale)
    end function rice_isf
end module scifort_rice_probability_bridge
