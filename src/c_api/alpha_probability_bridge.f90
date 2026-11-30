! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_alpha_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_alpha, only : &
        native_pdf => alpha_pdf, &
        native_logpdf => alpha_logpdf, &
        native_cdf => alpha_cdf, &
        native_sf => alpha_sf, &
        native_logcdf => alpha_logcdf, &
        native_logsf => alpha_logsf, &
        native_ppf => alpha_ppf, &
        native_isf => alpha_isf
    implicit none
    private
    public :: alpha_pdf
    public :: alpha_logpdf
    public :: alpha_cdf
    public :: alpha_sf
    public :: alpha_logcdf
    public :: alpha_logsf
    public :: alpha_ppf
    public :: alpha_isf
contains

    pure elemental function alpha_pdf(x, a, loc, scale) result(y)
        !! Evaluate native alpha pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function alpha_pdf

    pure elemental function alpha_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native alpha logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function alpha_logpdf

    pure elemental function alpha_cdf(x, a, loc, scale) result(y)
        !! Evaluate native alpha cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function alpha_cdf

    pure elemental function alpha_sf(x, a, loc, scale) result(y)
        !! Evaluate native alpha sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function alpha_sf

    pure elemental function alpha_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native alpha logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function alpha_logcdf

    pure elemental function alpha_logsf(x, a, loc, scale) result(y)
        !! Evaluate native alpha logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function alpha_logsf

    pure elemental function alpha_ppf(q, a, loc, scale) result(y)
        !! Evaluate native alpha ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function alpha_ppf

    pure elemental function alpha_isf(q, a, loc, scale) result(y)
        !! Evaluate native alpha isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: a !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function alpha_isf
end module scifort_alpha_probability_bridge
