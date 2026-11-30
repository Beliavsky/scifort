! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_rdist_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_rdist, only : &
        native_pdf => rdist_pdf, &
        native_logpdf => rdist_logpdf, &
        native_cdf => rdist_cdf, &
        native_sf => rdist_sf, &
        native_logcdf => rdist_logcdf, &
        native_logsf => rdist_logsf, &
        native_ppf => rdist_ppf, &
        native_isf => rdist_isf
    implicit none
    private
    public :: rdist_pdf
    public :: rdist_logpdf
    public :: rdist_cdf
    public :: rdist_sf
    public :: rdist_logcdf
    public :: rdist_logsf
    public :: rdist_ppf
    public :: rdist_isf
contains

    pure elemental function rdist_pdf(x, c, loc, scale) result(y)
        !! Evaluate native rdist pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function rdist_pdf

    pure elemental function rdist_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native rdist logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function rdist_logpdf

    pure elemental function rdist_cdf(x, c, loc, scale) result(y)
        !! Evaluate native rdist cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function rdist_cdf

    pure elemental function rdist_sf(x, c, loc, scale) result(y)
        !! Evaluate native rdist sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function rdist_sf

    pure elemental function rdist_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native rdist logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function rdist_logcdf

    pure elemental function rdist_logsf(x, c, loc, scale) result(y)
        !! Evaluate native rdist logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function rdist_logsf

    pure elemental function rdist_ppf(q, c, loc, scale) result(y)
        !! Evaluate native rdist ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function rdist_ppf

    pure elemental function rdist_isf(q, c, loc, scale) result(y)
        !! Evaluate native rdist isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! center of support
        real(dp), intent(in) :: scale !! positive half-width
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function rdist_isf
end module scifort_rdist_probability_bridge
