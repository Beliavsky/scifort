! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_fisk_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_fisk, only : &
        native_pdf => fisk_pdf, &
        native_logpdf => fisk_logpdf, &
        native_cdf => fisk_cdf, &
        native_sf => fisk_sf, &
        native_logcdf => fisk_logcdf, &
        native_logsf => fisk_logsf, &
        native_ppf => fisk_ppf, &
        native_isf => fisk_isf
    implicit none
    private
    public :: fisk_pdf
    public :: fisk_logpdf
    public :: fisk_cdf
    public :: fisk_sf
    public :: fisk_logcdf
    public :: fisk_logsf
    public :: fisk_ppf
    public :: fisk_isf
contains

    pure elemental function fisk_pdf(x, c, loc, scale) result(y)
        !! Evaluate native fisk pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, c, loc, scale)
    end function fisk_pdf

    pure elemental function fisk_logpdf(x, c, loc, scale) result(y)
        !! Evaluate native fisk logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, c, loc, scale)
    end function fisk_logpdf

    pure elemental function fisk_cdf(x, c, loc, scale) result(y)
        !! Evaluate native fisk cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, c, loc, scale)
    end function fisk_cdf

    pure elemental function fisk_sf(x, c, loc, scale) result(y)
        !! Evaluate native fisk sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, c, loc, scale)
    end function fisk_sf

    pure elemental function fisk_logcdf(x, c, loc, scale) result(y)
        !! Evaluate native fisk logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, c, loc, scale)
    end function fisk_logcdf

    pure elemental function fisk_logsf(x, c, loc, scale) result(y)
        !! Evaluate native fisk logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, c, loc, scale)
    end function fisk_logsf

    pure elemental function fisk_ppf(q, c, loc, scale) result(y)
        !! Evaluate native fisk ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, c, loc, scale)
    end function fisk_ppf

    pure elemental function fisk_isf(q, c, loc, scale) result(y)
        !! Evaluate native fisk isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: c !! positive finite shape parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, c, loc, scale)
    end function fisk_isf
end module scifort_fisk_probability_bridge
