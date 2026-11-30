! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_truncexpon_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_truncexpon, only : &
        native_pdf => truncexpon_pdf, &
        native_logpdf => truncexpon_logpdf, &
        native_cdf => truncexpon_cdf, &
        native_sf => truncexpon_sf, &
        native_logcdf => truncexpon_logcdf, &
        native_logsf => truncexpon_logsf, &
        native_ppf => truncexpon_ppf, &
        native_isf => truncexpon_isf
    implicit none
    private
    public :: truncexpon_pdf
    public :: truncexpon_logpdf
    public :: truncexpon_cdf
    public :: truncexpon_sf
    public :: truncexpon_logcdf
    public :: truncexpon_logsf
    public :: truncexpon_ppf
    public :: truncexpon_isf
contains

    pure elemental function truncexpon_pdf(x, b, loc, scale) result(y)
        !! Evaluate native truncexpon pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, b, loc, scale)
    end function truncexpon_pdf

    pure elemental function truncexpon_logpdf(x, b, loc, scale) result(y)
        !! Evaluate native truncexpon logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, b, loc, scale)
    end function truncexpon_logpdf

    pure elemental function truncexpon_cdf(x, b, loc, scale) result(y)
        !! Evaluate native truncexpon cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, b, loc, scale)
    end function truncexpon_cdf

    pure elemental function truncexpon_sf(x, b, loc, scale) result(y)
        !! Evaluate native truncexpon sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, b, loc, scale)
    end function truncexpon_sf

    pure elemental function truncexpon_logcdf(x, b, loc, scale) result(y)
        !! Evaluate native truncexpon logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, b, loc, scale)
    end function truncexpon_logcdf

    pure elemental function truncexpon_logsf(x, b, loc, scale) result(y)
        !! Evaluate native truncexpon logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, b, loc, scale)
    end function truncexpon_logsf

    pure elemental function truncexpon_ppf(q, b, loc, scale) result(y)
        !! Evaluate native truncexpon ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, b, loc, scale)
    end function truncexpon_ppf

    pure elemental function truncexpon_isf(q, b, loc, scale) result(y)
        !! Evaluate native truncexpon isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: b !! positive finite standardized upper endpoint
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, b, loc, scale)
    end function truncexpon_isf
end module scifort_truncexpon_probability_bridge
