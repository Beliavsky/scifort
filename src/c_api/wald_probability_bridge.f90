! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_wald_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_wald, only : &
        native_pdf => wald_pdf, &
        native_logpdf => wald_logpdf, &
        native_cdf => wald_cdf, &
        native_sf => wald_sf, &
        native_logcdf => wald_logcdf, &
        native_logsf => wald_logsf, &
        native_ppf => wald_ppf, &
        native_isf => wald_isf
    implicit none
    private
    public :: wald_pdf
    public :: wald_logpdf
    public :: wald_cdf
    public :: wald_sf
    public :: wald_logcdf
    public :: wald_logsf
    public :: wald_ppf
    public :: wald_isf
contains

    pure elemental function wald_pdf(x, loc, scale) result(y)
        !! Evaluate native wald pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function wald_pdf

    pure elemental function wald_logpdf(x, loc, scale) result(y)
        !! Evaluate native wald logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function wald_logpdf

    pure elemental function wald_cdf(x, loc, scale) result(y)
        !! Evaluate native wald cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function wald_cdf

    pure elemental function wald_sf(x, loc, scale) result(y)
        !! Evaluate native wald sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function wald_sf

    pure elemental function wald_logcdf(x, loc, scale) result(y)
        !! Evaluate native wald logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function wald_logcdf

    pure elemental function wald_logsf(x, loc, scale) result(y)
        !! Evaluate native wald logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function wald_logsf

    pure elemental function wald_ppf(q, loc, scale) result(y)
        !! Evaluate native wald ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function wald_ppf

    pure elemental function wald_isf(q, loc, scale) result(y)
        !! Evaluate native wald isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function wald_isf
end module scifort_wald_probability_bridge
