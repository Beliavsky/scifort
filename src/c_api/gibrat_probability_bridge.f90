! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gibrat_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gibrat, only : &
        native_pdf => gibrat_pdf, &
        native_logpdf => gibrat_logpdf, &
        native_cdf => gibrat_cdf, &
        native_sf => gibrat_sf, &
        native_logcdf => gibrat_logcdf, &
        native_logsf => gibrat_logsf, &
        native_ppf => gibrat_ppf, &
        native_isf => gibrat_isf
    implicit none
    private
    public :: gibrat_pdf
    public :: gibrat_logpdf
    public :: gibrat_cdf
    public :: gibrat_sf
    public :: gibrat_logcdf
    public :: gibrat_logsf
    public :: gibrat_ppf
    public :: gibrat_isf
contains

    pure elemental function gibrat_pdf(x, loc, scale) result(y)
        !! Evaluate native gibrat pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function gibrat_pdf

    pure elemental function gibrat_logpdf(x, loc, scale) result(y)
        !! Evaluate native gibrat logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function gibrat_logpdf

    pure elemental function gibrat_cdf(x, loc, scale) result(y)
        !! Evaluate native gibrat cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function gibrat_cdf

    pure elemental function gibrat_sf(x, loc, scale) result(y)
        !! Evaluate native gibrat sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function gibrat_sf

    pure elemental function gibrat_logcdf(x, loc, scale) result(y)
        !! Evaluate native gibrat logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function gibrat_logcdf

    pure elemental function gibrat_logsf(x, loc, scale) result(y)
        !! Evaluate native gibrat logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function gibrat_logsf

    pure elemental function gibrat_ppf(q, loc, scale) result(y)
        !! Evaluate native gibrat ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function gibrat_ppf

    pure elemental function gibrat_isf(q, loc, scale) result(y)
        !! Evaluate native gibrat isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function gibrat_isf
end module scifort_gibrat_probability_bridge
