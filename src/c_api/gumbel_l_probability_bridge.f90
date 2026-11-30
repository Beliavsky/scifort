! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gumbel_l_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gumbel_l, only : &
        native_pdf => gumbel_l_pdf, &
        native_logpdf => gumbel_l_logpdf, &
        native_cdf => gumbel_l_cdf, &
        native_sf => gumbel_l_sf, &
        native_logcdf => gumbel_l_logcdf, &
        native_logsf => gumbel_l_logsf, &
        native_ppf => gumbel_l_ppf, &
        native_isf => gumbel_l_isf
    implicit none
    private
    public :: gumbel_l_pdf
    public :: gumbel_l_logpdf
    public :: gumbel_l_cdf
    public :: gumbel_l_sf
    public :: gumbel_l_logcdf
    public :: gumbel_l_logsf
    public :: gumbel_l_ppf
    public :: gumbel_l_isf
contains

    pure elemental function gumbel_l_pdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_l pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function gumbel_l_pdf

    pure elemental function gumbel_l_logpdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_l logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function gumbel_l_logpdf

    pure elemental function gumbel_l_cdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_l cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function gumbel_l_cdf

    pure elemental function gumbel_l_sf(x, loc, scale) result(y)
        !! Evaluate native gumbel_l sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function gumbel_l_sf

    pure elemental function gumbel_l_logcdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_l logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function gumbel_l_logcdf

    pure elemental function gumbel_l_logsf(x, loc, scale) result(y)
        !! Evaluate native gumbel_l logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function gumbel_l_logsf

    pure elemental function gumbel_l_ppf(q, loc, scale) result(y)
        !! Evaluate native gumbel_l ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function gumbel_l_ppf

    pure elemental function gumbel_l_isf(q, loc, scale) result(y)
        !! Evaluate native gumbel_l isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function gumbel_l_isf
end module scifort_gumbel_l_probability_bridge
