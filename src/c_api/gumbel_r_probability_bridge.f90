! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_gumbel_r_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_gumbel_r, only : &
        native_pdf => gumbel_r_pdf, &
        native_logpdf => gumbel_r_logpdf, &
        native_cdf => gumbel_r_cdf, &
        native_sf => gumbel_r_sf, &
        native_logcdf => gumbel_r_logcdf, &
        native_logsf => gumbel_r_logsf, &
        native_ppf => gumbel_r_ppf, &
        native_isf => gumbel_r_isf
    implicit none
    private
    public :: gumbel_r_pdf
    public :: gumbel_r_logpdf
    public :: gumbel_r_cdf
    public :: gumbel_r_sf
    public :: gumbel_r_logcdf
    public :: gumbel_r_logsf
    public :: gumbel_r_ppf
    public :: gumbel_r_isf
contains

    pure elemental function gumbel_r_pdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_r pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function gumbel_r_pdf

    pure elemental function gumbel_r_logpdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_r logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function gumbel_r_logpdf

    pure elemental function gumbel_r_cdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_r cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function gumbel_r_cdf

    pure elemental function gumbel_r_sf(x, loc, scale) result(y)
        !! Evaluate native gumbel_r sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function gumbel_r_sf

    pure elemental function gumbel_r_logcdf(x, loc, scale) result(y)
        !! Evaluate native gumbel_r logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function gumbel_r_logcdf

    pure elemental function gumbel_r_logsf(x, loc, scale) result(y)
        !! Evaluate native gumbel_r logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function gumbel_r_logsf

    pure elemental function gumbel_r_ppf(q, loc, scale) result(y)
        !! Evaluate native gumbel_r ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function gumbel_r_ppf

    pure elemental function gumbel_r_isf(q, loc, scale) result(y)
        !! Evaluate native gumbel_r isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! location parameter; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function gumbel_r_isf
end module scifort_gumbel_r_probability_bridge
