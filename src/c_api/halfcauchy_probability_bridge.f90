! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_halfcauchy_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_halfcauchy, only : &
        native_pdf => halfcauchy_pdf, &
        native_logpdf => halfcauchy_logpdf, &
        native_cdf => halfcauchy_cdf, &
        native_sf => halfcauchy_sf, &
        native_logcdf => halfcauchy_logcdf, &
        native_logsf => halfcauchy_logsf, &
        native_ppf => halfcauchy_ppf, &
        native_isf => halfcauchy_isf
    implicit none
    private
    public :: halfcauchy_pdf
    public :: halfcauchy_logpdf
    public :: halfcauchy_cdf
    public :: halfcauchy_sf
    public :: halfcauchy_logcdf
    public :: halfcauchy_logsf
    public :: halfcauchy_ppf
    public :: halfcauchy_isf
contains

    pure elemental function halfcauchy_pdf(x, loc, scale) result(y)
        !! Evaluate native halfcauchy pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_pdf(x, loc, scale)
    end function halfcauchy_pdf

    pure elemental function halfcauchy_logpdf(x, loc, scale) result(y)
        !! Evaluate native halfcauchy logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logpdf(x, loc, scale)
    end function halfcauchy_logpdf

    pure elemental function halfcauchy_cdf(x, loc, scale) result(y)
        !! Evaluate native halfcauchy cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_cdf(x, loc, scale)
    end function halfcauchy_cdf

    pure elemental function halfcauchy_sf(x, loc, scale) result(y)
        !! Evaluate native halfcauchy sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_sf(x, loc, scale)
    end function halfcauchy_sf

    pure elemental function halfcauchy_logcdf(x, loc, scale) result(y)
        !! Evaluate native halfcauchy logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logcdf(x, loc, scale)
    end function halfcauchy_logcdf

    pure elemental function halfcauchy_logsf(x, loc, scale) result(y)
        !! Evaluate native halfcauchy logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_logsf(x, loc, scale)
    end function halfcauchy_logsf

    pure elemental function halfcauchy_ppf(q, loc, scale) result(y)
        !! Evaluate native halfcauchy ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_ppf(q, loc, scale)
    end function halfcauchy_ppf

    pure elemental function halfcauchy_isf(q, loc, scale) result(y)
        !! Evaluate native halfcauchy isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: loc !! lower support endpoint; required at this boundary
        real(dp), intent(in) :: scale !! positive scale parameter; required at this boundary
        real(dp) :: y

        y = native_isf(q, loc, scale)
    end function halfcauchy_isf
end module scifort_halfcauchy_probability_bridge
