! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_genhyperbolic_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_genhyperbolic, only : &
        native_pdf => genhyperbolic_pdf, &
        native_logpdf => genhyperbolic_logpdf, &
        native_cdf => genhyperbolic_cdf, &
        native_sf => genhyperbolic_sf, &
        native_logcdf => genhyperbolic_logcdf, &
        native_logsf => genhyperbolic_logsf, &
        native_ppf => genhyperbolic_ppf, &
        native_isf => genhyperbolic_isf
    implicit none
    private
    public :: genhyperbolic_pdf
    public :: genhyperbolic_logpdf
    public :: genhyperbolic_cdf
    public :: genhyperbolic_sf
    public :: genhyperbolic_logcdf
    public :: genhyperbolic_logsf
    public :: genhyperbolic_ppf
    public :: genhyperbolic_isf
contains

    pure elemental function genhyperbolic_pdf(x, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, p, a, b, loc, scale)
    end function genhyperbolic_pdf

    pure elemental function genhyperbolic_logpdf(x, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, p, a, b, loc, scale)
    end function genhyperbolic_logpdf

    pure elemental function genhyperbolic_cdf(x, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, p, a, b, loc, scale)
    end function genhyperbolic_cdf

    pure elemental function genhyperbolic_sf(x, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, p, a, b, loc, scale)
    end function genhyperbolic_sf

    pure elemental function genhyperbolic_logcdf(x, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, p, a, b, loc, scale)
    end function genhyperbolic_logcdf

    pure elemental function genhyperbolic_logsf(x, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, p, a, b, loc, scale)
    end function genhyperbolic_logsf

    pure elemental function genhyperbolic_ppf(q, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, p, a, b, loc, scale)
    end function genhyperbolic_ppf

    pure elemental function genhyperbolic_isf(q, p, a, b, loc, scale) result(y)
        !! Evaluate native genhyperbolic isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: p !! real tail shape parameter
        real(dp), intent(in) :: a !! positive shape parameter
        real(dp), intent(in) :: b !! skew shape constrained by a and p
        real(dp), intent(in) :: loc !! location parameter
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, p, a, b, loc, scale)
    end function genhyperbolic_isf
end module scifort_genhyperbolic_probability_bridge
