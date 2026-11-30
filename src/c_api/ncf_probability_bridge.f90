! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_ncf_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_ncf, only : &
        native_pdf => ncf_pdf, &
        native_logpdf => ncf_logpdf, &
        native_cdf => ncf_cdf, &
        native_sf => ncf_sf, &
        native_logcdf => ncf_logcdf, &
        native_logsf => ncf_logsf, &
        native_ppf => ncf_ppf, &
        native_isf => ncf_isf
    implicit none
    private
    public :: ncf_pdf
    public :: ncf_logpdf
    public :: ncf_cdf
    public :: ncf_sf
    public :: ncf_logcdf
    public :: ncf_logsf
    public :: ncf_ppf
    public :: ncf_isf
contains

    pure elemental function ncf_pdf(x, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, dfn, dfd, nc, loc, scale)
    end function ncf_pdf

    pure elemental function ncf_logpdf(x, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, dfn, dfd, nc, loc, scale)
    end function ncf_logpdf

    pure elemental function ncf_cdf(x, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, dfn, dfd, nc, loc, scale)
    end function ncf_cdf

    pure elemental function ncf_sf(x, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, dfn, dfd, nc, loc, scale)
    end function ncf_sf

    pure elemental function ncf_logcdf(x, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, dfn, dfd, nc, loc, scale)
    end function ncf_logcdf

    pure elemental function ncf_logsf(x, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, dfn, dfd, nc, loc, scale)
    end function ncf_logsf

    pure elemental function ncf_ppf(q, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, dfn, dfd, nc, loc, scale)
    end function ncf_ppf

    pure elemental function ncf_isf(q, dfn, dfd, nc, loc, scale) result(y)
        !! Evaluate native ncf isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: dfn !! positive numerator degrees of freedom
        real(dp), intent(in) :: dfd !! positive denominator degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, dfn, dfd, nc, loc, scale)
    end function ncf_isf
end module scifort_ncf_probability_bridge
