! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_ncx2_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_ncx2, only : &
        native_pdf => ncx2_pdf, &
        native_logpdf => ncx2_logpdf, &
        native_cdf => ncx2_cdf, &
        native_sf => ncx2_sf, &
        native_logcdf => ncx2_logcdf, &
        native_logsf => ncx2_logsf, &
        native_ppf => ncx2_ppf, &
        native_isf => ncx2_isf
    implicit none
    private
    public :: ncx2_pdf
    public :: ncx2_logpdf
    public :: ncx2_cdf
    public :: ncx2_sf
    public :: ncx2_logcdf
    public :: ncx2_logsf
    public :: ncx2_ppf
    public :: ncx2_isf
contains

    pure elemental function ncx2_pdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, df, nc, loc, scale)
    end function ncx2_pdf

    pure elemental function ncx2_logpdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, df, nc, loc, scale)
    end function ncx2_logpdf

    pure elemental function ncx2_cdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, df, nc, loc, scale)
    end function ncx2_cdf

    pure elemental function ncx2_sf(x, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, df, nc, loc, scale)
    end function ncx2_sf

    pure elemental function ncx2_logcdf(x, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, df, nc, loc, scale)
    end function ncx2_logcdf

    pure elemental function ncx2_logsf(x, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, df, nc, loc, scale)
    end function ncx2_logsf

    pure elemental function ncx2_ppf(q, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, df, nc, loc, scale)
    end function ncx2_ppf

    pure elemental function ncx2_isf(q, df, nc, loc, scale) result(y)
        !! Evaluate native ncx2 isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: df !! positive degrees of freedom
        real(dp), intent(in) :: nc !! nonnegative noncentrality parameter
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, df, nc, loc, scale)
    end function ncx2_isf
end module scifort_ncx2_probability_bridge
