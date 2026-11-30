! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_studentized_range_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_studentized_range, only : &
        native_pdf => studentized_range_pdf, &
        native_logpdf => studentized_range_logpdf, &
        native_cdf => studentized_range_cdf, &
        native_sf => studentized_range_sf, &
        native_logcdf => studentized_range_logcdf, &
        native_logsf => studentized_range_logsf, &
        native_ppf => studentized_range_ppf, &
        native_isf => studentized_range_isf
    implicit none
    private
    public :: studentized_range_pdf
    public :: studentized_range_logpdf
    public :: studentized_range_cdf
    public :: studentized_range_sf
    public :: studentized_range_logcdf
    public :: studentized_range_logsf
    public :: studentized_range_ppf
    public :: studentized_range_isf
contains

    pure elemental function studentized_range_pdf(x, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, k, df, loc, scale)
    end function studentized_range_pdf

    pure elemental function studentized_range_logpdf(x, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, k, df, loc, scale)
    end function studentized_range_logpdf

    pure elemental function studentized_range_cdf(x, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of lower-tail probability P(X <= x)
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, k, df, loc, scale)
    end function studentized_range_cdf

    pure elemental function studentized_range_sf(x, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of upper-tail probability P(X > x)
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, k, df, loc, scale)
    end function studentized_range_sf

    pure elemental function studentized_range_logcdf(x, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, k, df, loc, scale)
    end function studentized_range_logcdf

    pure elemental function studentized_range_logsf(x, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, k, df, loc, scale)
    end function studentized_range_logsf

    pure elemental function studentized_range_ppf(q, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, k, df, loc, scale)
    end function studentized_range_ppf

    pure elemental function studentized_range_isf(q, k, df, loc, scale) result(y)
        !! Evaluate native studentized_range isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: k !! number-of-means shape parameter, > 1
        real(dp), intent(in) :: df !! degrees of freedom, > 0
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, k, df, loc, scale)
    end function studentized_range_isf
end module scifort_studentized_range_probability_bridge
