! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_exponnorm_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_exponnorm, only : &
        native_pdf => exponnorm_pdf, &
        native_logpdf => exponnorm_logpdf, &
        native_cdf => exponnorm_cdf, &
        native_sf => exponnorm_sf, &
        native_logcdf => exponnorm_logcdf, &
        native_logsf => exponnorm_logsf, &
        native_ppf => exponnorm_ppf, &
        native_isf => exponnorm_isf
    implicit none
    private
    public :: exponnorm_pdf
    public :: exponnorm_logpdf
    public :: exponnorm_cdf
    public :: exponnorm_sf
    public :: exponnorm_logcdf
    public :: exponnorm_logsf
    public :: exponnorm_ppf
    public :: exponnorm_isf
contains

    pure elemental function exponnorm_pdf(x, k, loc, scale) result(y)
        !! Evaluate native exponnorm pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_pdf(x, k, loc, scale)
    end function exponnorm_pdf

    pure elemental function exponnorm_logpdf(x, k, loc, scale) result(y)
        !! Evaluate native exponnorm logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_logpdf(x, k, loc, scale)
    end function exponnorm_logpdf

    pure elemental function exponnorm_cdf(x, k, loc, scale) result(y)
        !! Evaluate native exponnorm cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_cdf(x, k, loc, scale)
    end function exponnorm_cdf

    pure elemental function exponnorm_sf(x, k, loc, scale) result(y)
        !! Evaluate native exponnorm sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_sf(x, k, loc, scale)
    end function exponnorm_sf

    pure elemental function exponnorm_logcdf(x, k, loc, scale) result(y)
        !! Evaluate native exponnorm logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_logcdf(x, k, loc, scale)
    end function exponnorm_logcdf

    pure elemental function exponnorm_logsf(x, k, loc, scale) result(y)
        !! Evaluate native exponnorm logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_logsf(x, k, loc, scale)
    end function exponnorm_logsf

    pure elemental function exponnorm_ppf(q, k, loc, scale) result(y)
        !! Evaluate native exponnorm ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_ppf(q, k, loc, scale)
    end function exponnorm_ppf

    pure elemental function exponnorm_isf(q, k, loc, scale) result(y)
        !! Evaluate native exponnorm isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: k !! positive finite exponential-to-normal scale ratio
        real(dp), intent(in) :: loc !! normal-component location
        real(dp), intent(in) :: scale !! normal-component scale
        real(dp) :: y

        y = native_isf(q, k, loc, scale)
    end function exponnorm_isf
end module scifort_exponnorm_probability_bridge
