! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_erlang_probability_bridge
    !! Scalar adapters for generated uniform and broadcast probability interfaces.
    use scifort_kinds, only : dp
    use scifort_erlang, only : &
        native_pdf => erlang_pdf, &
        native_logpdf => erlang_logpdf, &
        native_cdf => erlang_cdf, &
        native_sf => erlang_sf, &
        native_logcdf => erlang_logcdf, &
        native_logsf => erlang_logsf, &
        native_ppf => erlang_ppf, &
        native_isf => erlang_isf
    implicit none
    private
    public :: erlang_pdf
    public :: erlang_logpdf
    public :: erlang_cdf
    public :: erlang_sf
    public :: erlang_logcdf
    public :: erlang_logsf
    public :: erlang_ppf
    public :: erlang_isf
contains

    pure elemental function erlang_pdf(x, a, loc, scale) result(y)
        !! Evaluate native erlang pdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the density is evaluated
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_pdf(x, a, loc, scale)
    end function erlang_pdf

    pure elemental function erlang_logpdf(x, a, loc, scale) result(y)
        !! Evaluate native erlang logpdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point at which the log density is evaluated
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logpdf(x, a, loc, scale)
    end function erlang_logpdf

    pure elemental function erlang_cdf(x, a, loc, scale) result(y)
        !! Evaluate native erlang cdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the lower-tail probability P(X <= x)
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_cdf(x, a, loc, scale)
    end function erlang_cdf

    pure elemental function erlang_sf(x, a, loc, scale) result(y)
        !! Evaluate native erlang sf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of the upper-tail probability P(X > x)
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_sf(x, a, loc, scale)
    end function erlang_sf

    pure elemental function erlang_logcdf(x, a, loc, scale) result(y)
        !! Evaluate native erlang logcdf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X <= x))
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logcdf(x, a, loc, scale)
    end function erlang_logcdf

    pure elemental function erlang_logsf(x, a, loc, scale) result(y)
        !! Evaluate native erlang logsf; preserve its numerical contract.
        real(dp), intent(in) :: x !! point x of log(P(X > x))
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_logsf(x, a, loc, scale)
    end function erlang_logsf

    pure elemental function erlang_ppf(q, a, loc, scale) result(y)
        !! Evaluate native erlang ppf; preserve its numerical contract.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_ppf(q, a, loc, scale)
    end function erlang_ppf

    pure elemental function erlang_isf(q, a, loc, scale) result(y)
        !! Evaluate native erlang isf; preserve its numerical contract.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: a !! positive shape; conventionally integer-valued
        real(dp), intent(in) :: loc !! lower support endpoint
        real(dp), intent(in) :: scale !! positive scale parameter
        real(dp) :: y

        y = native_isf(q, a, loc, scale)
    end function erlang_isf
end module scifort_erlang_probability_bridge
