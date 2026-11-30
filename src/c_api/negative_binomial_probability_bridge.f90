! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_negative_binomial_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_negative_binomial, only : &
        native_pmf => negative_binomial_pmf, &
        native_logpmf => negative_binomial_logpmf, &
        native_cdf => negative_binomial_cdf, &
        native_sf => negative_binomial_sf, &
        native_logcdf => negative_binomial_logcdf, &
        native_logsf => negative_binomial_logsf, &
        native_ppf => negative_binomial_ppf, &
        native_isf => negative_binomial_isf
    implicit none
    private
    public :: negative_binomial_pmf
    public :: negative_binomial_logpmf
    public :: negative_binomial_cdf
    public :: negative_binomial_sf
    public :: negative_binomial_logcdf
    public :: negative_binomial_logsf
    public :: negative_binomial_ppf
    public :: negative_binomial_isf
contains

    pure elemental function negative_binomial_pmf(k, n, p, loc) result(y)
        !! Evaluate native negative_binomial pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! failure count; non-integer values have probability zero
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_pmf(k, n, p, loc)
    end function negative_binomial_pmf

    pure elemental function negative_binomial_logpmf(k, n, p, loc) result(y)
        !! Evaluate native negative_binomial logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! failure count; non-integer values have probability zero
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logpmf(k, n, p, loc)
    end function negative_binomial_logpmf

    pure elemental function negative_binomial_cdf(k, n, p, loc) result(y)
        !! Evaluate native negative_binomial cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); the floor is used
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_cdf(k, n, p, loc)
    end function negative_binomial_cdf

    pure elemental function negative_binomial_sf(k, n, p, loc) result(y)
        !! Evaluate native negative_binomial sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); the floor is used
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_sf(k, n, p, loc)
    end function negative_binomial_sf

    pure elemental function negative_binomial_logcdf(k, n, p, loc) result(y)
        !! Evaluate native negative_binomial logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); the floor is used
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logcdf(k, n, p, loc)
    end function negative_binomial_logcdf

    pure elemental function negative_binomial_logsf(k, n, p, loc) result(y)
        !! Evaluate native negative_binomial logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); the floor is used
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logsf(k, n, p, loc)
    end function negative_binomial_logsf

    pure elemental function negative_binomial_ppf(q, n, p, loc) result(y)
        !! Evaluate native negative_binomial ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0, 1]
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success q in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_ppf(q, n, p, loc)
    end function negative_binomial_ppf

    pure elemental function negative_binomial_isf(q, n, p, loc) result(y)
        !! Evaluate native negative_binomial isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0, 1]
        real(dp), intent(in) :: n !! required successes, finite and > 0
        real(dp), intent(in) :: p !! success q in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_isf(q, n, p, loc)
    end function negative_binomial_isf
end module scifort_negative_binomial_probability_bridge
