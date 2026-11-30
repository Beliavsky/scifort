! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_binomial_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_binomial, only : &
        native_pmf => binomial_pmf, &
        native_logpmf => binomial_logpmf, &
        native_cdf => binomial_cdf, &
        native_sf => binomial_sf, &
        native_logcdf => binomial_logcdf, &
        native_logsf => binomial_logsf, &
        native_ppf => binomial_ppf, &
        native_isf => binomial_isf
    implicit none
    private
    public :: binomial_pmf
    public :: binomial_logpmf
    public :: binomial_cdf
    public :: binomial_sf
    public :: binomial_logcdf
    public :: binomial_logsf
    public :: binomial_ppf
    public :: binomial_isf
contains

    pure elemental function binomial_pmf(k, n, p, loc) result(y)
        !! Evaluate native binomial pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! number of successes; non-integer values have probability zero
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_pmf(k, n, p, loc)
    end function binomial_pmf

    pure elemental function binomial_logpmf(k, n, p, loc) result(y)
        !! Evaluate native binomial logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! number of successes; non-integer values have probability zero
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_logpmf(k, n, p, loc)
    end function binomial_logpmf

    pure elemental function binomial_cdf(k, n, p, loc) result(y)
        !! Evaluate native binomial cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); the floor is used
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_cdf(k, n, p, loc)
    end function binomial_cdf

    pure elemental function binomial_sf(k, n, p, loc) result(y)
        !! Evaluate native binomial sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); the floor is used
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_sf(k, n, p, loc)
    end function binomial_sf

    pure elemental function binomial_logcdf(k, n, p, loc) result(y)
        !! Evaluate native binomial logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); the floor is used
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_logcdf(k, n, p, loc)
    end function binomial_logcdf

    pure elemental function binomial_logsf(k, n, p, loc) result(y)
        !! Evaluate native binomial logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); the floor is used
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success probability in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_logsf(k, n, p, loc)
    end function binomial_logsf

    pure elemental function binomial_ppf(q, n, p, loc) result(y)
        !! Evaluate native binomial ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0, 1]
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success q in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_ppf(q, n, p, loc)
    end function binomial_ppf

    pure elemental function binomial_isf(q, n, p, loc) result(y)
        !! Evaluate native binomial isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0, 1]
        real(dp), intent(in) :: n !! number of trials, a nonnegative integer
        real(dp), intent(in) :: p !! success q in [0, 1]
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_isf(q, n, p, loc)
    end function binomial_isf
end module scifort_binomial_probability_bridge
