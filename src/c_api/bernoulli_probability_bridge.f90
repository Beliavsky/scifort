! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_bernoulli_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_bernoulli, only : &
        native_pmf => bernoulli_pmf, &
        native_logpmf => bernoulli_logpmf, &
        native_cdf => bernoulli_cdf, &
        native_sf => bernoulli_sf, &
        native_logcdf => bernoulli_logcdf, &
        native_logsf => bernoulli_logsf, &
        native_ppf => bernoulli_ppf, &
        native_isf => bernoulli_isf
    implicit none
    private
    public :: bernoulli_pmf
    public :: bernoulli_logpmf
    public :: bernoulli_cdf
    public :: bernoulli_sf
    public :: bernoulli_logcdf
    public :: bernoulli_logsf
    public :: bernoulli_ppf
    public :: bernoulli_isf
contains

    pure elemental function bernoulli_pmf(k, p, loc) result(y)
        !! Evaluate native bernoulli pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! success count; non-integer values have probability zero
        real(dp), intent(in) :: p !! probability of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_pmf(k, p, loc)
    end function bernoulli_pmf

    pure elemental function bernoulli_logpmf(k, p, loc) result(y)
        !! Evaluate native bernoulli logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! success count; non-integer values have probability zero
        real(dp), intent(in) :: p !! probability of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logpmf(k, p, loc)
    end function bernoulli_logpmf

    pure elemental function bernoulli_cdf(k, p, loc) result(y)
        !! Evaluate native bernoulli cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); the floor is used
        real(dp), intent(in) :: p !! probability of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_cdf(k, p, loc)
    end function bernoulli_cdf

    pure elemental function bernoulli_sf(k, p, loc) result(y)
        !! Evaluate native bernoulli sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); the floor is used
        real(dp), intent(in) :: p !! probability of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_sf(k, p, loc)
    end function bernoulli_sf

    pure elemental function bernoulli_logcdf(k, p, loc) result(y)
        !! Evaluate native bernoulli logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); the floor is used
        real(dp), intent(in) :: p !! probability of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logcdf(k, p, loc)
    end function bernoulli_logcdf

    pure elemental function bernoulli_logsf(k, p, loc) result(y)
        !! Evaluate native bernoulli logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); the floor is used
        real(dp), intent(in) :: p !! probability of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logsf(k, p, loc)
    end function bernoulli_logsf

    pure elemental function bernoulli_ppf(q, p, loc) result(y)
        !! Evaluate native bernoulli ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0, 1]
        real(dp), intent(in) :: p !! q of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_ppf(q, p, loc)
    end function bernoulli_ppf

    pure elemental function bernoulli_isf(q, p, loc) result(y)
        !! Evaluate native bernoulli isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0, 1]
        real(dp), intent(in) :: p !! q of success in [0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_isf(q, p, loc)
    end function bernoulli_isf
end module scifort_bernoulli_probability_bridge
