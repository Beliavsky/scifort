! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_betabinom_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_betabinom, only : &
        native_pmf => betabinom_pmf, &
        native_logpmf => betabinom_logpmf, &
        native_cdf => betabinom_cdf, &
        native_sf => betabinom_sf, &
        native_logcdf => betabinom_logcdf, &
        native_logsf => betabinom_logsf, &
        native_ppf => betabinom_ppf, &
        native_isf => betabinom_isf
    implicit none
    private
    public :: betabinom_pmf
    public :: betabinom_logpmf
    public :: betabinom_cdf
    public :: betabinom_sf
    public :: betabinom_logcdf
    public :: betabinom_logsf
    public :: betabinom_ppf
    public :: betabinom_isf
contains

    pure elemental function betabinom_pmf(k, n, a, b, loc) result(y)
        !! Evaluate native betabinom pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, n, a, b, loc)
    end function betabinom_pmf

    pure elemental function betabinom_logpmf(k, n, a, b, loc) result(y)
        !! Evaluate native betabinom logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, n, a, b, loc)
    end function betabinom_logpmf

    pure elemental function betabinom_cdf(k, n, a, b, loc) result(y)
        !! Evaluate native betabinom cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); shifted floor is used
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, n, a, b, loc)
    end function betabinom_cdf

    pure elemental function betabinom_sf(k, n, a, b, loc) result(y)
        !! Evaluate native betabinom sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); shifted floor is used
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, n, a, b, loc)
    end function betabinom_sf

    pure elemental function betabinom_logcdf(k, n, a, b, loc) result(y)
        !! Evaluate native betabinom logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, n, a, b, loc)
    end function betabinom_logcdf

    pure elemental function betabinom_logsf(k, n, a, b, loc) result(y)
        !! Evaluate native betabinom logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, n, a, b, loc)
    end function betabinom_logsf

    pure elemental function betabinom_ppf(q, n, a, b, loc) result(y)
        !! Evaluate native betabinom ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, n, a, b, loc)
    end function betabinom_ppf

    pure elemental function betabinom_isf(q, n, a, b, loc) result(y)
        !! Evaluate native betabinom isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: n !! nonnegative integer number of trials
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, n, a, b, loc)
    end function betabinom_isf
end module scifort_betabinom_probability_bridge
