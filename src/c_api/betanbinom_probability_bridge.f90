! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_betanbinom_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_betanbinom, only : &
        native_pmf => betanbinom_pmf, &
        native_logpmf => betanbinom_logpmf, &
        native_cdf => betanbinom_cdf, &
        native_sf => betanbinom_sf, &
        native_logcdf => betanbinom_logcdf, &
        native_logsf => betanbinom_logsf, &
        native_ppf => betanbinom_ppf, &
        native_isf => betanbinom_isf
    implicit none
    private
    public :: betanbinom_pmf
    public :: betanbinom_logpmf
    public :: betanbinom_cdf
    public :: betanbinom_sf
    public :: betanbinom_logcdf
    public :: betanbinom_logsf
    public :: betanbinom_ppf
    public :: betanbinom_isf
contains

    pure elemental function betanbinom_pmf(k, n, a, b, loc) result(y)
        !! Evaluate native betanbinom pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, n, a, b, loc)
    end function betanbinom_pmf

    pure elemental function betanbinom_logpmf(k, n, a, b, loc) result(y)
        !! Evaluate native betanbinom logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, n, a, b, loc)
    end function betanbinom_logpmf

    pure elemental function betanbinom_cdf(k, n, a, b, loc) result(y)
        !! Evaluate native betanbinom cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, n, a, b, loc)
    end function betanbinom_cdf

    pure elemental function betanbinom_sf(k, n, a, b, loc) result(y)
        !! Evaluate native betanbinom sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, n, a, b, loc)
    end function betanbinom_sf

    pure elemental function betanbinom_logcdf(k, n, a, b, loc) result(y)
        !! Evaluate native betanbinom logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); shifted floor is used
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, n, a, b, loc)
    end function betanbinom_logcdf

    pure elemental function betanbinom_logsf(k, n, a, b, loc) result(y)
        !! Evaluate native betanbinom logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); shifted floor is used
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, n, a, b, loc)
    end function betanbinom_logsf

    pure elemental function betanbinom_ppf(q, n, a, b, loc) result(y)
        !! Evaluate native betanbinom ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, n, a, b, loc)
    end function betanbinom_ppf

    pure elemental function betanbinom_isf(q, n, a, b, loc) result(y)
        !! Evaluate native betanbinom isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: n !! positive integer success count
        real(dp), intent(in) :: a !! positive first beta shape
        real(dp), intent(in) :: b !! positive second beta shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, n, a, b, loc)
    end function betanbinom_isf
end module scifort_betanbinom_probability_bridge
