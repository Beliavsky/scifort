! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_nhypergeom_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_nhypergeom, only : &
        native_pmf => nhypergeom_pmf, &
        native_logpmf => nhypergeom_logpmf, &
        native_cdf => nhypergeom_cdf, &
        native_sf => nhypergeom_sf, &
        native_logcdf => nhypergeom_logcdf, &
        native_logsf => nhypergeom_logsf, &
        native_ppf => nhypergeom_ppf, &
        native_isf => nhypergeom_isf
    implicit none
    private
    public :: nhypergeom_pmf
    public :: nhypergeom_logpmf
    public :: nhypergeom_cdf
    public :: nhypergeom_sf
    public :: nhypergeom_logcdf
    public :: nhypergeom_logsf
    public :: nhypergeom_ppf
    public :: nhypergeom_isf
contains

    pure elemental function nhypergeom_pmf(k, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! number of successes before the r-th failure
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, m, n, r, loc)
    end function nhypergeom_pmf

    pure elemental function nhypergeom_logpmf(k, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! number of successes before the r-th failure
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes in [0,m]
        real(dp), intent(in) :: r !! integer failures required in [0,m-n]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, m, n, r, loc)
    end function nhypergeom_logpmf

    pure elemental function nhypergeom_cdf(k, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, m, n, r, loc)
    end function nhypergeom_cdf

    pure elemental function nhypergeom_sf(k, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, m, n, r, loc)
    end function nhypergeom_sf

    pure elemental function nhypergeom_logcdf(k, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, m, n, r, loc)
    end function nhypergeom_logcdf

    pure elemental function nhypergeom_logsf(k, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, m, n, r, loc)
    end function nhypergeom_logsf

    pure elemental function nhypergeom_ppf(q, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, m, n, r, loc)
    end function nhypergeom_ppf

    pure elemental function nhypergeom_isf(q, m, n, r, loc) result(y)
        !! Evaluate native nhypergeom isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: m !! nonnegative integer population size
        real(dp), intent(in) :: n !! integer number of successes
        real(dp), intent(in) :: r !! integer failures required
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, m, n, r, loc)
    end function nhypergeom_isf
end module scifort_nhypergeom_probability_bridge
