! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_hypergeom_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_hypergeom, only : &
        native_pmf => hypergeom_pmf, &
        native_logpmf => hypergeom_logpmf, &
        native_cdf => hypergeom_cdf, &
        native_sf => hypergeom_sf, &
        native_logcdf => hypergeom_logcdf, &
        native_logsf => hypergeom_logsf, &
        native_ppf => hypergeom_ppf, &
        native_isf => hypergeom_isf
    implicit none
    private
    public :: hypergeom_pmf
    public :: hypergeom_logpmf
    public :: hypergeom_cdf
    public :: hypergeom_sf
    public :: hypergeom_logcdf
    public :: hypergeom_logsf
    public :: hypergeom_ppf
    public :: hypergeom_isf
contains

    pure elemental function hypergeom_pmf(k, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! observed Type-I count
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects in [0,m]
        real(dp), intent(in) :: draws !! integer sample size in [0,m]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, m, n, draws, loc)
    end function hypergeom_pmf

    pure elemental function hypergeom_logpmf(k, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! observed Type-I count
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects in [0,m]
        real(dp), intent(in) :: draws !! integer sample size in [0,m]
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, m, n, draws, loc)
    end function hypergeom_logpmf

    pure elemental function hypergeom_cdf(k, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, m, n, draws, loc)
    end function hypergeom_cdf

    pure elemental function hypergeom_sf(k, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, m, n, draws, loc)
    end function hypergeom_sf

    pure elemental function hypergeom_logcdf(k, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, m, n, draws, loc)
    end function hypergeom_logcdf

    pure elemental function hypergeom_logsf(k, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, m, n, draws, loc)
    end function hypergeom_logsf

    pure elemental function hypergeom_ppf(q, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, m, n, draws, loc)
    end function hypergeom_ppf

    pure elemental function hypergeom_isf(q, m, n, draws, loc) result(y)
        !! Evaluate native hypergeom isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, m, n, draws, loc)
    end function hypergeom_isf
end module scifort_hypergeom_probability_bridge
