! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_nchypergeom_wallenius_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_nchypergeom_wallenius, only : &
        native_pmf => nchypergeom_wallenius_pmf, &
        native_logpmf => nchypergeom_wallenius_logpmf, &
        native_cdf => nchypergeom_wallenius_cdf, &
        native_sf => nchypergeom_wallenius_sf, &
        native_logcdf => nchypergeom_wallenius_logcdf, &
        native_logsf => nchypergeom_wallenius_logsf, &
        native_ppf => nchypergeom_wallenius_ppf, &
        native_isf => nchypergeom_wallenius_isf
    implicit none
    private
    public :: nchypergeom_wallenius_pmf
    public :: nchypergeom_wallenius_logpmf
    public :: nchypergeom_wallenius_cdf
    public :: nchypergeom_wallenius_sf
    public :: nchypergeom_wallenius_logcdf
    public :: nchypergeom_wallenius_logsf
    public :: nchypergeom_wallenius_ppf
    public :: nchypergeom_wallenius_isf
contains

    pure elemental function nchypergeom_wallenius_pmf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! observed Type-I count
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_pmf

    pure elemental function nchypergeom_wallenius_logpmf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! observed Type-I count
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects in [0,m]
        real(dp), intent(in) :: draws !! integer sample size in [0,m]
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_logpmf

    pure elemental function nchypergeom_wallenius_cdf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_cdf

    pure elemental function nchypergeom_wallenius_sf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_sf

    pure elemental function nchypergeom_wallenius_logcdf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_logcdf

    pure elemental function nchypergeom_wallenius_logsf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_logsf

    pure elemental function nchypergeom_wallenius_ppf(q, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_ppf

    pure elemental function nchypergeom_wallenius_isf(q, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_wallenius isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, m, n, draws, odds, loc)
    end function nchypergeom_wallenius_isf
end module scifort_nchypergeom_wallenius_probability_bridge
