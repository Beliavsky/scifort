! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_nchypergeom_fisher_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_nchypergeom_fisher, only : &
        native_pmf => nchypergeom_fisher_pmf, &
        native_logpmf => nchypergeom_fisher_logpmf, &
        native_cdf => nchypergeom_fisher_cdf, &
        native_sf => nchypergeom_fisher_sf, &
        native_logcdf => nchypergeom_fisher_logcdf, &
        native_logsf => nchypergeom_fisher_logsf, &
        native_ppf => nchypergeom_fisher_ppf, &
        native_isf => nchypergeom_fisher_isf
    implicit none
    private
    public :: nchypergeom_fisher_pmf
    public :: nchypergeom_fisher_logpmf
    public :: nchypergeom_fisher_cdf
    public :: nchypergeom_fisher_sf
    public :: nchypergeom_fisher_logcdf
    public :: nchypergeom_fisher_logsf
    public :: nchypergeom_fisher_ppf
    public :: nchypergeom_fisher_isf
contains

    pure elemental function nchypergeom_fisher_pmf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! observed Type-I count
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, m, n, draws, odds, loc)
    end function nchypergeom_fisher_pmf

    pure elemental function nchypergeom_fisher_logpmf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! observed Type-I count
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects in [0,m]
        real(dp), intent(in) :: draws !! integer sample size in [0,m]
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, m, n, draws, odds, loc)
    end function nchypergeom_fisher_logpmf

    pure elemental function nchypergeom_fisher_cdf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, m, n, draws, odds, loc)
    end function nchypergeom_fisher_cdf

    pure elemental function nchypergeom_fisher_sf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, m, n, draws, odds, loc)
    end function nchypergeom_fisher_sf

    pure elemental function nchypergeom_fisher_logcdf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, m, n, draws, odds, loc)
    end function nchypergeom_fisher_logcdf

    pure elemental function nchypergeom_fisher_logsf(k, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, m, n, draws, odds, loc)
    end function nchypergeom_fisher_logsf

    pure elemental function nchypergeom_fisher_ppf(q, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, m, n, draws, odds, loc)
    end function nchypergeom_fisher_ppf

    pure elemental function nchypergeom_fisher_isf(q, m, n, draws, odds, loc) result(y)
        !! Evaluate native nchypergeom_fisher isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: m !! positive integer population size
        real(dp), intent(in) :: n !! integer number of Type-I objects
        real(dp), intent(in) :: draws !! integer sample size
        real(dp), intent(in) :: odds !! strictly positive Type-I odds ratio
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, m, n, draws, odds, loc)
    end function nchypergeom_fisher_isf
end module scifort_nchypergeom_fisher_probability_bridge
