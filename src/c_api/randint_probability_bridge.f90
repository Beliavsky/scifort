! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_randint_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_randint, only : &
        native_pmf => randint_pmf, &
        native_logpmf => randint_logpmf, &
        native_cdf => randint_cdf, &
        native_sf => randint_sf, &
        native_logcdf => randint_logcdf, &
        native_logsf => randint_logsf, &
        native_ppf => randint_ppf, &
        native_isf => randint_isf
    implicit none
    private
    public :: randint_pmf
    public :: randint_logpmf
    public :: randint_cdf
    public :: randint_sf
    public :: randint_logcdf
    public :: randint_logsf
    public :: randint_ppf
    public :: randint_isf
contains

    pure elemental function randint_pmf(k, low, high, loc) result(y)
        !! Evaluate native randint pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point; non-lattice values have mass zero
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, low, high, loc)
    end function randint_pmf

    pure elemental function randint_logpmf(k, low, high, loc) result(y)
        !! Evaluate native randint logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point; non-lattice values have log-mass -Inf
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, low, high, loc)
    end function randint_logpmf

    pure elemental function randint_cdf(k, low, high, loc) result(y)
        !! Evaluate native randint cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); shifted lattice floor is used
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, low, high, loc)
    end function randint_cdf

    pure elemental function randint_sf(k, low, high, loc) result(y)
        !! Evaluate native randint sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); shifted lattice floor is used
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, low, high, loc)
    end function randint_sf

    pure elemental function randint_logcdf(k, low, high, loc) result(y)
        !! Evaluate native randint logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, low, high, loc)
    end function randint_logcdf

    pure elemental function randint_logsf(k, low, high, loc) result(y)
        !! Evaluate native randint logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, low, high, loc)
    end function randint_logsf

    pure elemental function randint_ppf(q, low, high, loc) result(y)
        !! Evaluate native randint ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, low, high, loc)
    end function randint_ppf

    pure elemental function randint_isf(q, low, high, loc) result(y)
        !! Evaluate native randint isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: low !! integer lower shape bound, inclusive
        real(dp), intent(in) :: high !! integer upper shape bound, exclusive and > low
        real(dp), intent(in) :: loc !! real support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, low, high, loc)
    end function randint_isf
end module scifort_randint_probability_bridge
