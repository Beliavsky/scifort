! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_zipf_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_zipf, only : &
        native_pmf => zipf_pmf, &
        native_logpmf => zipf_logpmf, &
        native_cdf => zipf_cdf, &
        native_sf => zipf_sf, &
        native_logcdf => zipf_logcdf, &
        native_logsf => zipf_logsf, &
        native_ppf => zipf_ppf, &
        native_isf => zipf_isf
    implicit none
    private
    public :: zipf_pmf
    public :: zipf_logpmf
    public :: zipf_cdf
    public :: zipf_sf
    public :: zipf_logcdf
    public :: zipf_logsf
    public :: zipf_ppf
    public :: zipf_isf
contains

    pure elemental function zipf_pmf(k, a, loc) result(y)
        !! Evaluate native zipf pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, a, loc)
    end function zipf_pmf

    pure elemental function zipf_logpmf(k, a, loc) result(y)
        !! Evaluate native zipf logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, a, loc)
    end function zipf_logpmf

    pure elemental function zipf_cdf(k, a, loc) result(y)
        !! Evaluate native zipf cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, a, loc)
    end function zipf_cdf

    pure elemental function zipf_sf(k, a, loc) result(y)
        !! Evaluate native zipf sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, a, loc)
    end function zipf_sf

    pure elemental function zipf_logcdf(k, a, loc) result(y)
        !! Evaluate native zipf logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); shifted floor is used
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, a, loc)
    end function zipf_logcdf

    pure elemental function zipf_logsf(k, a, loc) result(y)
        !! Evaluate native zipf logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); shifted floor is used
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, a, loc)
    end function zipf_logsf

    pure elemental function zipf_ppf(q, a, loc) result(y)
        !! Evaluate native zipf ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, a, loc)
    end function zipf_ppf

    pure elemental function zipf_isf(q, a, loc) result(y)
        !! Evaluate native zipf isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: a !! power exponent, strictly greater than one
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, a, loc)
    end function zipf_isf
end module scifort_zipf_probability_bridge
