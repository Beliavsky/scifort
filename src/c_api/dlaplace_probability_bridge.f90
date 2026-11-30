! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_dlaplace_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_dlaplace, only : &
        native_pmf => dlaplace_pmf, &
        native_logpmf => dlaplace_logpmf, &
        native_cdf => dlaplace_cdf, &
        native_sf => dlaplace_sf, &
        native_logcdf => dlaplace_logcdf, &
        native_logsf => dlaplace_logsf, &
        native_ppf => dlaplace_ppf, &
        native_isf => dlaplace_isf
    implicit none
    private
    public :: dlaplace_pmf
    public :: dlaplace_logpmf
    public :: dlaplace_cdf
    public :: dlaplace_sf
    public :: dlaplace_logcdf
    public :: dlaplace_logsf
    public :: dlaplace_ppf
    public :: dlaplace_isf
contains

    pure elemental function dlaplace_pmf(k, a, loc) result(y)
        !! Evaluate native dlaplace pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, a, loc)
    end function dlaplace_pmf

    pure elemental function dlaplace_logpmf(k, a, loc) result(y)
        !! Evaluate native dlaplace logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point; non-lattice values have log-mass -Inf
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, a, loc)
    end function dlaplace_logpmf

    pure elemental function dlaplace_cdf(k, a, loc) result(y)
        !! Evaluate native dlaplace cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, a, loc)
    end function dlaplace_cdf

    pure elemental function dlaplace_sf(k, a, loc) result(y)
        !! Evaluate native dlaplace sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, a, loc)
    end function dlaplace_sf

    pure elemental function dlaplace_logcdf(k, a, loc) result(y)
        !! Evaluate native dlaplace logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); shifted floor is used
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, a, loc)
    end function dlaplace_logcdf

    pure elemental function dlaplace_logsf(k, a, loc) result(y)
        !! Evaluate native dlaplace logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); shifted floor is used
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, a, loc)
    end function dlaplace_logsf

    pure elemental function dlaplace_ppf(q, a, loc) result(y)
        !! Evaluate native dlaplace ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, a, loc)
    end function dlaplace_ppf

    pure elemental function dlaplace_isf(q, a, loc) result(y)
        !! Evaluate native dlaplace isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: a !! positive concentration/rate parameter
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, a, loc)
    end function dlaplace_isf
end module scifort_dlaplace_probability_bridge
