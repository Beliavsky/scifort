! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_logser_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_logser, only : &
        native_pmf => logser_pmf, &
        native_logpmf => logser_logpmf, &
        native_cdf => logser_cdf, &
        native_sf => logser_sf, &
        native_logcdf => logser_logcdf, &
        native_logsf => logser_logsf, &
        native_ppf => logser_ppf, &
        native_isf => logser_isf
    implicit none
    private
    public :: logser_pmf
    public :: logser_logpmf
    public :: logser_cdf
    public :: logser_sf
    public :: logser_logcdf
    public :: logser_logsf
    public :: logser_ppf
    public :: logser_isf
contains

    pure elemental function logser_pmf(k, p, loc) result(y)
        !! Evaluate native logser pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, p, loc)
    end function logser_pmf

    pure elemental function logser_logpmf(k, p, loc) result(y)
        !! Evaluate native logser logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point; non-lattice values have log-mass -Inf
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, p, loc)
    end function logser_logpmf

    pure elemental function logser_cdf(k, p, loc) result(y)
        !! Evaluate native logser cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); shifted floor is used
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, p, loc)
    end function logser_cdf

    pure elemental function logser_sf(k, p, loc) result(y)
        !! Evaluate native logser sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); shifted floor is used
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, p, loc)
    end function logser_sf

    pure elemental function logser_logcdf(k, p, loc) result(y)
        !! Evaluate native logser logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, p, loc)
    end function logser_logcdf

    pure elemental function logser_logsf(k, p, loc) result(y)
        !! Evaluate native logser logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: p !! probability parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, p, loc)
    end function logser_logsf

    pure elemental function logser_ppf(q, p, loc) result(y)
        !! Evaluate native logser ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: p !! q parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, p, loc)
    end function logser_ppf

    pure elemental function logser_isf(q, p, loc) result(y)
        !! Evaluate native logser isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: p !! q parameter strictly between 0 and 1
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, p, loc)
    end function logser_isf
end module scifort_logser_probability_bridge
