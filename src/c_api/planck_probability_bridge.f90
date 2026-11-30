! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_planck_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_planck, only : &
        native_pmf => planck_pmf, &
        native_logpmf => planck_logpmf, &
        native_cdf => planck_cdf, &
        native_sf => planck_sf, &
        native_logcdf => planck_logcdf, &
        native_logsf => planck_logsf, &
        native_ppf => planck_ppf, &
        native_isf => planck_isf
    implicit none
    private
    public :: planck_pmf
    public :: planck_logpmf
    public :: planck_cdf
    public :: planck_sf
    public :: planck_logcdf
    public :: planck_logsf
    public :: planck_ppf
    public :: planck_isf
contains

    pure elemental function planck_pmf(k, lambda_, loc) result(y)
        !! Evaluate native planck pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, lambda_, loc)
    end function planck_pmf

    pure elemental function planck_logpmf(k, lambda_, loc) result(y)
        !! Evaluate native planck logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice point; non-lattice values have log-mass -Inf
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, lambda_, loc)
    end function planck_logpmf

    pure elemental function planck_cdf(k, lambda_, loc) result(y)
        !! Evaluate native planck cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, lambda_, loc)
    end function planck_cdf

    pure elemental function planck_sf(k, lambda_, loc) result(y)
        !! Evaluate native planck sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, lambda_, loc)
    end function planck_sf

    pure elemental function planck_logcdf(k, lambda_, loc) result(y)
        !! Evaluate native planck logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); shifted floor is used
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, lambda_, loc)
    end function planck_logcdf

    pure elemental function planck_logsf(k, lambda_, loc) result(y)
        !! Evaluate native planck logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); shifted floor is used
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, lambda_, loc)
    end function planck_logsf

    pure elemental function planck_ppf(q, lambda_, loc) result(y)
        !! Evaluate native planck ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, lambda_, loc)
    end function planck_ppf

    pure elemental function planck_isf(q, lambda_, loc) result(y)
        !! Evaluate native planck isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, lambda_, loc)
    end function planck_isf
end module scifort_planck_probability_bridge
