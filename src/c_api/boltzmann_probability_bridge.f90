! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_boltzmann_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_boltzmann, only : &
        native_pmf => boltzmann_pmf, &
        native_logpmf => boltzmann_logpmf, &
        native_cdf => boltzmann_cdf, &
        native_sf => boltzmann_sf, &
        native_logcdf => boltzmann_logcdf, &
        native_logsf => boltzmann_logsf, &
        native_ppf => boltzmann_ppf, &
        native_isf => boltzmann_isf
    implicit none
    private
    public :: boltzmann_pmf
    public :: boltzmann_logpmf
    public :: boltzmann_cdf
    public :: boltzmann_sf
    public :: boltzmann_logcdf
    public :: boltzmann_logsf
    public :: boltzmann_ppf
    public :: boltzmann_isf
contains

    pure elemental function boltzmann_pmf(k, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, lambda_, n, loc)
    end function boltzmann_pmf

    pure elemental function boltzmann_logpmf(k, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, lambda_, n, loc)
    end function boltzmann_logpmf

    pure elemental function boltzmann_cdf(k, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, lambda_, n, loc)
    end function boltzmann_cdf

    pure elemental function boltzmann_sf(k, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, lambda_, n, loc)
    end function boltzmann_sf

    pure elemental function boltzmann_logcdf(k, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, lambda_, n, loc)
    end function boltzmann_logcdf

    pure elemental function boltzmann_logsf(k, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, lambda_, n, loc)
    end function boltzmann_logsf

    pure elemental function boltzmann_ppf(q, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, lambda_, n, loc)
    end function boltzmann_ppf

    pure elemental function boltzmann_isf(q, lambda_, n, loc) result(y)
        !! Evaluate native boltzmann isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: lambda_ !! positive exponential rate
        real(dp), intent(in) :: n !! positive integer support size
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, lambda_, n, loc)
    end function boltzmann_isf
end module scifort_boltzmann_probability_bridge
