! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_poisson_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_poisson, only : &
        native_pmf => poisson_pmf, &
        native_logpmf => poisson_logpmf, &
        native_cdf => poisson_cdf, &
        native_sf => poisson_sf, &
        native_logcdf => poisson_logcdf, &
        native_logsf => poisson_logsf, &
        native_ppf => poisson_ppf, &
        native_isf => poisson_isf
    implicit none
    private
    public :: poisson_pmf
    public :: poisson_logpmf
    public :: poisson_cdf
    public :: poisson_sf
    public :: poisson_logcdf
    public :: poisson_logsf
    public :: poisson_ppf
    public :: poisson_isf
contains

    pure elemental function poisson_pmf(k, mu, loc) result(y)
        !! Evaluate native poisson pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! number of events; non-integer values have probability zero
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_pmf(k, mu, loc)
    end function poisson_pmf

    pure elemental function poisson_logpmf(k, mu, loc) result(y)
        !! Evaluate native poisson logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! number of events; non-integer values have probability zero
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_logpmf(k, mu, loc)
    end function poisson_logpmf

    pure elemental function poisson_cdf(k, mu, loc) result(y)
        !! Evaluate native poisson cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); the floor is used
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_cdf(k, mu, loc)
    end function poisson_cdf

    pure elemental function poisson_sf(k, mu, loc) result(y)
        !! Evaluate native poisson sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); the floor is used
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_sf(k, mu, loc)
    end function poisson_sf

    pure elemental function poisson_logcdf(k, mu, loc) result(y)
        !! Evaluate native poisson logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); the floor is used
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_logcdf(k, mu, loc)
    end function poisson_logcdf

    pure elemental function poisson_logsf(k, mu, loc) result(y)
        !! Evaluate native poisson logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); the floor is used
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_logsf(k, mu, loc)
    end function poisson_logsf

    pure elemental function poisson_ppf(q, mu, loc) result(y)
        !! Evaluate native poisson ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail probability in [0, 1]
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_ppf(q, mu, loc)
    end function poisson_ppf

    pure elemental function poisson_isf(q, mu, loc) result(y)
        !! Evaluate native poisson isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail probability in [0, 1]
        real(dp), intent(in) :: mu !! mean, >= 0
        real(dp), intent(in) :: loc !! integer shift of the support required at this boundary
        real(dp) :: y

        y = native_isf(q, mu, loc)
    end function poisson_isf
end module scifort_poisson_probability_bridge
