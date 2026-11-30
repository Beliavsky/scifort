! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_geometric_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_geometric, only : &
        native_pmf => geometric_pmf, &
        native_logpmf => geometric_logpmf, &
        native_cdf => geometric_cdf, &
        native_sf => geometric_sf, &
        native_logcdf => geometric_logcdf, &
        native_logsf => geometric_logsf, &
        native_ppf => geometric_ppf, &
        native_isf => geometric_isf
    implicit none
    private
    public :: geometric_pmf
    public :: geometric_logpmf
    public :: geometric_cdf
    public :: geometric_sf
    public :: geometric_logcdf
    public :: geometric_logsf
    public :: geometric_ppf
    public :: geometric_isf
contains

    pure elemental function geometric_pmf(k, p, loc) result(y)
        !! Evaluate native geometric pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! trial count; non-integer values have probability zero
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_pmf(k, p, loc)
    end function geometric_pmf

    pure elemental function geometric_logpmf(k, p, loc) result(y)
        !! Evaluate native geometric logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! trial count; non-integer values have probability zero
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logpmf(k, p, loc)
    end function geometric_logpmf

    pure elemental function geometric_cdf(k, p, loc) result(y)
        !! Evaluate native geometric cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); the floor is used
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_cdf(k, p, loc)
    end function geometric_cdf

    pure elemental function geometric_sf(k, p, loc) result(y)
        !! Evaluate native geometric sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); the floor is used
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_sf(k, p, loc)
    end function geometric_sf

    pure elemental function geometric_logcdf(k, p, loc) result(y)
        !! Evaluate native geometric logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); the floor is used
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logcdf(k, p, loc)
    end function geometric_logcdf

    pure elemental function geometric_logsf(k, p, loc) result(y)
        !! Evaluate native geometric logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); the floor is used
        real(dp), intent(in) :: p !! success probability in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_logsf(k, p, loc)
    end function geometric_logsf

    pure elemental function geometric_ppf(q, p, loc) result(y)
        !! Evaluate native geometric ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0, 1]
        real(dp), intent(in) :: p !! success q in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_ppf(q, p, loc)
    end function geometric_ppf

    pure elemental function geometric_isf(q, p, loc) result(y)
        !! Evaluate native geometric isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0, 1]
        real(dp), intent(in) :: p !! success q in (0, 1]
        real(dp), intent(in) :: loc !! shift of the support required at this boundary
        real(dp) :: y

        y = native_isf(q, p, loc)
    end function geometric_isf
end module scifort_geometric_probability_bridge
