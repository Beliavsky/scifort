! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_skellam_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_skellam, only : &
        native_pmf => skellam_pmf, &
        native_logpmf => skellam_logpmf, &
        native_cdf => skellam_cdf, &
        native_sf => skellam_sf, &
        native_logcdf => skellam_logcdf, &
        native_logsf => skellam_logsf, &
        native_ppf => skellam_ppf, &
        native_isf => skellam_isf
    implicit none
    private
    public :: skellam_pmf
    public :: skellam_logpmf
    public :: skellam_cdf
    public :: skellam_sf
    public :: skellam_logcdf
    public :: skellam_logsf
    public :: skellam_ppf
    public :: skellam_isf
contains

    pure elemental function skellam_pmf(k, mu1, mu2, loc) result(y)
        !! Evaluate native skellam pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, mu1, mu2, loc)
    end function skellam_pmf

    pure elemental function skellam_logpmf(k, mu1, mu2, loc) result(y)
        !! Evaluate native skellam logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, mu1, mu2, loc)
    end function skellam_logpmf

    pure elemental function skellam_cdf(k, mu1, mu2, loc) result(y)
        !! Evaluate native skellam cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k); shifted floor is used
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, mu1, mu2, loc)
    end function skellam_cdf

    pure elemental function skellam_sf(k, mu1, mu2, loc) result(y)
        !! Evaluate native skellam sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k); shifted floor is used
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, mu1, mu2, loc)
    end function skellam_sf

    pure elemental function skellam_logcdf(k, mu1, mu2, loc) result(y)
        !! Evaluate native skellam logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k))
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, mu1, mu2, loc)
    end function skellam_logcdf

    pure elemental function skellam_logsf(k, mu1, mu2, loc) result(y)
        !! Evaluate native skellam logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k))
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, mu1, mu2, loc)
    end function skellam_logsf

    pure elemental function skellam_ppf(q, mu1, mu2, loc) result(y)
        !! Evaluate native skellam ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail probability in [0,1]
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, mu1, mu2, loc)
    end function skellam_ppf

    pure elemental function skellam_isf(q, mu1, mu2, loc) result(y)
        !! Evaluate native skellam isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail probability in [0,1]
        real(dp), intent(in) :: mu1 !! positive first Poisson mean
        real(dp), intent(in) :: mu2 !! positive second Poisson mean
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, mu1, mu2, loc)
    end function skellam_isf
end module scifort_skellam_probability_bridge
