! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_yulesimon_probability_bridge
    !! Native scalar probability adapters; all arrays are handled by generated wrappers.
    use scifort_kinds, only : dp
    use scifort_yulesimon, only : &
        native_pmf => yulesimon_pmf, &
        native_logpmf => yulesimon_logpmf, &
        native_cdf => yulesimon_cdf, &
        native_sf => yulesimon_sf, &
        native_logcdf => yulesimon_logcdf, &
        native_logsf => yulesimon_logsf, &
        native_ppf => yulesimon_ppf, &
        native_isf => yulesimon_isf
    implicit none
    private
    public :: yulesimon_pmf
    public :: yulesimon_logpmf
    public :: yulesimon_cdf
    public :: yulesimon_sf
    public :: yulesimon_logcdf
    public :: yulesimon_logsf
    public :: yulesimon_ppf
    public :: yulesimon_isf
contains

    pure elemental function yulesimon_pmf(k, alpha, loc) result(y)
        !! Evaluate native yulesimon pmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_pmf(k, alpha, loc)
    end function yulesimon_pmf

    pure elemental function yulesimon_logpmf(k, alpha, loc) result(y)
        !! Evaluate native yulesimon logpmf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lattice observation
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logpmf(k, alpha, loc)
    end function yulesimon_logpmf

    pure elemental function yulesimon_cdf(k, alpha, loc) result(y)
        !! Evaluate native yulesimon cdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of P(X <= k)
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_cdf(k, alpha, loc)
    end function yulesimon_cdf

    pure elemental function yulesimon_sf(k, alpha, loc) result(y)
        !! Evaluate native yulesimon sf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of P(X > k)
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_sf(k, alpha, loc)
    end function yulesimon_sf

    pure elemental function yulesimon_logcdf(k, alpha, loc) result(y)
        !! Evaluate native yulesimon logcdf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! upper limit of log(P(X <= k)); shifted floor is used
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logcdf(k, alpha, loc)
    end function yulesimon_logcdf

    pure elemental function yulesimon_logsf(k, alpha, loc) result(y)
        !! Evaluate native yulesimon logsf without reinterpreting numerical results.
        real(dp), intent(in) :: k !! lower limit of log(P(X > k)); shifted floor is used
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_logsf(k, alpha, loc)
    end function yulesimon_logsf

    pure elemental function yulesimon_ppf(q, alpha, loc) result(y)
        !! Evaluate native yulesimon ppf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! lower-tail q in [0,1]
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_ppf(q, alpha, loc)
    end function yulesimon_ppf

    pure elemental function yulesimon_isf(q, alpha, loc) result(y)
        !! Evaluate native yulesimon isf without reinterpreting numerical results.
        real(dp), intent(in) :: q !! upper-tail q in [0,1]
        real(dp), intent(in) :: alpha !! positive Yule-Simon shape
        real(dp), intent(in) :: loc !! support shift required at this boundary
        real(dp) :: y

        y = native_isf(q, alpha, loc)
    end function yulesimon_isf
end module scifort_yulesimon_probability_bridge
