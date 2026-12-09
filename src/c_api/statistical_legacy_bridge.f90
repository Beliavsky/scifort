! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_statistical_legacy_bridge
    !! Required-argument transport; preserve native numerical and endpoint behavior.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_special_statistical_legacy, only : &
        native_kolmogi => kolmogi, &
        native_kolmogorov => kolmogorov, &
        native_smirnov => smirnov, &
        native_smirnovi => smirnovi, &
        native_tklmbda => tklmbda
    implicit none
    private
    public :: extra_kolmogi
    public :: extra_kolmogorov
    public :: extra_smirnov
    public :: extra_smirnovi
    public :: extra_tklmbda
contains

    pure elemental function extra_kolmogi(p) result(value)
        !! Invert the limiting two-sided Kolmogorov survival probability.
        real(dp), intent(in) :: p !! upper-tail probability in [0,1]
        real(dp) :: value

        value = native_kolmogi(p)
    end function extra_kolmogi

    pure elemental function extra_kolmogorov(y) result(value)
        !! Evaluate the limiting two-sided Kolmogorov survival probability.
        real(dp), intent(in) :: y !! nonnegative limiting two-sided KS statistic
        real(dp) :: value

        value = native_kolmogorov(y)
    end function extra_kolmogorov

    pure elemental function extra_smirnov(n, d) result(value)
        !! Evaluate the finite-sample one-sided Kolmogorov-Smirnov survival law.
        real(dp), intent(in) :: n !! positive integer-valued sample size, <= default integer maximum
        real(dp), intent(in) :: d !! one-sided KS deviation in [0,1]
        real(dp) :: value

        ! Validate before integer conversion, including under runtime checks.
        if (.not. ieee_is_finite(n)) then
            value = quiet_nan(n)
            return
        end if
        if (n < 1.0_dp .or. n > real(huge(0), dp)) then
            value = quiet_nan(n)
            return
        end if
        if (n /= anint(n)) then
            value = quiet_nan(n)
            return
        end if
        value = native_smirnov(int(n), d)
    end function extra_smirnov

    pure elemental function extra_smirnovi(n, p) result(value)
        !! Invert the finite-sample one-sided Kolmogorov-Smirnov survival law.
        real(dp), intent(in) :: n !! positive integer-valued sample size, <= default integer maximum
        real(dp), intent(in) :: p !! upper-tail probability in [0,1]
        real(dp) :: value

        ! Validate before integer conversion, including under runtime checks.
        if (.not. ieee_is_finite(n)) then
            value = quiet_nan(n)
            return
        end if
        if (n < 1.0_dp .or. n > real(huge(0), dp)) then
            value = quiet_nan(n)
            return
        end if
        if (n /= anint(n)) then
            value = quiet_nan(n)
            return
        end if
        value = native_smirnovi(int(n), p)
    end function extra_smirnovi

    pure elemental function extra_tklmbda(x, lmbda) result(value)
        !! Evaluate the standardized Tukey-lambda cumulative distribution.
        real(dp), intent(in) :: x !! standardized Tukey-lambda variate
        real(dp), intent(in) :: lmbda !! finite Tukey-lambda shape
        real(dp) :: value

        value = native_tklmbda(x, lmbda)
    end function extra_tklmbda

end module scifort_statistical_legacy_bridge
