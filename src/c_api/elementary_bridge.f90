! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_elementary_bridge
    !! Required-argument transport; preserve native numerical and endpoint behavior.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_special_elementary, only : &
        native_agm => agm, &
        native_cbrt => cbrt, &
        native_cosdg => cosdg, &
        native_cosm1 => cosm1, &
        native_cotdg => cotdg, &
        native_diric => diric, &
        native_exp10 => exp10, &
        native_exp2 => exp2, &
        native_huber => huber, &
        native_pseudo_huber => pseudo_huber, &
        native_radian => radian, &
        native_round => round, &
        native_sinc => sinc, &
        native_sindg => sindg, &
        native_tandg => tandg
    implicit none
    private
    public :: extra_agm
    public :: extra_cbrt
    public :: extra_cosdg
    public :: extra_cosm1
    public :: extra_cotdg
    public :: extra_diric
    public :: extra_exp10
    public :: extra_exp2
    public :: extra_huber
    public :: extra_pseudo_huber
    public :: extra_radian
    public :: extra_round
    public :: extra_sinc
    public :: extra_sindg
    public :: extra_tandg
contains

    pure elemental function extra_agm(a, b) result(value)
        !! Compute the arithmetic-geometric mean of two real arguments.
        real(dp), intent(in) :: a !! first real arithmetic-geometric mean argument
        real(dp), intent(in) :: b !! second real arithmetic-geometric mean argument
        real(dp) :: value

        value = native_agm(a, b)
    end function extra_agm

    pure elemental function extra_cbrt(x) result(value)
        !! Compute the real cube root, including negative inputs.
        real(dp), intent(in) :: x !! real cube-root argument
        real(dp) :: value

        value = native_cbrt(x)
    end function extra_cbrt

    pure elemental function extra_cosdg(x) result(value)
        !! Compute cosine of an angle in degrees.
        real(dp), intent(in) :: x !! angle in degrees
        real(dp) :: value

        value = native_cosdg(x)
    end function extra_cosdg

    pure elemental function extra_cosm1(x) result(value)
        !! Compute cos(x)-1 accurately near zero.
        real(dp), intent(in) :: x !! angle in radians
        real(dp) :: value

        value = native_cosm1(x)
    end function extra_cosm1

    pure elemental function extra_cotdg(x) result(value)
        !! Compute cotangent of an angle in degrees.
        real(dp), intent(in) :: x !! angle in degrees
        real(dp) :: value

        value = native_cotdg(x)
    end function extra_cotdg

    pure elemental function extra_diric(x, n) result(value)
        !! Evaluate the normalized periodic Dirichlet kernel.
        real(dp), intent(in) :: x !! phase in radians
        real(dp), intent(in) :: n !! positive integer-valued order, <= default integer maximum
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
        value = native_diric(x, int(n))
    end function extra_diric

    pure elemental function extra_exp10(x) result(value)
        !! Raise ten to a real exponent.
        real(dp), intent(in) :: x !! base-ten exponent
        real(dp) :: value

        value = native_exp10(x)
    end function extra_exp10

    pure elemental function extra_exp2(x) result(value)
        !! Raise two to a real exponent.
        real(dp), intent(in) :: x !! base-two exponent
        real(dp) :: value

        value = native_exp2(x)
    end function extra_exp2

    pure elemental function extra_huber(delta, r) result(value)
        !! Evaluate the quadratic-to-linear Huber loss.
        real(dp), intent(in) :: delta !! loss transition scale; negative values give infinity
        real(dp), intent(in) :: r !! residual
        real(dp) :: value

        value = native_huber(delta, r)
    end function extra_huber

    pure elemental function extra_pseudo_huber(delta, r) result(value)
        !! Evaluate the smooth pseudo-Huber loss.
        real(dp), intent(in) :: delta !! loss transition scale; negative values give infinity
        real(dp), intent(in) :: r !! residual
        real(dp) :: value

        value = native_pseudo_huber(delta, r)
    end function extra_pseudo_huber

    pure elemental function extra_radian(d, m, s) result(value)
        !! Convert degrees, arc-minutes and arc-seconds to radians.
        real(dp), intent(in) :: d !! degrees component
        real(dp), intent(in) :: m !! arc-minutes component
        real(dp), intent(in) :: s !! arc-seconds component
        real(dp) :: value

        value = native_radian(d, m, s)
    end function extra_radian

    pure elemental function extra_round(x) result(value)
        !! Round to the nearest integer-valued real, choosing even ties.
        real(dp), intent(in) :: x !! real value rounded to the nearest even integer-valued real
        real(dp) :: value

        value = native_round(x)
    end function extra_round

    pure elemental function extra_sinc(x) result(value)
        !! Evaluate normalized sin(pi*x)/(pi*x), with value one at zero.
        real(dp), intent(in) :: x !! normalized sine argument, sin(pi*x)/(pi*x)
        real(dp) :: value

        value = native_sinc(x)
    end function extra_sinc

    pure elemental function extra_sindg(x) result(value)
        !! Compute sine of an angle in degrees.
        real(dp), intent(in) :: x !! angle in degrees
        real(dp) :: value

        value = native_sindg(x)
    end function extra_sindg

    pure elemental function extra_tandg(x) result(value)
        !! Compute tangent of an angle in degrees.
        real(dp), intent(in) :: x !! angle in degrees
        real(dp) :: value

        value = native_tandg(x)
    end function extra_tandg

end module scifort_elementary_bridge
