! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_elementary_values_bridge
    !! Transport existing elementary/Spence values without numerical changes.
    use scifort_kinds, only : dp
    use scifort_complex_elementary, only : native_ndtr => ndtr_complex
    use scifort_complex_elementary, only : native_log_ndtr => log_ndtr_complex
    use scifort_complex_elementary, only : native_expm1 => expm1_complex
    use scifort_complex_elementary, only : native_log1p => log1p_complex
    use scifort_complex_elementary, only : native_xlogy => xlogy_complex
    use scifort_complex_elementary, only : native_xlog1py => xlog1py_complex
    implicit none
    private
    public :: values_ndtr
    public :: values_ndtr_array
    public :: values_log_ndtr
    public :: values_log_ndtr_array
    public :: values_expm1
    public :: values_expm1_array
    public :: values_log1p
    public :: values_log1p_array
    public :: values_xlogy
    public :: values_xlogy_array
    public :: values_xlog1py
    public :: values_xlog1py_array
contains

    pure subroutine values_ndtr(z, value, status)
        !! Evaluate the analytic complex standard-normal CDF.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_ndtr(z(1))
        status = 0
    end subroutine values_ndtr

    pure subroutine values_ndtr_array(z, value, status)
        !! Evaluate the analytic complex standard-normal CDF.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_ndtr(z(i))
        end do
        status = 0
    end subroutine values_ndtr_array

    pure subroutine values_log_ndtr(z, value, status)
        !! Evaluate the native principal logarithm of the complex normal CDF.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_log_ndtr(z(1))
        status = 0
    end subroutine values_log_ndtr

    pure subroutine values_log_ndtr_array(z, value, status)
        !! Evaluate the native principal logarithm of the complex normal CDF.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_log_ndtr(z(i))
        end do
        status = 0
    end subroutine values_log_ndtr_array

    pure subroutine values_expm1(z, value, status)
        !! Evaluate complex exp(z)-1 with native small-argument accuracy.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_expm1(z(1))
        status = 0
    end subroutine values_expm1

    pure subroutine values_expm1_array(z, value, status)
        !! Evaluate complex exp(z)-1 with native small-argument accuracy.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_expm1(z(i))
        end do
        status = 0
    end subroutine values_expm1_array

    pure subroutine values_log1p(z, value, status)
        !! Evaluate principal complex log(1+z) with native small-argument accuracy.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: z(:) !! shape (one); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(z) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_log1p(z(1))
        status = 0
    end subroutine values_log1p

    pure subroutine values_log1p_array(z, value, status)
        !! Evaluate principal complex log(1+z) with native small-argument accuracy.
        !! @dimension count = size(z)
        !! @require count >= 0
        complex(dp), intent(in) :: z(:) !! shape (count); complex evaluation argument; see the method definition and branch rules
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        do i = 1, size(z)
            value(i) = native_log1p(z(i))
        end do
        status = 0
    end subroutine values_log1p_array

    pure subroutine values_xlogy(x, y, value, status)
        !! Evaluate x*log(y), with native zero-multiplier and NaN rules.
        !! @dimension one = size(x)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: x(:) !! shape (one); complex multiplier
        complex(dp), intent(in) :: y(:) !! shape (one); complex logarithm input; see the method definition
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(x) /= 1) return
        if (size(y) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_xlogy(x(1), y(1))
        status = 0
    end subroutine values_xlogy

    pure subroutine values_xlogy_array(x, y, value, status)
        !! Evaluate x*log(y), with native zero-multiplier and NaN rules.
        !! @dimension count = size(x)
        !! @require count >= 0
        complex(dp), intent(in) :: x(:) !! shape (count); complex multiplier
        complex(dp), intent(in) :: y(:) !! shape (count); complex logarithm input; see the method definition
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(y) /= size(x)) return
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_xlogy(x(i), y(i))
        end do
        status = 0
    end subroutine values_xlogy_array

    pure subroutine values_xlog1py(x, y, value, status)
        !! Evaluate x*log(1+y), with native zero-multiplier and NaN rules.
        !! @dimension one = size(x)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        complex(dp), intent(in) :: x(:) !! shape (one); complex multiplier
        complex(dp), intent(in) :: y(:) !! shape (one); complex logarithm input; see the method definition
        complex(dp), intent(out) :: value(:) !! shape (one); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape

        status = 1
        if (size(x) /= 1) return
        if (size(y) /= 1) return
        if (size(value) /= 1) return
        value(1) = native_xlog1py(x(1), y(1))
        status = 0
    end subroutine values_xlog1py

    pure subroutine values_xlog1py_array(x, y, value, status)
        !! Evaluate x*log(1+y), with native zero-multiplier and NaN rules.
        !! @dimension count = size(x)
        !! @require count >= 0
        complex(dp), intent(in) :: x(:) !! shape (count); complex multiplier
        complex(dp), intent(in) :: y(:) !! shape (count); complex logarithm input; see the method definition
        complex(dp), intent(out) :: value(:) !! shape (count); native result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid transport shape
        integer :: i

        status = 1
        if (size(y) /= size(x)) return
        if (size(value) /= size(x)) return
        do i = 1, size(x)
            value(i) = native_xlog1py(x(i), y(i))
        end do
        status = 0
    end subroutine values_xlog1py_array

end module scifort_complex_elementary_values_bridge
