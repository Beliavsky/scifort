! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_bessel_values_bridge
    !! Checked paired-array transport for existing cylindrical special functions.
    use scifort_kinds, only : dp
    use scifort_bessel_complex, only : native_jn => jn_complex
    use scifort_bessel_complex, only : native_jv => jv_complex
    use scifort_bessel_complex, only : native_jve => jve_complex
    use scifort_bessel_complex, only : native_yv => yv_complex
    use scifort_bessel_complex, only : native_yve => yve_complex
    use scifort_bessel_complex, only : native_iv => iv_complex
    use scifort_bessel_complex, only : native_ive => ive_complex
    use scifort_bessel_complex, only : native_kv => kv_complex
    use scifort_bessel_complex, only : native_kve => kve_complex
    implicit none
    private
    public :: values_jn_array
    public :: values_jv_array
    public :: values_jve_array
    public :: values_yv_array
    public :: values_yve_array
    public :: values_iv_array
    public :: values_ive_array
    public :: values_kv_array
    public :: values_kve_array
contains

    pure subroutine values_jn_array(v, z, value, status)
        !! Evaluate jn complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_jn(v, z)
        status = 0
    end subroutine values_jn_array

    pure subroutine values_jv_array(v, z, value, status)
        !! Evaluate jv complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_jv(v, z)
        status = 0
    end subroutine values_jv_array

    pure subroutine values_jve_array(v, z, value, status)
        !! Evaluate jve complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_jve(v, z)
        status = 0
    end subroutine values_jve_array

    pure subroutine values_yv_array(v, z, value, status)
        !! Evaluate yv complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_yv(v, z)
        status = 0
    end subroutine values_yv_array

    pure subroutine values_yve_array(v, z, value, status)
        !! Evaluate yve complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_yve(v, z)
        status = 0
    end subroutine values_yve_array

    pure subroutine values_iv_array(v, z, value, status)
        !! Evaluate iv complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_iv(v, z)
        status = 0
    end subroutine values_iv_array

    pure subroutine values_ive_array(v, z, value, status)
        !! Evaluate ive complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_ive(v, z)
        status = 0
    end subroutine values_ive_array

    pure subroutine values_kv_array(v, z, value, status)
        !! Evaluate kv complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_kv(v, z)
        status = 0
    end subroutine values_kv_array

    pure subroutine values_kve_array(v, z, value, status)
        !! Evaluate kve complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: v(:) !! shape (count); real cylindrical-function orders
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); complex function or derivative values
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(v) /= size(z)) return
        if (size(value) /= size(z)) return
        value = native_kve(v, z)
        status = 0
    end subroutine values_kve_array

end module scifort_complex_bessel_values_bridge
