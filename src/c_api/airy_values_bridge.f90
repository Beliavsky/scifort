! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_airy_values_bridge
    !! Transport existing scalar numerical APIs into checked scalar/bulk calls.
    use scifort_kinds, only : dp
    use scifort_airy, only : native_airye => airye, native_itairy => itairy
    implicit none
    private
    public :: values_airye
    public :: values_airye_array
    public :: values_itairy
    public :: values_itairy_array
    public :: values_complex_airye_array
contains

    pure subroutine values_airye(x, eai, eaip, ebi, ebip, status)
        !! Evaluate airye real scalar values.
        real(dp), intent(in) :: x !! evaluation argument
        real(dp), intent(out) :: eai !! scaled Ai
        real(dp), intent(out) :: eaip !! scaled Ai derivative
        real(dp), intent(out) :: ebi !! scaled Bi
        real(dp), intent(out) :: ebip !! scaled Bi derivative
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        call native_airye(x, eai, eaip, ebi, ebip)
        status = 0
    end subroutine values_airye

    pure subroutine values_airye_array(x, eai, eaip, ebi, ebip, status)
        !! Evaluate airye real values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); evaluation argument
        real(dp), intent(out) :: eai(:) !! shape (count); scaled Ai
        real(dp), intent(out) :: eaip(:) !! shape (count); scaled Ai derivative
        real(dp), intent(out) :: ebi(:) !! shape (count); scaled Bi
        real(dp), intent(out) :: ebip(:) !! shape (count); scaled Bi derivative
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(eai) /= size(x)) return
        if (size(eaip) /= size(x)) return
        if (size(ebi) /= size(x)) return
        if (size(ebip) /= size(x)) return
        call native_airye(x, eai, eaip, ebi, ebip)
        status = 0
    end subroutine values_airye_array

    pure subroutine values_itairy(x, apt, bpt, ant, bnt, status)
        !! Evaluate itairy real scalar values.
        real(dp), intent(in) :: x !! evaluation argument
        real(dp), intent(out) :: apt !! integral of Ai(t) from 0 to x
        real(dp), intent(out) :: bpt !! integral of Bi(t) from 0 to x
        real(dp), intent(out) :: ant !! integral of Ai(-t) from 0 to x
        real(dp), intent(out) :: bnt !! integral of Bi(-t) from 0 to x
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        call native_itairy(x, apt, bpt, ant, bnt)
        status = 0
    end subroutine values_itairy

    pure subroutine values_itairy_array(x, apt, bpt, ant, bnt, status)
        !! Evaluate itairy real values in paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        real(dp), intent(in) :: x(:) !! shape (count); evaluation argument
        real(dp), intent(out) :: apt(:) !! shape (count); integral of Ai(t) from 0 to x
        real(dp), intent(out) :: bpt(:) !! shape (count); integral of Bi(t) from 0 to x
        real(dp), intent(out) :: ant(:) !! shape (count); integral of Ai(-t) from 0 to x
        real(dp), intent(out) :: bnt(:) !! shape (count); integral of Bi(-t) from 0 to x
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(apt) /= size(x)) return
        if (size(bpt) /= size(x)) return
        if (size(ant) /= size(x)) return
        if (size(bnt) /= size(x)) return
        call native_itairy(x, apt, bpt, ant, bnt)
        status = 0
    end subroutine values_itairy_array

    pure subroutine values_complex_airye_array(z, eai, eaip, ebi, ebip, status)
        !! Evaluate airye complex values in paired arrays.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no numerical arguments are evaluated
        !! All arrays have shape (count); mismatch returns status 1 before evaluation.
        complex(dp), intent(in) :: z(:) !! shape (count); evaluation argument
        complex(dp), intent(out) :: eai(:) !! shape (count); scaled Ai
        complex(dp), intent(out) :: eaip(:) !! shape (count); scaled Ai derivative
        complex(dp), intent(out) :: ebi(:) !! shape (count); scaled Bi
        complex(dp), intent(out) :: ebip(:) !! shape (count); scaled Bi derivative
        integer, intent(out) :: status !! 0 valid call; 1 shape/counter error

        status = 1
        if (size(eai) /= size(z)) return
        if (size(eaip) /= size(z)) return
        if (size(ebi) /= size(z)) return
        if (size(ebip) /= size(z)) return
        call native_airye(z, eai, eaip, ebi, ebip)
        status = 0
    end subroutine values_complex_airye_array

end module scifort_airy_values_bridge
