! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_ellipsoidal_values_bridge
    !! Checked transport for existing spheroidal or ellipsoidal numerical procedures.
    use scifort_kinds, only : dp
    use scifort_ellipsoidal_harmonics, only : &
        native_ellip_harm => ellip_harm, &
        native_ellip_harm_2 => ellip_harm_2, &
        native_ellip_normal => ellip_normal
    implicit none
    private
    public :: values_ellip_harm
    public :: values_ellip_harm_array
    public :: values_ellip_harm_2
    public :: values_ellip_harm_2_array
    public :: values_ellip_normal
    public :: values_ellip_normal_array
contains

    pure subroutine values_ellip_harm(h2, k2, n, p, s, signm, signn, value, status)
        !! Evaluate existing ellip_harm with native conventions.
        real(dp), intent(in) :: h2 !! squared first focal semiaxis, finite and positive
        real(dp), intent(in) :: k2 !! squared second focal semiaxis, finite and greater than h2
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        integer, intent(in) :: p !! harmonic order in 1..2*n+1; ABI range -65533..65533
        real(dp), intent(in) :: s !! real ellipsoidal coordinate; second kind requires abs(s)>=sqrt(k2)
        integer, intent(in) :: signm !! L/N square-root sign, +/-1; Python default +1
        integer, intent(in) :: signn !! M/N square-root sign, +/-1; Python default +1
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (p < -65533 .or. p > 65533) return
        if (signm < -1 .or. signm > 1) return
        if (signn < -1 .or. signn > 1) return
        value = native_ellip_harm(h2, k2, n, p, s, signm, signn)
        status = 0
    end subroutine values_ellip_harm

    pure subroutine values_ellip_harm_array(h2, k2, n, p, s, signm, signn, value, status)
        !! Evaluate existing ellip_harm on paired arguments.
        !! @dimension count = size(h2)
        !! @require count >= 0
        real(dp), intent(in) :: h2(:) !! shape (count); squared first focal semiaxis, finite and positive
        real(dp), intent(in) :: k2(:) !! shape (count); squared second focal semiaxis, finite and greater than h2
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        integer, intent(in) :: p(:) !! shape (count); harmonic order in 1..2*n+1; ABI range -65533..65533
        real(dp), intent(in) :: s(:) !! shape (count); real ellipsoidal coordinate; second kind requires abs(s)>=sqrt(k2)
        integer, intent(in) :: signm !! L/N square-root sign, +/-1; Python default +1
        integer, intent(in) :: signn !! M/N square-root sign, +/-1; Python default +1
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(k2) /= size(h2)) return
        if (size(n) /= size(h2)) return
        if (size(p) /= size(h2)) return
        if (size(s) /= size(h2)) return
        if (size(value) /= size(h2)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        if (any(p < -65533) .or. any(p > 65533)) return
        if (signm < -1 .or. signm > 1) return
        if (signn < -1 .or. signn > 1) return
        do i = 1, size(h2)
            value(i) = native_ellip_harm(h2(i), k2(i), n(i), p(i), s(i), signm, signn)
        end do
        status = 0
    end subroutine values_ellip_harm_array

    pure subroutine values_ellip_harm_2(h2, k2, n, p, s, value, status)
        !! Evaluate existing ellip_harm_2 with native conventions.
        real(dp), intent(in) :: h2 !! squared first focal semiaxis, finite and positive
        real(dp), intent(in) :: k2 !! squared second focal semiaxis, finite and greater than h2
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        integer, intent(in) :: p !! harmonic order in 1..2*n+1; ABI range -65533..65533
        real(dp), intent(in) :: s !! real ellipsoidal coordinate; second kind requires abs(s)>=sqrt(k2)
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (p < -65533 .or. p > 65533) return
        value = native_ellip_harm_2(h2, k2, n, p, s)
        status = 0
    end subroutine values_ellip_harm_2

    pure subroutine values_ellip_harm_2_array(h2, k2, n, p, s, value, status)
        !! Evaluate existing ellip_harm_2 on paired arguments.
        !! @dimension count = size(h2)
        !! @require count >= 0
        real(dp), intent(in) :: h2(:) !! shape (count); squared first focal semiaxis, finite and positive
        real(dp), intent(in) :: k2(:) !! shape (count); squared second focal semiaxis, finite and greater than h2
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        integer, intent(in) :: p(:) !! shape (count); harmonic order in 1..2*n+1; ABI range -65533..65533
        real(dp), intent(in) :: s(:) !! shape (count); real ellipsoidal coordinate; second kind requires abs(s)>=sqrt(k2)
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(k2) /= size(h2)) return
        if (size(n) /= size(h2)) return
        if (size(p) /= size(h2)) return
        if (size(s) /= size(h2)) return
        if (size(value) /= size(h2)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        if (any(p < -65533) .or. any(p > 65533)) return
        do i = 1, size(h2)
            value(i) = native_ellip_harm_2(h2(i), k2(i), n(i), p(i), s(i))
        end do
        status = 0
    end subroutine values_ellip_harm_2_array

    pure subroutine values_ellip_normal(h2, k2, n, p, value, status)
        !! Evaluate existing ellip_normal with native conventions.
        real(dp), intent(in) :: h2 !! squared first focal semiaxis, finite and positive
        real(dp), intent(in) :: k2 !! squared second focal semiaxis, finite and greater than h2
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        integer, intent(in) :: p !! harmonic order in 1..2*n+1; ABI range -65533..65533
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (p < -65533 .or. p > 65533) return
        value = native_ellip_normal(h2, k2, n, p)
        status = 0
    end subroutine values_ellip_normal

    pure subroutine values_ellip_normal_array(h2, k2, n, p, value, status)
        !! Evaluate existing ellip_normal on paired arguments.
        !! @dimension count = size(h2)
        !! @require count >= 0
        real(dp), intent(in) :: h2(:) !! shape (count); squared first focal semiaxis, finite and positive
        real(dp), intent(in) :: k2(:) !! shape (count); squared second focal semiaxis, finite and greater than h2
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        integer, intent(in) :: p(:) !! shape (count); harmonic order in 1..2*n+1; ABI range -65533..65533
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(k2) /= size(h2)) return
        if (size(n) /= size(h2)) return
        if (size(p) /= size(h2)) return
        if (size(value) /= size(h2)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        if (any(p < -65533) .or. any(p > 65533)) return
        do i = 1, size(h2)
            value(i) = native_ellip_normal(h2(i), k2(i), n(i), p(i))
        end do
        status = 0
    end subroutine values_ellip_normal_array

end module scifort_ellipsoidal_values_bridge
