! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_spheroidal_values_bridge
    !! Checked transport for existing spheroidal or ellipsoidal numerical procedures.
    use scifort_kinds, only : dp
    use scifort_spheroidal, only : &
        native_pro_cv => pro_cv, &
        native_pro_ang1 => pro_ang1, &
        native_pro_ang1_cv => pro_ang1_cv, &
        native_pro_rad1 => pro_rad1, &
        native_pro_rad1_cv => pro_rad1_cv, &
        native_pro_rad2 => pro_rad2, &
        native_pro_rad2_cv => pro_rad2_cv, &
        native_pro_cv_seq => pro_cv_seq, &
        native_obl_cv => obl_cv, &
        native_obl_ang1 => obl_ang1, &
        native_obl_ang1_cv => obl_ang1_cv, &
        native_obl_rad1 => obl_rad1, &
        native_obl_rad1_cv => obl_rad1_cv, &
        native_obl_rad2 => obl_rad2, &
        native_obl_rad2_cv => obl_rad2_cv, &
        native_obl_cv_seq => obl_cv_seq
    implicit none
    private
    public :: values_pro_cv
    public :: values_pro_cv_array
    public :: values_pro_ang1
    public :: values_pro_ang1_array
    public :: values_pro_ang1_cv
    public :: values_pro_ang1_cv_array
    public :: values_pro_rad1
    public :: values_pro_rad1_array
    public :: values_pro_rad1_cv
    public :: values_pro_rad1_cv_array
    public :: values_pro_rad2
    public :: values_pro_rad2_array
    public :: values_pro_rad2_cv
    public :: values_pro_rad2_cv_array
    public :: values_pro_cv_seq
    public :: values_obl_cv
    public :: values_obl_cv_array
    public :: values_obl_ang1
    public :: values_obl_ang1_array
    public :: values_obl_ang1_cv
    public :: values_obl_ang1_cv_array
    public :: values_obl_rad1
    public :: values_obl_rad1_array
    public :: values_obl_rad1_cv
    public :: values_obl_rad1_cv_array
    public :: values_obl_rad2
    public :: values_obl_rad2_array
    public :: values_obl_rad2_cv
    public :: values_obl_rad2_cv_array
    public :: values_obl_cv_seq
contains

    pure subroutine values_pro_cv(m, n, c, value, status)
        !! Evaluate existing pro_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        value = native_pro_cv(m, n, c)
        status = 0
    end subroutine values_pro_cv

    pure subroutine values_pro_cv_array(m, n, c, value, status)
        !! Evaluate existing pro_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(value) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            value(i) = native_pro_cv(m(i), n(i), c(i))
        end do
        status = 0
    end subroutine values_pro_cv_array

    pure subroutine values_pro_ang1(m, n, c, x, value, derivative, status)
        !! Evaluate existing pro_ang1 with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: x !! angular coordinate abs(x)<1
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_ang1(m, n, c, x, value, derivative)
        status = 0
    end subroutine values_pro_ang1

    pure subroutine values_pro_ang1_array(m, n, c, x, value, derivative, status)
        !! Evaluate existing pro_ang1 on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: x(:) !! shape (count); angular coordinate abs(x)<1
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_pro_ang1(m(i), n(i), c(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_pro_ang1_array

    pure subroutine values_pro_ang1_cv(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing pro_ang1_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: cv !! precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x !! angular coordinate abs(x)<1
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_ang1_cv(m, n, c, cv, x, value, derivative)
        status = 0
    end subroutine values_pro_ang1_cv

    pure subroutine values_pro_ang1_cv_array(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing pro_ang1_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: cv(:) !! shape (count); precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x(:) !! shape (count); angular coordinate abs(x)<1
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(cv) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_pro_ang1_cv(m(i), n(i), c(i), cv(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_pro_ang1_cv_array

    pure subroutine values_pro_rad1(m, n, c, x, value, derivative, status)
        !! Evaluate existing pro_rad1 with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_rad1(m, n, c, x, value, derivative)
        status = 0
    end subroutine values_pro_rad1

    pure subroutine values_pro_rad1_array(m, n, c, x, value, derivative, status)
        !! Evaluate existing pro_rad1 on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_pro_rad1(m(i), n(i), c(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_pro_rad1_array

    pure subroutine values_pro_rad1_cv(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing pro_rad1_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: cv !! precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_rad1_cv(m, n, c, cv, x, value, derivative)
        status = 0
    end subroutine values_pro_rad1_cv

    pure subroutine values_pro_rad1_cv_array(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing pro_rad1_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: cv(:) !! shape (count); precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(cv) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_pro_rad1_cv(m(i), n(i), c(i), cv(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_pro_rad1_cv_array

    pure subroutine values_pro_rad2(m, n, c, x, value, derivative, status)
        !! Evaluate existing pro_rad2 with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_rad2(m, n, c, x, value, derivative)
        status = 0
    end subroutine values_pro_rad2

    pure subroutine values_pro_rad2_array(m, n, c, x, value, derivative, status)
        !! Evaluate existing pro_rad2 on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_pro_rad2(m(i), n(i), c(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_pro_rad2_array

    pure subroutine values_pro_rad2_cv(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing pro_rad2_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: cv !! precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_rad2_cv(m, n, c, cv, x, value, derivative)
        status = 0
    end subroutine values_pro_rad2_cv

    pure subroutine values_pro_rad2_cv_array(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing pro_rad2_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: cv(:) !! shape (count); precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(cv) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_pro_rad2_cv(m(i), n(i), c(i), cv(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_pro_rad2_cv_array

    pure subroutine values_pro_cv_seq(m, n, c, values, status)
        !! Evaluate existing pro_cv_seq with native conventions.
        !! Successful result count = max(0,n-m+1), with degrees m through n.
        !! @dimension count = size(values)
        !! @require count >= 0
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), allocatable, intent(out) :: values(:) !! shape (count); characteristic values in degree order
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_pro_cv_seq(m, n, c, values, status)
    end subroutine values_pro_cv_seq

    pure subroutine values_obl_cv(m, n, c, value, status)
        !! Evaluate existing obl_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(out) :: value !! native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        value = native_obl_cv(m, n, c)
        status = 0
    end subroutine values_obl_cv

    pure subroutine values_obl_cv_array(m, n, c, value, status)
        !! Evaluate existing obl_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(value) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            value(i) = native_obl_cv(m(i), n(i), c(i))
        end do
        status = 0
    end subroutine values_obl_cv_array

    pure subroutine values_obl_ang1(m, n, c, x, value, derivative, status)
        !! Evaluate existing obl_ang1 with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: x !! angular coordinate abs(x)<1
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_ang1(m, n, c, x, value, derivative)
        status = 0
    end subroutine values_obl_ang1

    pure subroutine values_obl_ang1_array(m, n, c, x, value, derivative, status)
        !! Evaluate existing obl_ang1 on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: x(:) !! shape (count); angular coordinate abs(x)<1
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_obl_ang1(m(i), n(i), c(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_obl_ang1_array

    pure subroutine values_obl_ang1_cv(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing obl_ang1_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: cv !! precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x !! angular coordinate abs(x)<1
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_ang1_cv(m, n, c, cv, x, value, derivative)
        status = 0
    end subroutine values_obl_ang1_cv

    pure subroutine values_obl_ang1_cv_array(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing obl_ang1_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: cv(:) !! shape (count); precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x(:) !! shape (count); angular coordinate abs(x)<1
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(cv) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_obl_ang1_cv(m(i), n(i), c(i), cv(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_obl_ang1_cv_array

    pure subroutine values_obl_rad1(m, n, c, x, value, derivative, status)
        !! Evaluate existing obl_rad1 with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_rad1(m, n, c, x, value, derivative)
        status = 0
    end subroutine values_obl_rad1

    pure subroutine values_obl_rad1_array(m, n, c, x, value, derivative, status)
        !! Evaluate existing obl_rad1 on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_obl_rad1(m(i), n(i), c(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_obl_rad1_array

    pure subroutine values_obl_rad1_cv(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing obl_rad1_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: cv !! precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_rad1_cv(m, n, c, cv, x, value, derivative)
        status = 0
    end subroutine values_obl_rad1_cv

    pure subroutine values_obl_rad1_cv_array(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing obl_rad1_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: cv(:) !! shape (count); precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(cv) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_obl_rad1_cv(m(i), n(i), c(i), cv(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_obl_rad1_cv_array

    pure subroutine values_obl_rad2(m, n, c, x, value, derivative, status)
        !! Evaluate existing obl_rad2 with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_rad2(m, n, c, x, value, derivative)
        status = 0
    end subroutine values_obl_rad2

    pure subroutine values_obl_rad2_array(m, n, c, x, value, derivative, status)
        !! Evaluate existing obl_rad2 on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_obl_rad2(m(i), n(i), c(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_obl_rad2_array

    pure subroutine values_obl_rad2_cv(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing obl_rad2_cv with native conventions.
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), intent(in) :: cv !! precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x !! native radial coordinate
        real(dp), intent(out) :: value !! native function value
        real(dp), intent(out) :: derivative !! first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_rad2_cv(m, n, c, cv, x, value, derivative)
        status = 0
    end subroutine values_obl_rad2_cv

    pure subroutine values_obl_rad2_cv_array(m, n, c, cv, x, value, derivative, status)
        !! Evaluate existing obl_rad2_cv on paired arguments.
        !! @dimension count = size(m)
        !! @require count >= 0
        integer, intent(in) :: m(:) !! shape (count); spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n(:) !! shape (count); degree; ABI range -32766..32766
        real(dp), intent(in) :: c(:) !! shape (count); finite real spheroidal parameter
        real(dp), intent(in) :: cv(:) !! shape (count); precomputed SciPy-convention characteristic value
        real(dp), intent(in) :: x(:) !! shape (count); native radial coordinate
        real(dp), intent(out) :: value(:) !! shape (count); native function value
        real(dp), intent(out) :: derivative(:) !! shape (count); first derivative with respect to x
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained
        integer :: i

        status = 1
        if (size(n) /= size(m)) return
        if (size(c) /= size(m)) return
        if (size(cv) /= size(m)) return
        if (size(x) /= size(m)) return
        if (size(value) /= size(m)) return
        if (size(derivative) /= size(m)) return
        if (any(m < -32766) .or. any(m > 32766)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        do i = 1, size(m)
            call native_obl_rad2_cv(m(i), n(i), c(i), cv(i), x(i), value(i), derivative(i))
        end do
        status = 0
    end subroutine values_obl_rad2_cv_array

    pure subroutine values_obl_cv_seq(m, n, c, values, status)
        !! Evaluate existing obl_cv_seq with native conventions.
        !! Successful result count = max(0,n-m+1), with degrees m through n.
        !! @dimension count = size(values)
        !! @require count >= 0
        integer, intent(in) :: m !! spheroidal order; ABI range -32766..32766
        integer, intent(in) :: n !! degree; ABI range -32766..32766
        real(dp), intent(in) :: c !! finite real spheroidal parameter
        real(dp), allocatable, intent(out) :: values(:) !! shape (count); characteristic values in degree order
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/unsafe integer; native errors retained

        status = 1
        if (m < -32766 .or. m > 32766) return
        if (n < -32766 .or. n > 32766) return
        call native_obl_cv_seq(m, n, c, values, status)
    end subroutine values_obl_cv_seq

end module scifort_spheroidal_values_bridge
