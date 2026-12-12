! SPDX-License-Identifier: MIT
program test_signal_analog_foreign
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_signal_analog, only : native_roots => polynomial_roots
    use scifort_c_api_generated_signal_analog, only : scifort_signal_analog_polynomial_roots
    implicit none
    complex(dp), allocatable :: roots(:)
    logical :: ok
    real(c_double) :: coefficients(2,3), copied_roots(2,2)
    real(dp) :: nan, inf
    integer(c_int) :: success, used, status

    call native_roots(cmplx([1.0_dp,3.0_dp,2.0_dp],0.0_dp,dp), roots, ok)
    call check(ok .and. size(roots) == 2, 'native ordinary roots')
    coefficients(1,:) = [1.0_c_double,3.0_c_double,2.0_c_double]
    coefficients(2,:) = 0.0_c_double
    call c_roots(3_c_int)
    call check(status == 0 .and. success == 1 .and. used == 2, 'C ordinary metadata')
    call check(all(cmplx(copied_roots(1,:),copied_roots(2,:),dp) == roots), 'native/C roots agree')
    call check(all(abs(roots**2+3.0_dp*roots+2.0_dp) < 1.0e-13_dp), 'ordinary root residual')

    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    call native_roots([cmplx(1.0_dp,0.0_dp,dp),cmplx(nan,0.0_dp,dp)],roots,ok)
    call check(.not. ok .and. size(roots) == 0, 'native NaN rejected')
    coefficients(1,2) = nan
    call c_roots(2_c_int)
    call check(status == 0 .and. success == 0 .and. used == 0, 'C NaN numerical failure')
    coefficients(1,2) = inf
    call c_roots(2_c_int)
    call check(status == 0 .and. success == 0 .and. used == 0, 'C infinity numerical failure')
    call native_roots([cmplx(1.0_dp,0.0_dp,dp),cmplx(0.0_dp,inf,dp)],roots,ok)
    call check(.not. ok .and. size(roots) == 0, 'native imaginary infinity rejected')
    call native_roots([complex(dp) ::],roots,ok)
    call check(.not. ok .and. size(roots) == 0, 'empty coefficients')
    call native_roots(cmplx([0.0_dp,0.0_dp],0.0_dp,dp),roots,ok)
    call check(ok .and. size(roots) == 0, 'zero polynomial convention')
    print '(a)', 'test_signal_analog_foreign: PASS'
contains
    subroutine c_roots(n)
        integer(c_int), intent(in) :: n !! active coefficient count, 2 or 3
        call scifort_signal_analog_polynomial_roots(n_c1=n, n_roots1=2_c_int, &
            c=coefficients, roots=copied_roots, ok=success, roots_used1=used, status=status)
    end subroutine c_roots

    subroutine check(condition,message)
        logical, intent(in) :: condition !! true when the tested contract holds
        character(*), intent(in) :: message !! assertion description
        if (.not. condition) then
            print '(a)', 'FAIL: '//message
            error stop 1
        end if
    end subroutine check
end program test_signal_analog_foreign
