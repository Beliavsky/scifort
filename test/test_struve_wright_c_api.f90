! SPDX-License-Identifier: MIT
program test_struve_wright_c_api
    use scifort_kinds, only : dp
    use scifort_struve
    use scifort_wright_bessel
    use scifort_bessel_misc
    use scifort_c_api_generated_struve_values
    use scifort_c_api_generated_wright_bessel_values
    use scifort_c_api_generated_bessel_misc_values
    implicit none
    real(dp) :: value, bulk(2), values(3), derivatives(3)
    real(dp), allocatable :: expected(:), expected_derivatives(:)
    integer :: status

    call scifort_struve_f64(0.3_dp, 2.0_dp, value, status)
    call check(status == 0 .and. value == struve(0.3_dp, 2.0_dp))
    call scifort_struve_array_f64(2, [0.3_dp,0.3_dp], [2.0_dp,2.0_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_modstruve_f64(0.3_dp, 2.0_dp, value, status)
    call check(status == 0 .and. value == modstruve(0.3_dp, 2.0_dp))
    call scifort_modstruve_array_f64(2, [0.3_dp,0.3_dp], [2.0_dp,2.0_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_itstruve0_f64(2.0_dp, value, status)
    call check(status == 0 .and. value == itstruve0(2.0_dp))
    call scifort_itstruve0_array_f64(2, [2.0_dp,2.0_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_it2struve0_f64(2.0_dp, value, status)
    call check(status == 0 .and. value == it2struve0(2.0_dp))
    call scifort_it2struve0_array_f64(2, [2.0_dp,2.0_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_itmodstruve0_f64(2.0_dp, value, status)
    call check(status == 0 .and. value == itmodstruve0(2.0_dp))
    call scifort_itmodstruve0_array_f64(2, [2.0_dp,2.0_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_wright_bessel_f64(1.5_dp, 1.1_dp, 2.5_dp, value, status)
    call check(status == 0 .and. value == wright_bessel(1.5_dp, 1.1_dp, 2.5_dp))
    call scifort_wright_bessel_array_f64(2, [1.5_dp,1.5_dp], [1.1_dp,1.1_dp], [2.5_dp,2.5_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_log_wright_bessel_f64(1.5_dp, 1.1_dp, 2.5_dp, value, status)
    call check(status == 0 .and. value == log_wright_bessel(1.5_dp, 1.1_dp, 2.5_dp))
    call scifort_log_wright_bessel_array_f64(2, [1.5_dp,1.5_dp], [1.1_dp,1.1_dp], [2.5_dp,2.5_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call scifort_besselpoly_f64(1.0_dp, 1.0_dp, 1.0_dp, value, status)
    call check(status == 0 .and. value == besselpoly(1.0_dp, 1.0_dp, 1.0_dp))
    call scifort_besselpoly_array_f64(2, [1.0_dp,1.0_dp], [1.0_dp,1.0_dp], [1.0_dp,1.0_dp], bulk, status)
    call check(status == 0 .and. all(bulk == value))
    call lmbda(2.3_dp,2.0_dp,expected,expected_derivatives,status)
    call scifort_lmbda_f64(3,2.3_dp,2.0_dp,values,derivatives,status)
    call check(status == 0 .and. all(values == expected))
    call check(all(derivatives == expected_derivatives))
    print '(a)', 'test_struve_wright_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! required assertion
        if (.not. condition) error stop 'native/C Struve or Wright disagreement'
    end subroutine check
end program test_struve_wright_c_api
