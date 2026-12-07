! SPDX-License-Identifier: MIT
program test_elementary_spence_c_api
    use scifort_kinds, only : dp
    use scifort_complex_elementary
    use scifort_spence
    use scifort_c_api_generated_complex_elementary_values
    use scifort_c_api_generated_complex_spence_values
    use scifort_c_api_generated_spence_values
    use scifort_complex_elementary_values_bridge, only : values_xlogy_array
    implicit none
    complex(dp) :: z, expected, output(1)
    real(dp) :: value(2,2), real_value, real_bulk(2)
    integer :: status
    z = cmplx(0.5_dp,0.25_dp,kind=dp)
    expected = ndtr_complex(z)
    call scifort_complex_ndtr_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_ndtr_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = log_ndtr_complex(z)
    call scifort_complex_log_ndtr_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_log_ndtr_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = expm1_complex(z)
    call scifort_complex_expm1_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_expm1_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = log1p_complex(z)
    call scifort_complex_log1p_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_log1p_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = spence(z)
    call scifort_complex_spence_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_spence_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = xlogy_complex(z, z)
    call scifort_complex_xlogy_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_xlogy_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = xlog1py_complex(z, z)
    call scifort_complex_xlog1py_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_xlog1py_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call scifort_spence_f64(0.5_dp,real_value,status)
    call check(status == 0 .and. real_value == spence(0.5_dp))
    call scifort_spence_array_f64(2,[0.5_dp,0.5_dp],real_bulk,status)
    call check(status == 0 .and. all(real_bulk == real_value))
    call values_xlogy_array([z,z],[z],output,status)
    call check(status == 1)
    print '(a)', 'test_elementary_spence_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! required assertion
        if (.not. condition) error stop 'native/C elementary or Spence disagreement'
    end subroutine check
end program test_elementary_spence_c_api
