! SPDX-License-Identifier: MIT
program test_gamma_zeta_c_api
    use, intrinsic :: iso_c_binding, only : c_int
    use scifort_kinds, only : dp
    use scifort_gamma_family
    use scifort_complex_digamma
    use scifort_zeta
    use scifort_c_api_generated_complex_gamma_values
    use scifort_c_api_generated_complex_digamma_values
    use scifort_c_api_generated_complex_zeta_values
    use scifort_complex_gamma_values_bridge, only : values_gamma_array
    implicit none
    complex(dp) :: z, expected, native_output(1)
    real(dp) :: value(2,2)
    integer(c_int) :: status
    integer :: native_status
    z = cmplx(0.5_dp,0.25_dp,kind=dp)
    expected = gamma(z)
    call scifort_complex_gamma_f64( &
        1, reshape([real(z,dp),aimag(z)],[2,1]), value(:,1:1), status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_gamma_array_f64( &
        2, reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), value, status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = loggamma(z)
    call scifort_complex_loggamma_f64( &
        1, reshape([real(z,dp),aimag(z)],[2,1]), value(:,1:1), status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_loggamma_array_f64( &
        2, reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), value, status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = rgamma(z)
    call scifort_complex_rgamma_f64( &
        1, reshape([real(z,dp),aimag(z)],[2,1]), value(:,1:1), status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_rgamma_array_f64( &
        2, reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), value, status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = digamma_complex(z)
    call scifort_complex_digamma_f64( &
        1, reshape([real(z,dp),aimag(z)],[2,1]), value(:,1:1), status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_digamma_array_f64( &
        2, reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), value, status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = psi_complex(z)
    call scifort_complex_psi_f64( &
        1, reshape([real(z,dp),aimag(z)],[2,1]), value(:,1:1), status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_psi_array_f64( &
        2, reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), value, status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = zeta(z)
    call scifort_complex_zeta_f64( &
        1, reshape([real(z,dp),aimag(z)],[2,1]), value(:,1:1), status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_zeta_array_f64( &
        2, reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), value, status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    value = 91.0_dp
    call scifort_complex_gamma_f64(2,reshape([1.0_dp,0.0_dp,2.0_dp,0.0_dp],[2,2]),value,status)
    call check(status == 1 .and. all(value == 91.0_dp))
    call values_gamma_array([z,z],native_output,native_status)
    call check(native_status == 1)
    print '(a)', 'test_gamma_zeta_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! required assertion
        if (.not. condition) error stop 'native/C gamma or zeta disagreement'
    end subroutine check
end program test_gamma_zeta_c_api
