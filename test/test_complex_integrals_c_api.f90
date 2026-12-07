! SPDX-License-Identifier: MIT
program test_complex_integrals_c_api
    use scifort_kinds, only : dp
    use scifort_faddeeva
    use scifort_complex_exponential_integrals
    use scifort_complex_sine_integrals
    use scifort_c_api_generated_complex_error_values
    use scifort_c_api_generated_complex_exponential_values
    use scifort_c_api_generated_complex_sine_values
    implicit none
    complex(dp) :: z, expected, second
    real(dp) :: value(2,2), other(2,2), real_value, real_bulk(2)
    integer :: status
    z = cmplx(0.5_dp,0.25_dp,kind=dp)
    expected = wofz(z)
    call scifort_complex_wofz_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_wofz_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = erf_complex(z)
    call scifort_complex_erf_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_erf_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = erfc_complex(z)
    call scifort_complex_erfc_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_erfc_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = erfcx_complex(z)
    call scifort_complex_erfcx_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_erfcx_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = erfi_complex(z)
    call scifort_complex_erfi_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_erfi_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = dawsn_complex(z)
    call scifort_complex_dawsn_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_dawsn_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call fresnel_complex(z, expected, second)
    call scifort_complex_fresnel_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        other(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call scifort_complex_fresnel_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        other, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call check(cmplx(other(1,2),other(2,2),kind=dp) == second)
    call modfresnelp(0.5_dp, expected, second)
    call scifort_complex_modfresnelp_f64( &
        1, &
        0.5_dp, &
        value(:,1:1), &
        other(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call scifort_complex_modfresnelp_array_f64( &
        2, &
        [0.5_dp,0.5_dp], &
        value, &
        other, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call check(cmplx(other(1,2),other(2,2),kind=dp) == second)
    call modfresnelm(0.5_dp, expected, second)
    call scifort_complex_modfresnelm_f64( &
        1, &
        0.5_dp, &
        value(:,1:1), &
        other(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call scifort_complex_modfresnelm_array_f64( &
        2, &
        [0.5_dp,0.5_dp], &
        value, &
        other, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call check(cmplx(other(1,2),other(2,2),kind=dp) == second)
    call scifort_complex_voigt_profile_f64( &
        0.5_dp, &
        0.5_dp, &
        0.5_dp, &
        real_value, &
        status)
    call check(status == 0)
    call check(real_value == voigt_profile(0.5_dp,0.5_dp,0.5_dp))
    call scifort_complex_voigt_profile_array_f64( &
        2, &
        [0.5_dp,0.5_dp], &
        [0.5_dp,0.5_dp], &
        [0.5_dp,0.5_dp], &
        real_bulk, &
        status)
    call check(status == 0)
    call check(all(real_bulk == voigt_profile(0.5_dp,0.5_dp,0.5_dp)))
    expected = exp1_complex(z)
    call scifort_complex_exp1_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_exp1_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    expected = expi_complex(z)
    call scifort_complex_expi_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call scifort_complex_expi_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call sici_complex(z, expected, second)
    call scifort_complex_sici_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        other(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call scifort_complex_sici_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        other, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call check(cmplx(other(1,2),other(2,2),kind=dp) == second)
    call shichi_complex(z, expected, second)
    call scifort_complex_shichi_f64( &
        1, &
        reshape([real(z,dp),aimag(z)],[2,1]), &
        value(:,1:1), &
        other(:,1:1), &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call scifort_complex_shichi_array_f64( &
        2, &
        reshape([real(z,dp),aimag(z),real(z,dp),aimag(z)],[2,2]), &
        value, &
        other, &
        status)
    call check(status == 0)
    call check(cmplx(value(1,1),value(2,1),kind=dp) == expected)
    call check(cmplx(value(1,2),value(2,2),kind=dp) == expected)
    call check(cmplx(other(1,1),other(2,1),kind=dp) == second)
    call check(cmplx(other(1,2),other(2,2),kind=dp) == second)
    value = 91.0_dp
    call scifort_complex_erf_f64(2,reshape([1.0_dp,0.0_dp,2.0_dp,0.0_dp],[2,2]),value,status)
    call check(status == 1 .and. all(value == 91.0_dp))
    print '(a)', 'test_complex_integrals_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! required assertion
        if (.not. condition) error stop 'native/C complex integral disagreement'
    end subroutine check
end program test_complex_integrals_c_api
