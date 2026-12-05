! SPDX-License-Identifier: MIT
program test_special_values_c_api
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use scifort_kinds, only : dp
    use scifort_airy, only : airye, itairy
    use scifort_bessel_derivatives, only : jvp, yvp, ivp, kvp
    use scifort_bessel_complex, only : jvp_complex, yvp_complex, ivp_complex, kvp_complex
    use scifort_c_api_generated_airy_values
    use scifort_c_api_generated_bessel_derivatives
    use scifort_c_api_generated_complex_bessel_derivatives
    use scifort_airy_values_bridge, only : values_airye_array, values_complex_airye_array
    use scifort_bessel_derivatives_bridge, only : values_jvp_array
    use scifort_complex_bessel_derivatives_bridge, only : complex_bridge => values_jvp_array
    implicit none
    real(dp) :: x(3), v(3), r(3,4), expect(3,4), scalar(4)
    complex(dp) :: z(3), cr(3,4)
    real(c_double) :: pairs(2,3), packed(2,3,4)
    integer(c_int) :: status
    integer :: i
    x = [0.5_dp, 2.0_dp, 4.0_dp]
    v = [0.0_dp, -0.5_dp, 2.3_dp]
    z = cmplx(x, [0.25_dp, -0.5_dp, 1.0_dp], dp)
    pairs(1,:) = real(z,dp)
    pairs(2,:) = aimag(z)
    call airye(x, expect(:,1), expect(:,2), expect(:,3), expect(:,4))
    call scifort_airye_array_f64(3_c_int, x, r(:,1), r(:,2), r(:,3), r(:,4), status)
    call check(status == 0 .and. all(r == expect), 'airye bulk/native')
    call scifort_airye_f64(x(1), scalar(1), scalar(2), scalar(3), scalar(4), status)
    call check(status == 0 .and. all(scalar == expect(1,:)), 'airye scalar/native')
    call itairy(x, expect(:,1), expect(:,2), expect(:,3), expect(:,4))
    call scifort_itairy_array_f64(3_c_int, x, r(:,1), r(:,2), r(:,3), r(:,4), status)
    call check(status == 0 .and. all(r == expect), 'itairy bulk/native')
    call scifort_itairy_f64(x(1), scalar(1), scalar(2), scalar(3), scalar(4), status)
    call check(status == 0 .and. all(scalar == expect(1,:)), 'itairy scalar/native')
    call airye(z, cr(:,1), cr(:,2), cr(:,3), cr(:,4))
    call scifort_complex_airye_array_f64(3_c_int, pairs, &
        packed(:,:,1), packed(:,:,2), packed(:,:,3), packed(:,:,4), status)
    call check(status == 0, 'complex airye status')
    do i = 1, 4
        call check(all(packed(1,:,i) == real(cr(:,i),dp)), 'complex airye real')
        call check(all(packed(2,:,i) == aimag(cr(:,i))), 'complex airye imaginary')
    end do
    expect(:,1) = jvp(v, x, 2)
    call scifort_jvp_array_f64(3_c_int, v, x, 2_c_int, r(:,1), status)
    call check(status == 0 .and. all(r(:,1) == expect(:,1)), 'jvp bulk/native')
    call scifort_jvp_f64(v(1), x(1), 2_c_int, scalar(1), status)
    call check(status == 0 .and. scalar(1) == expect(1,1), 'jvp scalar/native')
    cr(:,1) = jvp_complex(v, z, 2)
    call scifort_complex_jvp_array_f64(3_c_int, v, pairs, 2_c_int, packed(:,:,1), status)
    call check(status == 0, 'jvp complex status')
    call check(all(packed(1,:,1) == real(cr(:,1),dp)), 'jvp complex real')
    call check(all(packed(2,:,1) == aimag(cr(:,1))), 'jvp complex imaginary')
    expect(:,1) = yvp(v, x, 2)
    call scifort_yvp_array_f64(3_c_int, v, x, 2_c_int, r(:,1), status)
    call check(status == 0 .and. all(r(:,1) == expect(:,1)), 'yvp bulk/native')
    call scifort_yvp_f64(v(1), x(1), 2_c_int, scalar(1), status)
    call check(status == 0 .and. scalar(1) == expect(1,1), 'yvp scalar/native')
    cr(:,1) = yvp_complex(v, z, 2)
    call scifort_complex_yvp_array_f64(3_c_int, v, pairs, 2_c_int, packed(:,:,1), status)
    call check(status == 0, 'yvp complex status')
    call check(all(packed(1,:,1) == real(cr(:,1),dp)), 'yvp complex real')
    call check(all(packed(2,:,1) == aimag(cr(:,1))), 'yvp complex imaginary')
    expect(:,1) = ivp(v, x, 2)
    call scifort_ivp_array_f64(3_c_int, v, x, 2_c_int, r(:,1), status)
    call check(status == 0 .and. all(r(:,1) == expect(:,1)), 'ivp bulk/native')
    call scifort_ivp_f64(v(1), x(1), 2_c_int, scalar(1), status)
    call check(status == 0 .and. scalar(1) == expect(1,1), 'ivp scalar/native')
    cr(:,1) = ivp_complex(v, z, 2)
    call scifort_complex_ivp_array_f64(3_c_int, v, pairs, 2_c_int, packed(:,:,1), status)
    call check(status == 0, 'ivp complex status')
    call check(all(packed(1,:,1) == real(cr(:,1),dp)), 'ivp complex real')
    call check(all(packed(2,:,1) == aimag(cr(:,1))), 'ivp complex imaginary')
    expect(:,1) = kvp(v, x, 2)
    call scifort_kvp_array_f64(3_c_int, v, x, 2_c_int, r(:,1), status)
    call check(status == 0 .and. all(r(:,1) == expect(:,1)), 'kvp bulk/native')
    call scifort_kvp_f64(v(1), x(1), 2_c_int, scalar(1), status)
    call check(status == 0 .and. scalar(1) == expect(1,1), 'kvp scalar/native')
    cr(:,1) = kvp_complex(v, z, 2)
    call scifort_complex_kvp_array_f64(3_c_int, v, pairs, 2_c_int, packed(:,:,1), status)
    call check(status == 0, 'kvp complex status')
    call check(all(packed(1,:,1) == real(cr(:,1),dp)), 'kvp complex real')
    call check(all(packed(2,:,1) == aimag(cr(:,1))), 'kvp complex imaginary')
    r = 99.0_dp
    cr = cmplx(99.0_dp,0.0_dp,dp)
    call values_airye_array(x, r(:2,1), r(:,2), r(:,3), r(:,4), status)
    call check(status == 1 .and. all(r == 99.0_dp), 'Airy mismatch preserves buffers')
    call values_complex_airye_array(z, cr(:2,1), cr(:,2), cr(:,3), cr(:,4), status)
    call check(status == 1 .and. all(cr == cmplx(99.0_dp,0.0_dp,dp)), 'complex Airy mismatch')
    call values_jvp_array(v(:2), x, 1, r(:,1), status)
    call check(status == 1 .and. all(r == 99.0_dp), 'Bessel mismatch preserves buffers')
    call complex_bridge(v, z, 1, cr(:2,1), status)
    call check(status == 1 .and. all(cr == cmplx(99.0_dp,0.0_dp,dp)), 'complex Bessel mismatch')
    call scifort_jvp_array_f64(3_c_int, v, x, huge(0_c_int), r(:,1), status)
    call check(status == 1 .and. all(r == 99.0_dp), 'counter overflow rejected')
    call scifort_jvp_array_f64(-1_c_int, v, x, 1_c_int, r(:,1), status)
    call check(status == 1 .and. all(r == 99.0_dp), 'negative extent rejected')
    call scifort_jvp_array_f64(3_c_int, v, x, -1_c_int, r(:,1), status)
    call check(status == 0 .and. all(ieee_is_nan(r(:,1))), 'negative derivative native NaNs')
    print '(a)', 'test_special_values_c_api: PASS'
contains
    subroutine check(condition, label)
        logical, intent(in) :: condition !! required assertion
        character(*), intent(in) :: label !! assertion description
        if (.not. condition) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_special_values_c_api
