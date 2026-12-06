! SPDX-License-Identifier: MIT
program test_cylindrical_values_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_bessel_complex
    use scifort_hankel
    use scifort_c_api_generated_complex_bessel_values
    use scifort_complex_bessel_values_bridge, only : co_jn_array => values_jn_array
    use scifort_complex_bessel_values_bridge, only : co_jv_array => values_jv_array
    use scifort_complex_bessel_values_bridge, only : co_jve_array => values_jve_array
    use scifort_complex_bessel_values_bridge, only : co_yv_array => values_yv_array
    use scifort_complex_bessel_values_bridge, only : co_yve_array => values_yve_array
    use scifort_complex_bessel_values_bridge, only : co_iv_array => values_iv_array
    use scifort_complex_bessel_values_bridge, only : co_ive_array => values_ive_array
    use scifort_complex_bessel_values_bridge, only : co_kv_array => values_kv_array
    use scifort_complex_bessel_values_bridge, only : co_kve_array => values_kve_array
    use scifort_c_api_generated_hankel_values
    use scifort_hankel_values_bridge, only : ha_hankel1_array => values_hankel1_array
    use scifort_hankel_values_bridge, only : ha_hankel1e_array => values_hankel1e_array
    use scifort_hankel_values_bridge, only : ha_hankel2_array => values_hankel2_array
    use scifort_hankel_values_bridge, only : ha_hankel2e_array => values_hankel2e_array
    use scifort_hankel_values_bridge, only : ha_h1vp_array => values_h1vp_array
    use scifort_hankel_values_bridge, only : ha_h2vp_array => values_h2vp_array
    use scifort_c_api_generated_complex_hankel_values
    use scifort_complex_hankel_values_bridge, only : co_hankel1_array => values_hankel1_array
    use scifort_complex_hankel_values_bridge, only : co_hankel1e_array => values_hankel1e_array
    use scifort_complex_hankel_values_bridge, only : co_hankel2_array => values_hankel2_array
    use scifort_complex_hankel_values_bridge, only : co_hankel2e_array => values_hankel2e_array
    use scifort_complex_hankel_values_bridge, only : co_h1vp_array => values_h1vp_array
    use scifort_complex_hankel_values_bridge, only : co_h2vp_array => values_h2vp_array
    implicit none
    real(dp) :: v(4), x(4), nan_value, inf_value
    complex(dp) :: z(4), expected(4), sentinels(4)
    real(c_double) :: pairs(2,4), packed(2,4)
    integer(c_int) :: status
    integer :: scenario
    nan_value = ieee_value(0.0_dp, ieee_quiet_nan)
    inf_value = ieee_value(0.0_dp, ieee_positive_inf)
    do scenario = 1, 2
        v = [0.0_dp, -0.5_dp, 2.3_dp, 1.25_dp]
        x = [2.0_dp, 0.5_dp, -2.0_dp, -3.0_dp]
        z = cmplx(x, [1.0_dp, -3.0_dp, 1.0_dp, -1.0_dp], dp)
        if (scenario == 2) then
            v(2) = nan_value
            x(1:3) = [0.0_dp, 1.0_dp, inf_value]
            z(1:3) = cmplx(x(1:3),0.0_dp,dp)
        end if
        pairs(1,:) = real(z,dp)
        pairs(2,:) = aimag(z)
        expected = jn_complex(v, z)
        call scifort_complex_jn_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values jn status')
        call check_packed(packed, expected)
        expected = jv_complex(v, z)
        call scifort_complex_jv_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values jv status')
        call check_packed(packed, expected)
        expected = jve_complex(v, z)
        call scifort_complex_jve_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values jve status')
        call check_packed(packed, expected)
        expected = yv_complex(v, z)
        call scifort_complex_yv_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values yv status')
        call check_packed(packed, expected)
        expected = yve_complex(v, z)
        call scifort_complex_yve_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values yve status')
        call check_packed(packed, expected)
        expected = iv_complex(v, z)
        call scifort_complex_iv_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values iv status')
        call check_packed(packed, expected)
        expected = ive_complex(v, z)
        call scifort_complex_ive_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values ive status')
        call check_packed(packed, expected)
        expected = kv_complex(v, z)
        call scifort_complex_kv_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values kv status')
        call check_packed(packed, expected)
        expected = kve_complex(v, z)
        call scifort_complex_kve_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_bessel_values kve status')
        call check_packed(packed, expected)
        expected = hankel1(v, x)
        call scifort_hankel1_array_f64(4_c_int, v, x, packed, status)
        call check(status == 0, 'hankel_values hankel1 status')
        call check_packed(packed, expected)
        expected = hankel1e(v, x)
        call scifort_hankel1e_array_f64(4_c_int, v, x, packed, status)
        call check(status == 0, 'hankel_values hankel1e status')
        call check_packed(packed, expected)
        expected = hankel2(v, x)
        call scifort_hankel2_array_f64(4_c_int, v, x, packed, status)
        call check(status == 0, 'hankel_values hankel2 status')
        call check_packed(packed, expected)
        expected = hankel2e(v, x)
        call scifort_hankel2e_array_f64(4_c_int, v, x, packed, status)
        call check(status == 0, 'hankel_values hankel2e status')
        call check_packed(packed, expected)
        expected = h1vp(v, x, 2)
        call scifort_h1vp_array_f64(4_c_int, v, x, 2_c_int, packed, status)
        call check(status == 0, 'hankel_values h1vp status')
        call check_packed(packed, expected)
        expected = h2vp(v, x, 2)
        call scifort_h2vp_array_f64(4_c_int, v, x, 2_c_int, packed, status)
        call check(status == 0, 'hankel_values h2vp status')
        call check_packed(packed, expected)
        expected = hankel1(v, z)
        call scifort_complex_hankel1_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_hankel_values hankel1 status')
        call check_packed(packed, expected)
        expected = hankel1e(v, z)
        call scifort_complex_hankel1e_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_hankel_values hankel1e status')
        call check_packed(packed, expected)
        expected = hankel2(v, z)
        call scifort_complex_hankel2_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_hankel_values hankel2 status')
        call check_packed(packed, expected)
        expected = hankel2e(v, z)
        call scifort_complex_hankel2e_array_f64(4_c_int, v, pairs, packed, status)
        call check(status == 0, 'complex_hankel_values hankel2e status')
        call check_packed(packed, expected)
        expected = h1vp(v, z, 2)
        call scifort_complex_h1vp_array_f64(4_c_int, v, pairs, 2_c_int, packed, status)
        call check(status == 0, 'complex_hankel_values h1vp status')
        call check_packed(packed, expected)
        expected = h2vp(v, z, 2)
        call scifort_complex_h2vp_array_f64(4_c_int, v, pairs, 2_c_int, packed, status)
        call check(status == 0, 'complex_hankel_values h2vp status')
        call check_packed(packed, expected)
    end do
    packed = 99.0_c_double
    call scifort_complex_jn_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_jn_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_jn_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_jv_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_jv_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_jv_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_jve_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_jve_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_jve_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_yv_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_yv_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_yv_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_yve_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_yve_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_yve_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_iv_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_iv_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_iv_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_ive_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_ive_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_ive_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_kv_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_kv_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_kv_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_kve_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_kve_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_kve_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_hankel1_array_f64(-1_c_int, v, x, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_hankel1_array_f64(0_c_int, v, x, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call ha_hankel1_array(v(:3), x, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_hankel1e_array_f64(-1_c_int, v, x, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_hankel1e_array_f64(0_c_int, v, x, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call ha_hankel1e_array(v(:3), x, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_hankel2_array_f64(-1_c_int, v, x, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_hankel2_array_f64(0_c_int, v, x, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call ha_hankel2_array(v(:3), x, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_hankel2e_array_f64(-1_c_int, v, x, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_hankel2e_array_f64(0_c_int, v, x, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call ha_hankel2e_array(v(:3), x, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_h1vp_array_f64(-1_c_int, v, x, 1_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_h1vp_array_f64(0_c_int, v, x, 1_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call ha_h1vp_array(v(:3), x, 1, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    call scifort_h1vp_array_f64(4_c_int, v, x, huge(0_c_int), packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'derivative counter guard')
    packed = 99.0_c_double
    call scifort_h2vp_array_f64(-1_c_int, v, x, 1_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_h2vp_array_f64(0_c_int, v, x, 1_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call ha_h2vp_array(v(:3), x, 1, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    call scifort_h2vp_array_f64(4_c_int, v, x, huge(0_c_int), packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'derivative counter guard')
    packed = 99.0_c_double
    call scifort_complex_hankel1_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_hankel1_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_hankel1_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_hankel1e_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_hankel1e_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_hankel1e_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_hankel2_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_hankel2_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_hankel2_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_hankel2e_array_f64(-1_c_int, v, pairs, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_hankel2e_array_f64(0_c_int, v, pairs, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_hankel2e_array(v(:3), z, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    packed = 99.0_c_double
    call scifort_complex_h1vp_array_f64(-1_c_int, v, pairs, 1_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_h1vp_array_f64(0_c_int, v, pairs, 1_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_h1vp_array(v(:3), z, 1, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    call scifort_complex_h1vp_array_f64(4_c_int, v, pairs, huge(0_c_int), packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'derivative counter guard')
    packed = 99.0_c_double
    call scifort_complex_h2vp_array_f64(-1_c_int, v, pairs, 1_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'negative extent preserves output')
    call scifort_complex_h2vp_array_f64(0_c_int, v, pairs, 1_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty call preserves storage')
    sentinels = cmplx(99.0_dp,0.0_dp,dp)
    call co_h2vp_array(v(:3), z, 1, sentinels, status)
    call check(status == 1 .and. all(sentinels == 99.0_dp), 'native shape guard preserves output')
    call scifort_complex_h2vp_array_f64(4_c_int, v, pairs, huge(0_c_int), packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'derivative counter guard')
    print '(a)', 'test_cylindrical_values_c_api: PASS'
contains
    elemental logical function same(a, b) result(equal)
        real(dp), intent(in) :: a !! transported component
        real(dp), intent(in) :: b !! native component
        equal = (a == b) .or. (ieee_is_nan(a) .and. ieee_is_nan(b))
    end function same
    subroutine check_packed(packed_values, native_values)
        !! n = size(native_values) >= 0; packed_values has shape (2,n).
        real(c_double), intent(in) :: packed_values(:,:) !! shape (2,n); interleaved result components
        complex(dp), intent(in) :: native_values(:) !! shape (n); native reference values
        call check(all(same(packed_values(1,:),real(native_values,dp))), 'real/native components')
        call check(all(same(packed_values(2,:),aimag(native_values))), 'imaginary/native components')
    end subroutine check_packed
    subroutine check(condition, label)
        logical, intent(in) :: condition !! required assertion
        character(*), intent(in) :: label !! assertion description
        if (.not. condition) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_cylindrical_values_c_api
