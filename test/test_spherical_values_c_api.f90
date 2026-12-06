! SPDX-License-Identifier: MIT
program test_spherical_values_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_spherical_bessel
    use scifort_spherical_bessel_complex
    use scifort_c_api_generated_spherical_bessel_values
    use scifort_c_api_generated_complex_spherical_bessel_values
    use scifort_c_api_generated_riccati_bessel
    use scifort_spherical_bessel_values_bridge, only : real_bridge => values_spherical_jn_array
    use scifort_complex_spherical_bessel_values_bridge, only : complex_bridge => values_spherical_jn_array
    implicit none
    integer(c_int) :: n(4), status, flag
    real(dp) :: x(4), actual(4), expected(4), scalar, derivs(4), nan_value
    real(c_double) :: pairs(2,4), packed(2,4)
    complex(dp) :: z(4), reference(4), sentinel(4)
    real(dp), allocatable :: roots(:), derivatives(:)
    integer :: i
    n = [0, 1, 3, 6]
    x = [0.5_dp, 2.0_dp, -2.0_dp, 8.0_dp]
    z = cmplx(x, [0.2_dp, -0.5_dp, 1.0_dp, 1.0_dp],dp)
    pairs(1,:) = real(z,dp)
    pairs(2,:) = aimag(z)
    nan_value = ieee_value(0.0_dp, ieee_quiet_nan)
    do flag = 0, 1
        expected = spherical_jn(n, x, flag == 1)
        call scifort_spherical_jn_array_f64(4_c_int, n, x, flag, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'real bulk/native')
        do i = 1, 4
            call scifort_spherical_jn_f64(n(i), x(i), flag, scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'real scalar/native')
        end do
        reference = spherical_jn_complex(n, z, flag == 1)
        call scifort_complex_spherical_jn_array_f64(4_c_int, n, pairs, flag, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        expected = spherical_yn(n, x, flag == 1)
        call scifort_spherical_yn_array_f64(4_c_int, n, x, flag, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'real bulk/native')
        do i = 1, 4
            call scifort_spherical_yn_f64(n(i), x(i), flag, scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'real scalar/native')
        end do
        reference = spherical_yn_complex(n, z, flag == 1)
        call scifort_complex_spherical_yn_array_f64(4_c_int, n, pairs, flag, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        expected = spherical_in(n, x, flag == 1)
        call scifort_spherical_in_array_f64(4_c_int, n, x, flag, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'real bulk/native')
        do i = 1, 4
            call scifort_spherical_in_f64(n(i), x(i), flag, scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'real scalar/native')
        end do
        reference = spherical_in_complex(n, z, flag == 1)
        call scifort_complex_spherical_in_array_f64(4_c_int, n, pairs, flag, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        expected = spherical_kn(n, x, flag == 1)
        call scifort_spherical_kn_array_f64(4_c_int, n, x, flag, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'real bulk/native')
        do i = 1, 4
            call scifort_spherical_kn_f64(n(i), x(i), flag, scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'real scalar/native')
        end do
        reference = spherical_kn_complex(n, z, flag == 1)
        call scifort_complex_spherical_kn_array_f64(4_c_int, n, pairs, flag, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
    end do
    call riccati_jn(3, 2.0_dp, roots, derivatives, status)
    call scifort_riccati_jn_f64(4_c_int, 3_c_int, 2.0_dp, actual, derivs, status)
    call check(status == 0 .and. all(same(actual,roots)), 'Riccati zero-based value transport')
    call check(all(same(derivs,derivatives)), 'Riccati zero-based derivative transport')
    actual = 99.0_dp
    derivs = 99.0_dp
    call scifort_riccati_jn_f64(3_c_int, 3_c_int, 2.0_dp, actual, derivs, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. all(derivs == 99.0_dp), 'Riccati mismatch')
    call scifort_riccati_jn_f64(4_c_int, 3_c_int, nan_value, actual, derivs, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. all(derivs == 99.0_dp), 'native error buffers')
    call riccati_yn(3, 2.0_dp, roots, derivatives, status)
    call scifort_riccati_yn_f64(4_c_int, 3_c_int, 2.0_dp, actual, derivs, status)
    call check(status == 0 .and. all(same(actual,roots)), 'Riccati zero-based value transport')
    call check(all(same(derivs,derivatives)), 'Riccati zero-based derivative transport')
    actual = 99.0_dp
    derivs = 99.0_dp
    call scifort_riccati_yn_f64(3_c_int, 3_c_int, 2.0_dp, actual, derivs, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. all(derivs == 99.0_dp), 'Riccati mismatch')
    call scifort_riccati_yn_f64(4_c_int, 3_c_int, nan_value, actual, derivs, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. all(derivs == 99.0_dp), 'native error buffers')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_spherical_jn_array_f64(-1_c_int, n, x, 0_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'negative extent')
    call scifort_spherical_jn_array_f64(4_c_int, n, x, 2_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'invalid flag')
    call scifort_complex_spherical_jn_array_f64(4_c_int, n, pairs, 2_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'complex invalid flag')
    call scifort_spherical_jn_array_f64(0_c_int, n, x, 0_c_int, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp), 'empty real call')
    call scifort_complex_spherical_jn_array_f64(0_c_int, n, pairs, 0_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty complex call')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_spherical_yn_array_f64(-1_c_int, n, x, 0_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'negative extent')
    call scifort_spherical_yn_array_f64(4_c_int, n, x, 2_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'invalid flag')
    call scifort_complex_spherical_yn_array_f64(4_c_int, n, pairs, 2_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'complex invalid flag')
    call scifort_spherical_yn_array_f64(0_c_int, n, x, 0_c_int, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp), 'empty real call')
    call scifort_complex_spherical_yn_array_f64(0_c_int, n, pairs, 0_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty complex call')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_spherical_in_array_f64(-1_c_int, n, x, 0_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'negative extent')
    call scifort_spherical_in_array_f64(4_c_int, n, x, 2_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'invalid flag')
    call scifort_complex_spherical_in_array_f64(4_c_int, n, pairs, 2_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'complex invalid flag')
    call scifort_spherical_in_array_f64(0_c_int, n, x, 0_c_int, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp), 'empty real call')
    call scifort_complex_spherical_in_array_f64(0_c_int, n, pairs, 0_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty complex call')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_spherical_kn_array_f64(-1_c_int, n, x, 0_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'negative extent')
    call scifort_spherical_kn_array_f64(4_c_int, n, x, 2_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'invalid flag')
    call scifort_complex_spherical_kn_array_f64(4_c_int, n, pairs, 2_c_int, packed, status)
    call check(status == 1 .and. all(packed == 99.0_c_double), 'complex invalid flag')
    call scifort_spherical_kn_array_f64(0_c_int, n, x, 0_c_int, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp), 'empty real call')
    call scifort_complex_spherical_kn_array_f64(0_c_int, n, pairs, 0_c_int, packed, status)
    call check(status == 0 .and. all(packed == 99.0_c_double), 'empty complex call')
    n(1) = 1073741824_c_int
    call scifort_spherical_jn_array_f64(4_c_int, n, x, 0_c_int, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'unsafe order guard')
    n(1) = -1
    call scifort_spherical_jn_array_f64(4_c_int, n, x, 0_c_int, actual, status)
    call check(status == 0 .and. ieee_is_nan(actual(1)), 'negative native order NaN')
    actual = 99.0_dp
    call real_bridge(n(:3), x, .false., actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native real shape guard')
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call complex_bridge(n, z, .false., sentinel(:3), status)
    call check(status == 1 .and. all(sentinel == 99.0_dp), 'native complex shape guard')
    print '(a)', 'test_spherical_values_c_api: PASS'
contains
    elemental logical function same(a, b) result(equal)
        real(dp), intent(in) :: a !! transported component
        real(dp), intent(in) :: b !! native component
        equal = (a == b) .or. (ieee_is_nan(a) .and. ieee_is_nan(b))
    end function same
    subroutine check(condition, label)
        logical, intent(in) :: condition !! required assertion
        character(*), intent(in) :: label !! assertion description
        if (.not. condition) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_spherical_values_c_api
