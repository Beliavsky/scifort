! SPDX-License-Identifier: MIT
program test_elliptic_values_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_legendre_elliptic
    use scifort_carlson_elliptic
    use scifort_jacobi_elliptic
    use scifort_c_api_generated_legendre_elliptic_values
    use scifort_c_api_generated_carlson_elliptic_values
    use scifort_c_api_generated_complex_carlson_values
    use scifort_c_api_generated_jacobi_elliptic_values
    use scifort_legendre_elliptic_values_bridge, only : le_ellipk_array => values_ellipk_array
    use scifort_legendre_elliptic_values_bridge, only : le_ellipkm1_array => values_ellipkm1_array
    use scifort_legendre_elliptic_values_bridge, only : le_ellipe_array => values_ellipe_array
    use scifort_legendre_elliptic_values_bridge, only : le_ellipkinc_array => values_ellipkinc_array
    use scifort_legendre_elliptic_values_bridge, only : le_ellipeinc_array => values_ellipeinc_array
    use scifort_carlson_elliptic_values_bridge, only : ca_elliprc_array => values_elliprc_array
    use scifort_carlson_elliptic_values_bridge, only : ca_elliprf_array => values_elliprf_array
    use scifort_carlson_elliptic_values_bridge, only : ca_elliprd_array => values_elliprd_array
    use scifort_carlson_elliptic_values_bridge, only : ca_elliprg_array => values_elliprg_array
    use scifort_carlson_elliptic_values_bridge, only : ca_elliprj_array => values_elliprj_array
    use scifort_complex_carlson_values_bridge, only : co_elliprc_array => values_elliprc_array
    use scifort_complex_carlson_values_bridge, only : co_elliprf_array => values_elliprf_array
    use scifort_complex_carlson_values_bridge, only : co_elliprd_array => values_elliprd_array
    use scifort_complex_carlson_values_bridge, only : co_elliprg_array => values_elliprg_array
    use scifort_complex_carlson_values_bridge, only : co_elliprj_array => values_elliprj_array
    use scifort_jacobi_elliptic_values_bridge, only : ja_ellipj_array => values_ellipj_array
    implicit none
    real(dp) :: x(3), y(3), z(3), p(3), m(3), phi(3), u(3)
    real(dp) :: actual(3,4), expected(3,4), scalar(4), nan_value
    complex(dp) :: cx(3), cy(3), cz(3), cp(3), reference(3), sentinel(3)
    real(c_double) :: px(2,3), py(2,3), pz(2,3), pp(2,3), packed(2,3)
    integer(c_int) :: status
    integer :: scenario, i
    nan_value = ieee_value(0.0_dp, ieee_quiet_nan)
    do scenario = 1, 2
        x = [0.5_dp, 1.0_dp, 2.0_dp]
        y = [1.5_dp, 2.0_dp, 3.0_dp]
        z = [2.5_dp, 3.0_dp, 4.0_dp]
        p = [3.5_dp, 4.0_dp, 5.0_dp]
        m = [0.0_dp, 0.5_dp, -2.0_dp]
        phi = [-0.7_dp, 0.3_dp, 5.0_dp]
        u = [-3.0_dp, 0.5_dp, 10.0_dp]
        if (scenario == 2) then
            x = [0.0_dp, nan_value, -1.0_dp]
            y = [0.0_dp, 2.0_dp, 0.0_dp]
            z = [1.0_dp, 3.0_dp, 0.0_dp]
            p = [1.0_dp, 1.0_dp, -1.0_dp]
            m = [1.0_dp, nan_value, 2.0_dp]
        end if
        cx = cmplx(x,0.2_dp,dp)
        px(1,:) = real(cx,dp)
        px(2,:) = aimag(cx)
        cy = cmplx(y,0.2_dp,dp)
        py(1,:) = real(cy,dp)
        py(2,:) = aimag(cy)
        cz = cmplx(z,0.2_dp,dp)
        pz(1,:) = real(cz,dp)
        pz(2,:) = aimag(cz)
        cp = cmplx(p,0.2_dp,dp)
        pp(1,:) = real(cp,dp)
        pp(2,:) = aimag(cp)
        expected(:,1) = ellipk(m)
        do i = 1, 3
            call scifort_ellipk_f64(m(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = ellipk(m)
        call scifort_ellipk_array_f64(3_c_int, m, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = ellipkm1(p)
        do i = 1, 3
            call scifort_ellipkm1_f64(p(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = ellipkm1(p)
        call scifort_ellipkm1_array_f64(3_c_int, p, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = ellipe(m)
        do i = 1, 3
            call scifort_ellipe_f64(m(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = ellipe(m)
        call scifort_ellipe_array_f64(3_c_int, m, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = ellipkinc(phi, m)
        do i = 1, 3
            call scifort_ellipkinc_f64(phi(i), m(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = ellipkinc(phi, m)
        call scifort_ellipkinc_array_f64(3_c_int, phi, m, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = ellipeinc(phi, m)
        do i = 1, 3
            call scifort_ellipeinc_f64(phi(i), m(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = ellipeinc(phi, m)
        call scifort_ellipeinc_array_f64(3_c_int, phi, m, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = elliprc(x, y)
        do i = 1, 3
            call scifort_elliprc_f64(x(i), y(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = elliprc(x, y)
        call scifort_elliprc_array_f64(3_c_int, x, y, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = elliprf(x, y, z)
        do i = 1, 3
            call scifort_elliprf_f64(x(i), y(i), z(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = elliprf(x, y, z)
        call scifort_elliprf_array_f64(3_c_int, x, y, z, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = elliprd(x, y, z)
        do i = 1, 3
            call scifort_elliprd_f64(x(i), y(i), z(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = elliprd(x, y, z)
        call scifort_elliprd_array_f64(3_c_int, x, y, z, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = elliprg(x, y, z)
        do i = 1, 3
            call scifort_elliprg_f64(x(i), y(i), z(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = elliprg(x, y, z)
        call scifort_elliprg_array_f64(3_c_int, x, y, z, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        expected(:,1) = elliprj(x, y, z, p)
        do i = 1, 3
            call scifort_elliprj_f64(x(i), y(i), z(i), p(i), scalar(1), status)
            call check(status == 0 .and. all(same(scalar(1:1), &
                expected(i,1:1))), 'scalar/native')
        end do
        expected(:,1) = elliprj(x, y, z, p)
        call scifort_elliprj_array_f64(3_c_int, x, y, z, p, actual(:,1), status)
        call check(status == 0 .and. all(same(actual(:,1:1), &
            expected(:,1:1))), 'bulk/native')
        reference = elliprc(cx, cy)
        call scifort_complex_elliprc_array_f64(3_c_int, px, py, packed, status)
        call check(status == 0, 'complex Carlson status')
        call check(all(same(packed(1,:),real(reference,dp))), 'real components/native')
        call check(all(same(packed(2,:),aimag(reference))), 'imaginary components/native')
        reference = elliprf(cx, cy, cz)
        call scifort_complex_elliprf_array_f64(3_c_int, px, py, pz, packed, status)
        call check(status == 0, 'complex Carlson status')
        call check(all(same(packed(1,:),real(reference,dp))), 'real components/native')
        call check(all(same(packed(2,:),aimag(reference))), 'imaginary components/native')
        reference = elliprd(cx, cy, cz)
        call scifort_complex_elliprd_array_f64(3_c_int, px, py, pz, packed, status)
        call check(status == 0, 'complex Carlson status')
        call check(all(same(packed(1,:),real(reference,dp))), 'real components/native')
        call check(all(same(packed(2,:),aimag(reference))), 'imaginary components/native')
        reference = elliprg(cx, cy, cz)
        call scifort_complex_elliprg_array_f64(3_c_int, px, py, pz, packed, status)
        call check(status == 0, 'complex Carlson status')
        call check(all(same(packed(1,:),real(reference,dp))), 'real components/native')
        call check(all(same(packed(2,:),aimag(reference))), 'imaginary components/native')
        reference = elliprj(cx, cy, cz, cp)
        call scifort_complex_elliprj_array_f64(3_c_int, px, py, pz, pp, packed, status)
        call check(status == 0, 'complex Carlson status')
        call check(all(same(packed(1,:),real(reference,dp))), 'real components/native')
        call check(all(same(packed(2,:),aimag(reference))), 'imaginary components/native')
        call ellipj(u, m, expected(:,1), expected(:,2), expected(:,3), expected(:,4))
        do i = 1, 3
            call scifort_ellipj_f64(u(i), m(i), scalar(1), scalar(2), scalar(3), scalar(4), status)
            call check(status == 0 .and. all(same(scalar(1:4), &
                expected(i,1:4))), 'scalar/native')
        end do
        call ellipj(u, m, expected(:,1), expected(:,2), expected(:,3), expected(:,4))
        call scifort_ellipj_array_f64(3_c_int, u, m, actual(:,1), actual(:,2), actual(:,3), actual(:,4), status)
        call check(status == 0 .and. all(same(actual(:,1:4), &
            expected(:,1:4))), 'bulk/native')
    end do
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_ellipk_array_f64(-1_c_int, m, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_ellipk_array_f64(0_c_int, m, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call le_ellipk_array(m, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_ellipkm1_array_f64(-1_c_int, p, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_ellipkm1_array_f64(0_c_int, p, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call le_ellipkm1_array(p, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_ellipe_array_f64(-1_c_int, m, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_ellipe_array_f64(0_c_int, m, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call le_ellipe_array(m, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_ellipkinc_array_f64(-1_c_int, phi, m, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_ellipkinc_array_f64(0_c_int, phi, m, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call le_ellipkinc_array(phi, m, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_ellipeinc_array_f64(-1_c_int, phi, m, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_ellipeinc_array_f64(0_c_int, phi, m, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call le_ellipeinc_array(phi, m, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_elliprc_array_f64(-1_c_int, x, y, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_elliprc_array_f64(0_c_int, x, y, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call ca_elliprc_array(x, y, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_elliprf_array_f64(-1_c_int, x, y, z, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_elliprf_array_f64(0_c_int, x, y, z, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call ca_elliprf_array(x, y, z, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_elliprd_array_f64(-1_c_int, x, y, z, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_elliprd_array_f64(0_c_int, x, y, z, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call ca_elliprd_array(x, y, z, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_elliprg_array_f64(-1_c_int, x, y, z, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_elliprg_array_f64(0_c_int, x, y, z, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call ca_elliprg_array(x, y, z, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_elliprj_array_f64(-1_c_int, x, y, z, p, actual(:,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_elliprj_array_f64(0_c_int, x, y, z, p, actual(:,1), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call ca_elliprj_array(x, y, z, p, actual(:2,1), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_elliprc_array_f64(-1_c_int, px, py, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_elliprc_array_f64(0_c_int, px, py, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_elliprc_array(cx, cy, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'native complex failure buffer')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_elliprf_array_f64(-1_c_int, px, py, pz, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_elliprf_array_f64(0_c_int, px, py, pz, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_elliprf_array(cx, cy, cz, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'native complex failure buffer')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_elliprd_array_f64(-1_c_int, px, py, pz, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_elliprd_array_f64(0_c_int, px, py, pz, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_elliprd_array(cx, cy, cz, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'native complex failure buffer')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_elliprg_array_f64(-1_c_int, px, py, pz, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_elliprg_array_f64(0_c_int, px, py, pz, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_elliprg_array(cx, cy, cz, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'native complex failure buffer')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_elliprj_array_f64(-1_c_int, px, py, pz, pp, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_elliprj_array_f64(0_c_int, px, py, pz, pp, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_elliprj_array(cx, cy, cz, cp, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'native complex failure buffer')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_ellipj_array_f64(-1_c_int, u, m, actual(:,1), actual(:,2), actual(:,3), actual(:,4), status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_ellipj_array_f64(0_c_int, u, m, actual(:,1), actual(:,2), actual(:,3), actual(:,4), status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call ja_ellipj_array(u, m, actual(:2,1), actual(:,2), actual(:,3), actual(:,4), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    print '(a)', 'test_elliptic_values_c_api: PASS'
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
end program test_elliptic_values_c_api
