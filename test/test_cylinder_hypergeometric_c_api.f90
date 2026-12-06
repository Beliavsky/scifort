! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_cylinder_hypergeometric_c_api
    use iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_parabolic_cylinder
    use scifort_hypergeometric
    use scifort_c_api_generated_parabolic_cylinder_values
    use scifort_c_api_generated_complex_hypergeometric_values
    implicit none
    block
        real(dp) :: d
        real(c_double) :: c_d
        real(dp) :: dprime
        real(c_double) :: c_dprime
        integer(c_int) :: status
        real(dp) :: v
        real(dp) :: x
        v = 1.3_dp
        x = .7_dp
        call pbdv(v, x, d, dprime)
        c_d = 99.0_c_double
        c_dprime = 99.0_c_double
        call scifort_pbdv_f64( &
            v, x, c_d, c_dprime, status)
        if (status /= 0) error stop 200
        if (abs(c_d-d) > 1.0e-13_dp) error stop 400
        if (abs(c_dprime-dprime) > 1.0e-13_dp) error stop 400
    end block

    block
        real(dp) :: d(3)
        real(c_double) :: c_d(3)
        real(dp) :: dprime(3)
        real(c_double) :: c_dprime(3)
        integer(c_int) :: status
        real(dp) :: v(3)
        real(dp) :: x(3)
        v = [1.3_dp, 1.3_dp, 1.3_dp]
        x = [.7_dp, .7_dp, .7_dp]
        call pbdv(v, x, d, dprime)
        c_d = 99.0_c_double
        c_dprime = 99.0_c_double
        call scifort_pbdv_array_f64( &
            3_c_int, v, x, c_d, c_dprime, status)
        if (status /= 0) error stop 201
        if (maxval(abs(c_d-d)) > 1.0e-13_dp) error stop 401
        if (maxval(abs(c_dprime-dprime)) > 1.0e-13_dp) error stop 401
    end block

    block
        real(dp) :: vv
        real(c_double) :: c_vv
        real(dp) :: vprime
        real(c_double) :: c_vprime
        integer(c_int) :: status
        real(dp) :: v
        real(dp) :: x
        v = 1.3_dp
        x = .7_dp
        call pbvv(v, x, vv, vprime)
        c_vv = 99.0_c_double
        c_vprime = 99.0_c_double
        call scifort_pbvv_f64( &
            v, x, c_vv, c_vprime, status)
        if (status /= 0) error stop 202
        if (abs(c_vv-vv) > 1.0e-13_dp) error stop 402
        if (abs(c_vprime-vprime) > 1.0e-13_dp) error stop 402
    end block

    block
        real(dp) :: vv(3)
        real(c_double) :: c_vv(3)
        real(dp) :: vprime(3)
        real(c_double) :: c_vprime(3)
        integer(c_int) :: status
        real(dp) :: v(3)
        real(dp) :: x(3)
        v = [1.3_dp, 1.3_dp, 1.3_dp]
        x = [.7_dp, .7_dp, .7_dp]
        call pbvv(v, x, vv, vprime)
        c_vv = 99.0_c_double
        c_vprime = 99.0_c_double
        call scifort_pbvv_array_f64( &
            3_c_int, v, x, c_vv, c_vprime, status)
        if (status /= 0) error stop 203
        if (maxval(abs(c_vv-vv)) > 1.0e-13_dp) error stop 403
        if (maxval(abs(c_vprime-vprime)) > 1.0e-13_dp) error stop 403
    end block

    block
        real(dp) :: w
        real(c_double) :: c_w
        real(dp) :: wprime
        real(c_double) :: c_wprime
        integer(c_int) :: status
        real(dp) :: a
        real(dp) :: x
        a = .3_dp
        x = .7_dp
        call pbwa(a, x, w, wprime)
        c_w = 99.0_c_double
        c_wprime = 99.0_c_double
        call scifort_pbwa_f64( &
            a, x, c_w, c_wprime, status)
        if (status /= 0) error stop 204
        if (abs(c_w-w) > 1.0e-13_dp) error stop 404
        if (abs(c_wprime-wprime) > 1.0e-13_dp) error stop 404
    end block

    block
        real(dp) :: w(3)
        real(c_double) :: c_w(3)
        real(dp) :: wprime(3)
        real(c_double) :: c_wprime(3)
        integer(c_int) :: status
        real(dp) :: a(3)
        real(dp) :: x(3)
        a = [.3_dp, .3_dp, .3_dp]
        x = [.7_dp, .7_dp, .7_dp]
        call pbwa(a, x, w, wprime)
        c_w = 99.0_c_double
        c_wprime = 99.0_c_double
        call scifort_pbwa_array_f64( &
            3_c_int, a, x, c_w, c_wprime, status)
        if (status /= 0) error stop 205
        if (maxval(abs(c_w-w)) > 1.0e-13_dp) error stop 405
        if (maxval(abs(c_wprime-wprime)) > 1.0e-13_dp) error stop 405
    end block

    block
        real(dp), allocatable :: dv(:)
        real(c_double) :: c_dv(3)
        real(dp), allocatable :: dpdx(:)
        real(c_double) :: c_dpdx(3)
        integer(c_int) :: status
        integer :: native_status
        real(dp) :: v
        real(dp) :: x
        v = 2.3_dp
        x = .7_dp
        call pbdv_seq(v, x, dv, dpdx, native_status)
        if (native_status /= 0) error stop 106
        c_dv = 99.0_c_double
        c_dpdx = 99.0_c_double
        call scifort_pbdv_seq_f64( &
            3_c_int, v, x, c_dv, c_dpdx, status)
        if (status /= 0) error stop 206
        if (maxval(abs(c_dv-dv)) > 1.0e-13_dp) error stop 406
        if (maxval(abs(c_dpdx-dpdx)) > 1.0e-13_dp) error stop 406
    end block

    block
        real(dp), allocatable :: vv(:)
        real(c_double) :: c_vv(3)
        real(dp), allocatable :: vp(:)
        real(c_double) :: c_vp(3)
        integer(c_int) :: status
        integer :: native_status
        real(dp) :: v
        real(dp) :: x
        v = 2.3_dp
        x = .7_dp
        call pbvv_seq(v, x, vv, vp, native_status)
        if (native_status /= 0) error stop 107
        c_vv = 99.0_c_double
        c_vp = 99.0_c_double
        call scifort_pbvv_seq_f64( &
            3_c_int, v, x, c_vv, c_vp, status)
        if (status /= 0) error stop 207
        if (maxval(abs(c_vv-vv)) > 1.0e-13_dp) error stop 407
        if (maxval(abs(c_vp-vp)) > 1.0e-13_dp) error stop 407
    end block

    block
        complex(dp), allocatable :: dn(:)
        real(c_double) :: c_dn(2,3)
        complex(dp), allocatable :: dpdz(:)
        real(c_double) :: c_dpdz(2,3)
        integer(c_int) :: status
        integer :: native_status
        integer :: n
        complex(dp) :: z
        n = 2
        z = cmplx(.3_dp,.2_dp,dp)
        call pbdn_seq(n, z, dn, dpdz, native_status)
        if (native_status /= 0) error stop 108
        c_dn = 99.0_c_double
        c_dpdz = 99.0_c_double
        call scifort_pbdn_seq_f64( &
            3_c_int, 1_c_int, n, [.3_c_double,.2_c_double], c_dn, c_dpdz, status)
        if (status /= 0) error stop 208
        if (.not. all(ieee_is_finite(c_dn))) error stop 308
        if (maxval(abs(c_dn(1,:)-real(dn,dp))) > 1.0e-13_dp) error stop 408
        if (maxval(abs(c_dn(2,:)-aimag(dn))) > 1.0e-13_dp) error stop 508
        if (.not. all(ieee_is_finite(c_dpdz))) error stop 308
        if (maxval(abs(c_dpdz(1,:)-real(dpdz,dp))) > 1.0e-13_dp) error stop 408
        if (maxval(abs(c_dpdz(2,:)-aimag(dpdz))) > 1.0e-13_dp) error stop 508
    end block

    block
        complex(dp) :: value(1)
        real(c_double) :: c_value(2,1)
        integer(c_int) :: status
        real(dp) :: v
        complex(dp) :: z
        v = 1.3_dp
        z = cmplx(.3_dp,.2_dp,dp)
        value(1) = hyp0f1(v, z)
        c_value = 99.0_c_double
        call scifort_complex_hyp0f1_f64( &
            1_c_int, v, [.3_c_double,.2_c_double], c_value, status)
        if (status /= 0) error stop 209
        if (.not. all(ieee_is_finite(c_value))) error stop 309
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-13_dp) error stop 409
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-13_dp) error stop 509
    end block

    block
        complex(dp) :: value(3)
        real(c_double) :: c_value(2,3)
        integer(c_int) :: status
        real(dp) :: v(3)
        complex(dp) :: z(3)
        v = [1.3_dp, 1.3_dp, 1.3_dp]
        z = [cmplx(.3_dp,.2_dp,dp), cmplx(.3_dp,.2_dp,dp), cmplx(.3_dp,.2_dp,dp)]
        value = hyp0f1(v, z)
        c_value = 99.0_c_double
        call scifort_complex_hyp0f1_array_f64( &
            3_c_int, v, [.3_c_double,.2_c_double,.3_c_double,.2_c_double,.3_c_double,.2_c_double], c_value, status)
        if (status /= 0) error stop 210
        if (.not. all(ieee_is_finite(c_value))) error stop 310
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-13_dp) error stop 410
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-13_dp) error stop 510
    end block

    block
        complex(dp) :: value(1)
        real(c_double) :: c_value(2,1)
        integer(c_int) :: status
        real(dp) :: a
        real(dp) :: b
        complex(dp) :: z
        a = .3_dp
        b = 1.2_dp
        z = cmplx(.3_dp,.2_dp,dp)
        value(1) = hyp1f1(a, b, z)
        c_value = 99.0_c_double
        call scifort_complex_hyp1f1_f64( &
            1_c_int, a, b, [.3_c_double,.2_c_double], c_value, status)
        if (status /= 0) error stop 211
        if (.not. all(ieee_is_finite(c_value))) error stop 311
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-13_dp) error stop 411
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-13_dp) error stop 511
    end block

    block
        complex(dp) :: value(3)
        real(c_double) :: c_value(2,3)
        integer(c_int) :: status
        real(dp) :: a(3)
        real(dp) :: b(3)
        complex(dp) :: z(3)
        a = [.3_dp, .3_dp, .3_dp]
        b = [1.2_dp, 1.2_dp, 1.2_dp]
        z = [cmplx(.3_dp,.2_dp,dp), cmplx(.3_dp,.2_dp,dp), cmplx(.3_dp,.2_dp,dp)]
        value = hyp1f1(a, b, z)
        c_value = 99.0_c_double
        call scifort_complex_hyp1f1_array_f64( &
            3_c_int, a, b, [.3_c_double,.2_c_double,.3_c_double,.2_c_double,.3_c_double,.2_c_double], c_value, status)
        if (status /= 0) error stop 212
        if (.not. all(ieee_is_finite(c_value))) error stop 312
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-13_dp) error stop 412
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-13_dp) error stop 512
    end block

    block
        complex(dp) :: value(1)
        real(c_double) :: c_value(2,1)
        integer(c_int) :: status
        real(dp) :: a
        real(dp) :: b
        real(dp) :: c
        complex(dp) :: z
        a = .3_dp
        b = 1.2_dp
        c = 2.5_dp
        z = cmplx(.3_dp,.2_dp,dp)
        value(1) = hyp2f1(a, b, c, z)
        c_value = 99.0_c_double
        call scifort_complex_hyp2f1_f64( &
            1_c_int, a, b, c, [.3_c_double,.2_c_double], c_value, status)
        if (status /= 0) error stop 213
        if (.not. all(ieee_is_finite(c_value))) error stop 313
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-13_dp) error stop 413
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-13_dp) error stop 513
    end block

    block
        complex(dp) :: value(3)
        real(c_double) :: c_value(2,3)
        integer(c_int) :: status
        real(dp) :: a(3)
        real(dp) :: b(3)
        real(dp) :: c(3)
        complex(dp) :: z(3)
        a = [.3_dp, .3_dp, .3_dp]
        b = [1.2_dp, 1.2_dp, 1.2_dp]
        c = [2.5_dp, 2.5_dp, 2.5_dp]
        z = [cmplx(.3_dp,.2_dp,dp), cmplx(.3_dp,.2_dp,dp), cmplx(.3_dp,.2_dp,dp)]
        value = hyp2f1(a, b, c, z)
        c_value = 99.0_c_double
        call scifort_complex_hyp2f1_array_f64( &
            3_c_int, a, b, c, [.3_c_double,.2_c_double,.3_c_double,.2_c_double,.3_c_double,.2_c_double], c_value, status)
        if (status /= 0) error stop 214
        if (.not. all(ieee_is_finite(c_value))) error stop 314
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-13_dp) error stop 414
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-13_dp) error stop 514
    end block

    print *, "test_cylinder_hypergeometric_c_api: PASS"
end program test_cylinder_hypergeometric_c_api
