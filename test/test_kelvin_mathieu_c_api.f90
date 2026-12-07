! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_kelvin_mathieu_c_api
    use iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_kelvin
    use scifort_mathieu
    use scifort_c_api_generated_kelvin_values
    use scifort_c_api_generated_mathieu_values
    implicit none
    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = ber(x)
        c_value = 99
        call scifort_ber_f64( &
            x, c_value, status)
        if (status /= 0) error stop 200
        if (abs(c_value-value) > 1.0e-13_dp) error stop 400
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = ber(x)
        c_value = 99
        call scifort_ber_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 201
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 401
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = bei(x)
        c_value = 99
        call scifort_bei_f64( &
            x, c_value, status)
        if (status /= 0) error stop 202
        if (abs(c_value-value) > 1.0e-13_dp) error stop 402
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = bei(x)
        c_value = 99
        call scifort_bei_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 203
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 403
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = ker(x)
        c_value = 99
        call scifort_ker_f64( &
            x, c_value, status)
        if (status /= 0) error stop 204
        if (abs(c_value-value) > 1.0e-13_dp) error stop 404
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = ker(x)
        c_value = 99
        call scifort_ker_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 205
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 405
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = kei(x)
        c_value = 99
        call scifort_kei_f64( &
            x, c_value, status)
        if (status /= 0) error stop 206
        if (abs(c_value-value) > 1.0e-13_dp) error stop 406
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = kei(x)
        c_value = 99
        call scifort_kei_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 207
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 407
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = berp(x)
        c_value = 99
        call scifort_berp_f64( &
            x, c_value, status)
        if (status /= 0) error stop 208
        if (abs(c_value-value) > 1.0e-13_dp) error stop 408
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = berp(x)
        c_value = 99
        call scifort_berp_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 209
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 409
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = beip(x)
        c_value = 99
        call scifort_beip_f64( &
            x, c_value, status)
        if (status /= 0) error stop 210
        if (abs(c_value-value) > 1.0e-13_dp) error stop 410
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = beip(x)
        c_value = 99
        call scifort_beip_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 211
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 411
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = kerp(x)
        c_value = 99
        call scifort_kerp_f64( &
            x, c_value, status)
        if (status /= 0) error stop 212
        if (abs(c_value-value) > 1.0e-13_dp) error stop 412
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = kerp(x)
        c_value = 99
        call scifort_kerp_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 213
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 413
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        value = keip(x)
        c_value = 99
        call scifort_keip_f64( &
            x, c_value, status)
        if (status /= 0) error stop 214
        if (abs(c_value-value) > 1.0e-13_dp) error stop 414
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        value = keip(x)
        c_value = 99
        call scifort_keip_array_f64( &
            3_c_int, x, c_value, status)
        if (status /= 0) error stop 215
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 415
    end block

    block
        complex(dp) :: be(1)
        real(c_double) :: c_be(2,1)
        complex(dp) :: ke(1)
        real(c_double) :: c_ke(2,1)
        complex(dp) :: bep(1)
        real(c_double) :: c_bep(2,1)
        complex(dp) :: kep(1)
        real(c_double) :: c_kep(2,1)
        integer(c_int) :: status
        real(dp) :: x
        x = 0.7_dp
        call kelvin( &
            x, be, ke, bep, kep)
        c_be = 99
        c_ke = 99
        c_bep = 99
        c_kep = 99
        call scifort_kelvin_f64( &
            1_c_int, x, c_be, c_ke, c_bep, c_kep, status)
        if (status /= 0) error stop 216
        if (.not. all(ieee_is_finite(c_be))) error stop 316
        if (maxval(abs(c_be(1,:)-real(be,dp))) > 1.0e-13_dp) error stop 416
        if (maxval(abs(c_be(2,:)-aimag(be))) > 1.0e-13_dp) error stop 516
        if (.not. all(ieee_is_finite(c_ke))) error stop 316
        if (maxval(abs(c_ke(1,:)-real(ke,dp))) > 1.0e-13_dp) error stop 416
        if (maxval(abs(c_ke(2,:)-aimag(ke))) > 1.0e-13_dp) error stop 516
        if (.not. all(ieee_is_finite(c_bep))) error stop 316
        if (maxval(abs(c_bep(1,:)-real(bep,dp))) > 1.0e-13_dp) error stop 416
        if (maxval(abs(c_bep(2,:)-aimag(bep))) > 1.0e-13_dp) error stop 516
        if (.not. all(ieee_is_finite(c_kep))) error stop 316
        if (maxval(abs(c_kep(1,:)-real(kep,dp))) > 1.0e-13_dp) error stop 416
        if (maxval(abs(c_kep(2,:)-aimag(kep))) > 1.0e-13_dp) error stop 516
    end block

    block
        complex(dp) :: be(3)
        real(c_double) :: c_be(2,3)
        complex(dp) :: ke(3)
        real(c_double) :: c_ke(2,3)
        complex(dp) :: bep(3)
        real(c_double) :: c_bep(2,3)
        complex(dp) :: kep(3)
        real(c_double) :: c_kep(2,3)
        integer(c_int) :: status
        real(dp) :: x(3)
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call kelvin( &
            x, be, ke, bep, kep)
        c_be = 99
        c_ke = 99
        c_bep = 99
        c_kep = 99
        call scifort_kelvin_array_f64( &
            3_c_int, x, c_be, c_ke, c_bep, c_kep, status)
        if (status /= 0) error stop 217
        if (.not. all(ieee_is_finite(c_be))) error stop 317
        if (maxval(abs(c_be(1,:)-real(be,dp))) > 1.0e-13_dp) error stop 417
        if (maxval(abs(c_be(2,:)-aimag(be))) > 1.0e-13_dp) error stop 517
        if (.not. all(ieee_is_finite(c_ke))) error stop 317
        if (maxval(abs(c_ke(1,:)-real(ke,dp))) > 1.0e-13_dp) error stop 417
        if (maxval(abs(c_ke(2,:)-aimag(ke))) > 1.0e-13_dp) error stop 517
        if (.not. all(ieee_is_finite(c_bep))) error stop 317
        if (maxval(abs(c_bep(1,:)-real(bep,dp))) > 1.0e-13_dp) error stop 417
        if (maxval(abs(c_bep(2,:)-aimag(bep))) > 1.0e-13_dp) error stop 517
        if (.not. all(ieee_is_finite(c_kep))) error stop 317
        if (maxval(abs(c_kep(1,:)-real(kep,dp))) > 1.0e-13_dp) error stop 417
        if (maxval(abs(c_kep(2,:)-aimag(kep))) > 1.0e-13_dp) error stop 517
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call ber_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 118
        c_zeros = 99
        call scifort_ber_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 218
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 418
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call bei_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 119
        c_zeros = 99
        call scifort_bei_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 219
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 419
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call ker_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 120
        c_zeros = 99
        call scifort_ker_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 220
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 420
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call kei_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 121
        c_zeros = 99
        call scifort_kei_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 221
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 421
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call berp_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 122
        c_zeros = 99
        call scifort_berp_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 222
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 422
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call beip_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 123
        c_zeros = 99
        call scifort_beip_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 223
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 423
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call kerp_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 124
        c_zeros = 99
        call scifort_kerp_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 224
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 424
    end block

    block
        real(dp), allocatable :: zeros(:)
        real(c_double) :: c_zeros(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call keip_zeros( &
            nt, zeros, native_status)
        if (native_status /= 0) error stop 125
        c_zeros = 99
        call scifort_keip_zeros_f64( &
            2_c_int, nt, c_zeros, status)
        if (status /= 0) error stop 225
        if (maxval(abs(c_zeros-zeros)) > 1.0e-13_dp) error stop 425
    end block

    block
        real(dp), allocatable :: berz(:)
        real(c_double) :: c_berz(2)
        real(dp), allocatable :: beiz(:)
        real(c_double) :: c_beiz(2)
        real(dp), allocatable :: kerz(:)
        real(c_double) :: c_kerz(2)
        real(dp), allocatable :: keiz(:)
        real(c_double) :: c_keiz(2)
        real(dp), allocatable :: berpz(:)
        real(c_double) :: c_berpz(2)
        real(dp), allocatable :: beipz(:)
        real(c_double) :: c_beipz(2)
        real(dp), allocatable :: kerpz(:)
        real(c_double) :: c_kerpz(2)
        real(dp), allocatable :: keipz(:)
        real(c_double) :: c_keipz(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: nt
        nt = 2
        call kelvin_zeros( &
            nt, berz, beiz, kerz, keiz, berpz, beipz, kerpz, keipz, native_status)
        if (native_status /= 0) error stop 126
        c_berz = 99
        c_beiz = 99
        c_kerz = 99
        c_keiz = 99
        c_berpz = 99
        c_beipz = 99
        c_kerpz = 99
        c_keipz = 99
        call scifort_kelvin_zeros_f64( &
            2_c_int, nt, c_berz, c_beiz, c_kerz, c_keiz, c_berpz, c_beipz, c_kerpz, c_keipz, status)
        if (status /= 0) error stop 226
        if (maxval(abs(c_berz-berz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_beiz-beiz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_kerz-kerz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_keiz-keiz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_berpz-berpz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_beipz-beipz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_kerpz-kerpz)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_keipz-keipz)) > 1.0e-13_dp) error stop 426
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        m = 2
        q = 1.0_dp
        value = mathieu_a(m, q)
        c_value = 99
        call scifort_mathieu_a_f64( &
            m, q, c_value, status)
        if (status /= 0) error stop 227
        if (abs(c_value-value) > 1.0e-13_dp) error stop 427
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        value = mathieu_a(m, q)
        c_value = 99
        call scifort_mathieu_a_array_f64( &
            3_c_int, m, q, c_value, status)
        if (status /= 0) error stop 228
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 428
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        m = 2
        q = 1.0_dp
        value = mathieu_b(m, q)
        c_value = 99
        call scifort_mathieu_b_f64( &
            m, q, c_value, status)
        if (status /= 0) error stop 229
        if (abs(c_value-value) > 1.0e-13_dp) error stop 429
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        value = mathieu_b(m, q)
        c_value = 99
        call scifort_mathieu_b_array_f64( &
            3_c_int, m, q, c_value, status)
        if (status /= 0) error stop 230
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 430
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        real(dp) :: x
        m = 2
        q = 1.0_dp
        x = 0.7_dp
        call mathieu_cem( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_cem_f64( &
            m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 231
        if (abs(c_value-value) > 1.0e-13_dp) error stop 431
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 431
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        real(dp) :: x(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call mathieu_cem( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_cem_array_f64( &
            3_c_int, m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 232
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 432
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 432
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        real(dp) :: x
        m = 2
        q = 1.0_dp
        x = 0.7_dp
        call mathieu_sem( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_sem_f64( &
            m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 233
        if (abs(c_value-value) > 1.0e-13_dp) error stop 433
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 433
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        real(dp) :: x(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call mathieu_sem( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_sem_array_f64( &
            3_c_int, m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 234
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 434
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 434
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        real(dp) :: x
        m = 2
        q = 1.0_dp
        x = 0.7_dp
        call mathieu_modcem1( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modcem1_f64( &
            m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 235
        if (abs(c_value-value) > 1.0e-13_dp) error stop 435
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 435
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        real(dp) :: x(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call mathieu_modcem1( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modcem1_array_f64( &
            3_c_int, m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 236
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 436
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 436
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        real(dp) :: x
        m = 2
        q = 1.0_dp
        x = 0.7_dp
        call mathieu_modcem2( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modcem2_f64( &
            m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 237
        if (abs(c_value-value) > 1.0e-13_dp) error stop 437
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 437
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        real(dp) :: x(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call mathieu_modcem2( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modcem2_array_f64( &
            3_c_int, m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 238
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 438
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 438
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        real(dp) :: x
        m = 2
        q = 1.0_dp
        x = 0.7_dp
        call mathieu_modsem1( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modsem1_f64( &
            m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 239
        if (abs(c_value-value) > 1.0e-13_dp) error stop 439
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 439
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        real(dp) :: x(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call mathieu_modsem1( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modsem1_array_f64( &
            3_c_int, m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 240
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 440
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 440
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        real(dp) :: q
        real(dp) :: x
        m = 2
        q = 1.0_dp
        x = 0.7_dp
        call mathieu_modsem2( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modsem2_f64( &
            m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 241
        if (abs(c_value-value) > 1.0e-13_dp) error stop 441
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 441
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        real(dp) :: q(3)
        real(dp) :: x(3)
        m = [2, 2, 2]
        q = [1.0_dp, 1.0_dp, 1.0_dp]
        x = [0.7_dp, 0.7_dp, 0.7_dp]
        call mathieu_modsem2( &
            m, q, x, value, derivative)
        c_value = 99
        c_derivative = 99
        call scifort_mathieu_modsem2_array_f64( &
            3_c_int, m, q, x, c_value, c_derivative, status)
        if (status /= 0) error stop 242
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 442
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 442
    end block

    block
        real(dp), allocatable :: coeff(:)
        real(c_double) :: c_coeff(256)
        integer(c_int) :: c_n_coeff
        integer :: native_count
        integer(c_int) :: status
        integer :: native_status
        integer :: m
        real(dp) :: q
        m = 2
        q = 1.0_dp
        call mathieu_even_coef( &
            m, q, coeff, native_status)
        if (native_status /= 0) error stop 143
        c_coeff = 99
        c_n_coeff = 99
        call scifort_mathieu_even_coef_f64( &
            256_c_int, m, q, c_coeff, c_n_coeff, status)
        if (status /= 0) error stop 243
        native_count = size(coeff)
        if (c_n_coeff /= native_count) error stop 343
        if (maxval(abs(c_coeff(:native_count)-coeff)) > 1.0e-13_dp) error stop 443
        if (any(c_coeff(native_count+1:) /= 0.0_dp)) error stop 543
    end block

    block
        real(dp), allocatable :: coeff(:)
        real(c_double) :: c_coeff(256)
        integer(c_int) :: c_n_coeff
        integer :: native_count
        integer(c_int) :: status
        integer :: native_status
        integer :: m
        real(dp) :: q
        m = 2
        q = 1.0_dp
        call mathieu_odd_coef( &
            m, q, coeff, native_status)
        if (native_status /= 0) error stop 144
        c_coeff = 99
        c_n_coeff = 99
        call scifort_mathieu_odd_coef_f64( &
            256_c_int, m, q, c_coeff, c_n_coeff, status)
        if (status /= 0) error stop 244
        native_count = size(coeff)
        if (c_n_coeff /= native_count) error stop 344
        if (maxval(abs(c_coeff(:native_count)-coeff)) > 1.0e-13_dp) error stop 444
        if (any(c_coeff(native_count+1:) /= 0.0_dp)) error stop 544
    end block

    print *, "test_kelvin_mathieu_c_api: PASS"
end program test_kelvin_mathieu_c_api
