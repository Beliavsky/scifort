! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_spheroidal_ellipsoidal_c_api
    use iso_c_binding, only : c_int, c_double
    use scifort_kinds, only : dp
    use scifort_spheroidal
    use scifort_ellipsoidal_harmonics
    use scifort_c_api_generated_spheroidal_values
    use scifort_c_api_generated_ellipsoidal_values
    implicit none
    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        m = 1
        n = 2
        c = 2.0_dp
        value = pro_cv(m, n, c)
        c_value = 99.0_c_double
        call scifort_pro_cv_f64( &
            m, n, c, c_value, status)
        if (status /= 0) error stop 200
        if (abs(c_value-value) > 1.0e-13_dp) error stop 400
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        value = pro_cv(m, n, c)
        c_value = 99.0_c_double
        call scifort_pro_cv_array_f64( &
            3_c_int, m, n, c, c_value, status)
        if (status /= 0) error stop 201
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 401
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        x = 0.3_dp
        call pro_ang1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_ang1_f64( &
            m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 202
        if (abs(c_value-value) > 1.0e-13_dp) error stop 402
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 402
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        x = [0.3_dp, 0.3_dp, 0.3_dp]
        call pro_ang1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_ang1_array_f64( &
            3_c_int, m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 203
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 403
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 403
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: cv
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        cv = 0.0_dp
        x = 0.3_dp
        cv = pro_cv(m,n,c)
        call pro_ang1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_ang1_cv_f64( &
            m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 204
        if (abs(c_value-value) > 1.0e-13_dp) error stop 404
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 404
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: cv(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = [0.0_dp, 0.0_dp, 0.0_dp]
        x = [0.3_dp, 0.3_dp, 0.3_dp]
        cv = pro_cv(m,n,c)
        call pro_ang1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_ang1_cv_array_f64( &
            3_c_int, m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 205
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 405
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 405
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        x = 2.0_dp
        call pro_rad1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad1_f64( &
            m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 206
        if (abs(c_value-value) > 1.0e-13_dp) error stop 406
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 406
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        call pro_rad1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad1_array_f64( &
            3_c_int, m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 207
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 407
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 407
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: cv
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        cv = 0.0_dp
        x = 2.0_dp
        cv = pro_cv(m,n,c)
        call pro_rad1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad1_cv_f64( &
            m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 208
        if (abs(c_value-value) > 1.0e-13_dp) error stop 408
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 408
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: cv(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = [0.0_dp, 0.0_dp, 0.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = pro_cv(m,n,c)
        call pro_rad1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad1_cv_array_f64( &
            3_c_int, m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 209
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 409
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 409
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        x = 2.0_dp
        call pro_rad2( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad2_f64( &
            m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 210
        if (abs(c_value-value) > 1.0e-13_dp) error stop 410
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 410
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        call pro_rad2( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad2_array_f64( &
            3_c_int, m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 211
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 411
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 411
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: cv
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        cv = 0.0_dp
        x = 2.0_dp
        cv = pro_cv(m,n,c)
        call pro_rad2_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad2_cv_f64( &
            m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 212
        if (abs(c_value-value) > 1.0e-13_dp) error stop 412
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 412
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: cv(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = [0.0_dp, 0.0_dp, 0.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = pro_cv(m,n,c)
        call pro_rad2_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_pro_rad2_cv_array_f64( &
            3_c_int, m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 213
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 413
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 413
    end block

    block
        real(dp), allocatable :: values(:)
        real(c_double) :: c_values(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: m
        integer :: n
        real(dp) :: c
        m = 1
        n = 2
        c = 2.0_dp
        call pro_cv_seq( &
            m, n, c, values, native_status)
        if (native_status /= 0) error stop 114
        c_values = 99.0_c_double
        call scifort_pro_cv_seq_f64( &
            2_c_int, m, n, c, c_values, status)
        if (status /= 0) error stop 214
        if (maxval(abs(c_values-values)) > 1.0e-13_dp) error stop 414
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        m = 1
        n = 2
        c = 2.0_dp
        value = obl_cv(m, n, c)
        c_value = 99.0_c_double
        call scifort_obl_cv_f64( &
            m, n, c, c_value, status)
        if (status /= 0) error stop 215
        if (abs(c_value-value) > 1.0e-13_dp) error stop 415
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        value = obl_cv(m, n, c)
        c_value = 99.0_c_double
        call scifort_obl_cv_array_f64( &
            3_c_int, m, n, c, c_value, status)
        if (status /= 0) error stop 216
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 416
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        x = 0.3_dp
        call obl_ang1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_ang1_f64( &
            m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 217
        if (abs(c_value-value) > 1.0e-13_dp) error stop 417
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 417
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        x = [0.3_dp, 0.3_dp, 0.3_dp]
        call obl_ang1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_ang1_array_f64( &
            3_c_int, m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 218
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 418
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 418
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: cv
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        cv = 0.0_dp
        x = 0.3_dp
        cv = obl_cv(m,n,c)
        call obl_ang1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_ang1_cv_f64( &
            m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 219
        if (abs(c_value-value) > 1.0e-13_dp) error stop 419
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 419
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: cv(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = [0.0_dp, 0.0_dp, 0.0_dp]
        x = [0.3_dp, 0.3_dp, 0.3_dp]
        cv = obl_cv(m,n,c)
        call obl_ang1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_ang1_cv_array_f64( &
            3_c_int, m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 220
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 420
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 420
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        x = 2.0_dp
        call obl_rad1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad1_f64( &
            m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 221
        if (abs(c_value-value) > 1.0e-13_dp) error stop 421
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 421
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        call obl_rad1( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad1_array_f64( &
            3_c_int, m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 222
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 422
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 422
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: cv
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        cv = 0.0_dp
        x = 2.0_dp
        cv = obl_cv(m,n,c)
        call obl_rad1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad1_cv_f64( &
            m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 223
        if (abs(c_value-value) > 1.0e-13_dp) error stop 423
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 423
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: cv(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = [0.0_dp, 0.0_dp, 0.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = obl_cv(m,n,c)
        call obl_rad1_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad1_cv_array_f64( &
            3_c_int, m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 224
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 424
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 424
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        x = 2.0_dp
        call obl_rad2( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad2_f64( &
            m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 225
        if (abs(c_value-value) > 1.0e-13_dp) error stop 425
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 425
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        call obl_rad2( &
            m, n, c, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad2_array_f64( &
            3_c_int, m, n, c, x, c_value, c_derivative, status)
        if (status /= 0) error stop 226
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 426
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 426
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        real(dp) :: derivative
        real(c_double) :: c_derivative
        integer(c_int) :: status
        integer :: m
        integer :: n
        real(dp) :: c
        real(dp) :: cv
        real(dp) :: x
        m = 1
        n = 2
        c = 2.0_dp
        cv = 0.0_dp
        x = 2.0_dp
        cv = obl_cv(m,n,c)
        call obl_rad2_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad2_cv_f64( &
            m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 227
        if (abs(c_value-value) > 1.0e-13_dp) error stop 427
        if (abs(c_derivative-derivative) > 1.0e-13_dp) error stop 427
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        real(dp) :: derivative(3)
        real(c_double) :: c_derivative(3)
        integer(c_int) :: status
        integer :: m(3)
        integer :: n(3)
        real(dp) :: c(3)
        real(dp) :: cv(3)
        real(dp) :: x(3)
        m = [1, 1, 1]
        n = [2, 2, 2]
        c = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = [0.0_dp, 0.0_dp, 0.0_dp]
        x = [2.0_dp, 2.0_dp, 2.0_dp]
        cv = obl_cv(m,n,c)
        call obl_rad2_cv( &
            m, n, c, cv, x, value, derivative)
        c_value = 99.0_c_double
        c_derivative = 99.0_c_double
        call scifort_obl_rad2_cv_array_f64( &
            3_c_int, m, n, c, cv, x, c_value, c_derivative, status)
        if (status /= 0) error stop 228
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 428
        if (maxval(abs(c_derivative-derivative)) > 1.0e-13_dp) error stop 428
    end block

    block
        real(dp), allocatable :: values(:)
        real(c_double) :: c_values(2)
        integer(c_int) :: status
        integer :: native_status
        integer :: m
        integer :: n
        real(dp) :: c
        m = 1
        n = 2
        c = 2.0_dp
        call obl_cv_seq( &
            m, n, c, values, native_status)
        if (native_status /= 0) error stop 129
        c_values = 99.0_c_double
        call scifort_obl_cv_seq_f64( &
            2_c_int, m, n, c, c_values, status)
        if (status /= 0) error stop 229
        if (maxval(abs(c_values-values)) > 1.0e-13_dp) error stop 429
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: h2
        real(dp) :: k2
        integer :: n
        integer :: p
        real(dp) :: s
        integer :: signm
        integer :: signn
        h2 = 5.0_dp
        k2 = 8.0_dp
        n = 2
        p = 1
        s = 3.2_dp
        signm = 1
        signn = 1
        value = ellip_harm(h2, k2, n, p, s, signm, signn)
        c_value = 99.0_c_double
        call scifort_ellip_harm_f64( &
            h2, k2, n, p, s, signm, signn, c_value, status)
        if (status /= 0) error stop 230
        if (abs(c_value-value) > 1.0e-13_dp) error stop 430
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: h2(3)
        real(dp) :: k2(3)
        integer :: n(3)
        integer :: p(3)
        real(dp) :: s(3)
        integer :: signm
        integer :: signn
        h2 = [5.0_dp, 5.0_dp, 5.0_dp]
        k2 = [8.0_dp, 8.0_dp, 8.0_dp]
        n = [2, 2, 2]
        p = [1, 1, 1]
        s = [3.2_dp, 3.2_dp, 3.2_dp]
        signm = 1
        signn = 1
        value = ellip_harm(h2, k2, n, p, s, signm, signn)
        c_value = 99.0_c_double
        call scifort_ellip_harm_array_f64( &
            3_c_int, h2, k2, n, p, s, signm, signn, c_value, status)
        if (status /= 0) error stop 231
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 431
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: h2
        real(dp) :: k2
        integer :: n
        integer :: p
        real(dp) :: s
        h2 = 5.0_dp
        k2 = 8.0_dp
        n = 2
        p = 1
        s = 3.2_dp
        value = ellip_harm_2(h2, k2, n, p, s)
        c_value = 99.0_c_double
        call scifort_ellip_harm_2_f64( &
            h2, k2, n, p, s, c_value, status)
        if (status /= 0) error stop 232
        if (abs(c_value-value) > 1.0e-13_dp) error stop 432
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: h2(3)
        real(dp) :: k2(3)
        integer :: n(3)
        integer :: p(3)
        real(dp) :: s(3)
        h2 = [5.0_dp, 5.0_dp, 5.0_dp]
        k2 = [8.0_dp, 8.0_dp, 8.0_dp]
        n = [2, 2, 2]
        p = [1, 1, 1]
        s = [3.2_dp, 3.2_dp, 3.2_dp]
        value = ellip_harm_2(h2, k2, n, p, s)
        c_value = 99.0_c_double
        call scifort_ellip_harm_2_array_f64( &
            3_c_int, h2, k2, n, p, s, c_value, status)
        if (status /= 0) error stop 233
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 433
    end block

    block
        real(dp) :: value
        real(c_double) :: c_value
        integer(c_int) :: status
        real(dp) :: h2
        real(dp) :: k2
        integer :: n
        integer :: p
        h2 = 5.0_dp
        k2 = 8.0_dp
        n = 2
        p = 1
        value = ellip_normal(h2, k2, n, p)
        c_value = 99.0_c_double
        call scifort_ellip_normal_f64( &
            h2, k2, n, p, c_value, status)
        if (status /= 0) error stop 234
        if (abs(c_value-value) > 1.0e-13_dp) error stop 434
    end block

    block
        real(dp) :: value(3)
        real(c_double) :: c_value(3)
        integer(c_int) :: status
        real(dp) :: h2(3)
        real(dp) :: k2(3)
        integer :: n(3)
        integer :: p(3)
        h2 = [5.0_dp, 5.0_dp, 5.0_dp]
        k2 = [8.0_dp, 8.0_dp, 8.0_dp]
        n = [2, 2, 2]
        p = [1, 1, 1]
        value = ellip_normal(h2, k2, n, p)
        c_value = 99.0_c_double
        call scifort_ellip_normal_array_f64( &
            3_c_int, h2, k2, n, p, c_value, status)
        if (status /= 0) error stop 235
        if (maxval(abs(c_value-value)) > 1.0e-13_dp) error stop 435
    end block

    print *, "test_spheroidal_ellipsoidal_c_api: PASS"
end program test_spheroidal_ellipsoidal_c_api
