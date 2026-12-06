! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_associated_legendre_c_api
    use iso_c_binding, only : c_int, c_double
    use scifort_kinds, only : dp
    use scifort_associated_legendre
    use scifort_c_api_generated_associated_legendre_values
    use scifort_c_api_generated_complex_associated_legendre_values
    implicit none

    block
        real(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = lpmv(m=2, v=3.5_dp, x=0.3_dp)
        if (native_status /= 0) error stop 100
        allocate(c_value(size(value,1)))
        c_value = 99.0_c_double
        call scifort_lpmv_f64( &
            1_c_int, 2_c_int, 3.5_c_double, 0.3_c_double, c_value, status)
        if (status /= 0) error stop 200
        if (maxval(abs(c_value-value)) > 1.0e-12_dp) error stop 300
    end block

    block
        real(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = legendre_p(n=4, z=0.3_dp)
        if (native_status /= 0) error stop 101
        allocate(c_value(size(value,1)))
        c_value = 99.0_c_double
        call scifort_legendre_p_f64( &
            1_c_int, 4_c_int, 0.3_c_double, c_value, status)
        if (status /= 0) error stop 201
        if (maxval(abs(c_value-value)) > 1.0e-12_dp) error stop 301
    end block

    block
        real(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = assoc_legendre_p(n=4, m=2, z=0.3_dp, branch_cut=2, norm=.true.)
        if (native_status /= 0) error stop 102
        allocate(c_value(size(value,1)))
        c_value = 99.0_c_double
        call scifort_assoc_legendre_p_f64( &
            1_c_int, 4_c_int, 2_c_int, 0.3_c_double, 2_c_int, 1_c_int, c_value, status)
        if (status /= 0) error stop 202
        if (maxval(abs(c_value-value)) > 1.0e-12_dp) error stop 302
    end block

    block
        real(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = sph_legendre_p(n=4, m=2, theta=0.7_dp)
        if (native_status /= 0) error stop 103
        allocate(c_value(size(value,1)))
        c_value = 99.0_c_double
        call scifort_sph_legendre_p_f64( &
            1_c_int, 4_c_int, 2_c_int, 0.7_c_double, c_value, status)
        if (status /= 0) error stop 203
        if (maxval(abs(c_value-value)) > 1.0e-12_dp) error stop 303
    end block

    block
        complex(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:, :)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = sph_harm_y(n=4, m=2, theta=0.7_dp, phi=0.4_dp)
        if (native_status /= 0) error stop 104
        allocate(c_value(2,size(value,1)))
        c_value = 99.0_c_double
        call scifort_sph_harm_y_f64( &
            1_c_int, 4_c_int, 2_c_int, 0.7_c_double, 0.4_c_double, c_value, status)
        if (status /= 0) error stop 204
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-12_dp) error stop 304
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-12_dp) error stop 404
    end block

    block
        real(dp), allocatable :: values(:)
        real(c_double), allocatable :: c_values(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(values(0:2))
        native_status = 0
        call legendre_p_derivatives(n=4, z=0.3_dp, diff_n=2, values=values)
        if (native_status /= 0) error stop 105
        allocate(c_values(size(values,1)))
        c_values = 99.0_c_double
        call scifort_legendre_p_derivatives_f64( &
            3_c_int, 4_c_int, 0.3_c_double, 2_c_int, c_values, status)
        if (status /= 0) error stop 205
        if (maxval(abs(c_values-values)) > 1.0e-12_dp) error stop 305
    end block

    block
        real(dp), allocatable :: values(:)
        real(c_double), allocatable :: c_values(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(values(0:2))
        native_status = 0
        call assoc_legendre_p_derivatives(n=4, m=2, z=0.3_dp, diff_n=2, branch_cut=2, norm=.true., values=values)
        if (native_status /= 0) error stop 106
        allocate(c_values(size(values,1)))
        c_values = 99.0_c_double
        call scifort_assoc_legendre_p_derivatives_f64( &
            3_c_int, 4_c_int, 2_c_int, 0.3_c_double, 2_c_int, 2_c_int, 1_c_int, c_values, status)
        if (status /= 0) error stop 206
        if (maxval(abs(c_values-values)) > 1.0e-12_dp) error stop 306
    end block

    block
        real(dp), allocatable :: values(:)
        real(c_double), allocatable :: c_values(:)
        integer(c_int) :: status
        integer :: native_status
        allocate(values(0:2))
        native_status = 0
        call sph_legendre_p_derivatives(n=4, m=2, theta=0.7_dp, diff_n=2, values=values)
        if (native_status /= 0) error stop 107
        allocate(c_values(size(values,1)))
        c_values = 99.0_c_double
        call scifort_sph_legendre_p_derivatives_f64( &
            3_c_int, 4_c_int, 2_c_int, 0.7_c_double, 2_c_int, c_values, status)
        if (status /= 0) error stop 207
        if (maxval(abs(c_values-values)) > 1.0e-12_dp) error stop 307
    end block

    block
        complex(dp), allocatable :: values(:, :)
        real(c_double), allocatable :: c_values(:, :, :)
        integer(c_int) :: status
        integer :: native_status
        allocate(values(0:2,0:2))
        native_status = 0
        call sph_harm_y_derivatives(n=4, m=2, theta=0.7_dp, phi=0.4_dp, diff_n=2, values=values)
        if (native_status /= 0) error stop 108
        allocate(c_values(2,size(values,1),size(values,2)))
        c_values = 99.0_c_double
        call scifort_sph_harm_y_derivatives_f64( &
            3_c_int, 4_c_int, 2_c_int, 0.7_c_double, 0.4_c_double, 2_c_int, c_values, status)
        if (status /= 0) error stop 208
        if (maxval(abs(c_values(1,:,:)-real(values,dp))) > 1.0e-12_dp) error stop 308
        if (maxval(abs(c_values(2,:,:)-aimag(values))) > 1.0e-12_dp) error stop 408
    end block

    block
        real(dp), allocatable :: values(:, :)
        real(c_double), allocatable :: c_values(:, :)
        integer(c_int) :: status
        integer :: native_status
        call legendre_p_all(n=4, z=0.3_dp, diff_n=2, values=values, status=native_status)
        if (native_status /= 0) error stop 109
        allocate(c_values(size(values,1),size(values,2)))
        c_values = 99.0_c_double
        call scifort_legendre_p_all_f64( &
            3_c_int, 5_c_int, 4_c_int, 0.3_c_double, 2_c_int, c_values, status)
        if (status /= 0) error stop 209
        if (maxval(abs(c_values-values)) > 1.0e-12_dp) error stop 309
    end block

    block
        real(dp), allocatable :: values(:, :, :)
        real(c_double), allocatable :: c_values(:, :, :)
        integer(c_int) :: status
        integer :: native_status
        call assoc_legendre_p_all(n=4, m=2, z=0.3_dp, diff_n=2, branch_cut=2, norm=.true., values=values, &
            status=native_status)
        if (native_status /= 0) error stop 110
        allocate(c_values(size(values,1),size(values,2),size(values,3)))
        c_values = 99.0_c_double
        call scifort_assoc_legendre_p_all_f64( &
            3_c_int, 5_c_int, 5_c_int, 4_c_int, 2_c_int, 0.3_c_double, 2_c_int, 2_c_int, 1_c_int, c_values, status)
        if (status /= 0) error stop 210
        if (maxval(abs(c_values-values)) > 1.0e-12_dp) error stop 310
    end block

    block
        real(dp), allocatable :: values(:, :, :)
        real(c_double), allocatable :: c_values(:, :, :)
        integer(c_int) :: status
        integer :: native_status
        call sph_legendre_p_all(n=4, m=2, theta=0.7_dp, diff_n=2, values=values, status=native_status)
        if (native_status /= 0) error stop 111
        allocate(c_values(size(values,1),size(values,2),size(values,3)))
        c_values = 99.0_c_double
        call scifort_sph_legendre_p_all_f64( &
            3_c_int, 5_c_int, 5_c_int, 4_c_int, 2_c_int, 0.7_c_double, 2_c_int, c_values, status)
        if (status /= 0) error stop 211
        if (maxval(abs(c_values-values)) > 1.0e-12_dp) error stop 311
    end block

    block
        complex(dp), allocatable :: values(:, :, :, :)
        real(c_double), allocatable :: c_values(:, :, :, :, :)
        integer(c_int) :: status
        integer :: native_status
        call sph_harm_y_all(n=4, m=2, theta=0.7_dp, phi=0.4_dp, diff_n=2, values=values, status=native_status)
        if (native_status /= 0) error stop 112
        allocate(c_values(2,size(values,1),size(values,2),size(values,3),size(values,4)))
        c_values = 99.0_c_double
        call scifort_sph_harm_y_all_f64( &
            3_c_int, 5_c_int, 5_c_int, 4_c_int, 2_c_int, 0.7_c_double, 0.4_c_double, 2_c_int, c_values, status)
        if (status /= 0) error stop 212
        if (maxval(abs(c_values(1,:,:,:,:)-real(values,dp))) > 1.0e-12_dp) error stop 312
        if (maxval(abs(c_values(2,:,:,:,:)-aimag(values))) > 1.0e-12_dp) error stop 412
    end block

    block
        real(dp), allocatable :: qn(:), qnd(:)
        real(c_double), allocatable :: c_qn(:)
        real(c_double), allocatable :: c_qnd(:)
        integer(c_int) :: status
        integer :: native_status
        call lqn(n=4, z=0.3_dp, qn=qn, qnd=qnd, status=native_status)
        if (native_status /= 0) error stop 113
        allocate(c_qn(size(qn,1)))
        c_qn = 99.0_c_double
        allocate(c_qnd(size(qnd,1)))
        c_qnd = 99.0_c_double
        call scifort_lqn_f64( &
            5_c_int, 4_c_int, 0.3_c_double, c_qn, c_qnd, status)
        if (status /= 0) error stop 213
        if (maxval(abs(c_qn-qn)) > 1.0e-12_dp) error stop 313
        if (maxval(abs(c_qnd-qnd)) > 1.0e-12_dp) error stop 313
    end block

    block
        real(dp), allocatable :: qmn(:, :), qmnd(:, :)
        real(c_double), allocatable :: c_qmn(:, :)
        real(c_double), allocatable :: c_qmnd(:, :)
        integer(c_int) :: status
        integer :: native_status
        call lqmn(m=2, n=4, z=0.3_dp, qmn=qmn, qmnd=qmnd, status=native_status)
        if (native_status /= 0) error stop 114
        allocate(c_qmn(size(qmn,1),size(qmn,2)))
        c_qmn = 99.0_c_double
        allocate(c_qmnd(size(qmnd,1),size(qmnd,2)))
        c_qmnd = 99.0_c_double
        call scifort_lqmn_f64( &
            3_c_int, 5_c_int, 2_c_int, 4_c_int, 0.3_c_double, c_qmn, c_qmnd, status)
        if (status /= 0) error stop 214
        if (maxval(abs(c_qmn-qmn)) > 1.0e-12_dp) error stop 314
        if (maxval(abs(c_qmnd-qmnd)) > 1.0e-12_dp) error stop 314
    end block

    block
        complex(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:, :)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = legendre_p(n=4, z=cmplx(0.3_dp,0.2_dp,dp))
        if (native_status /= 0) error stop 115
        allocate(c_value(2,size(value,1)))
        c_value = 99.0_c_double
        call scifort_complex_legendre_p_f64( &
            1_c_int, 4_c_int, [0.3_c_double,0.2_c_double], c_value, status)
        if (status /= 0) error stop 215
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-12_dp) error stop 315
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-12_dp) error stop 415
    end block

    block
        complex(dp), allocatable :: value(:)
        real(c_double), allocatable :: c_value(:, :)
        integer(c_int) :: status
        integer :: native_status
        allocate(value(1))
        native_status = 0
        value(1) = assoc_legendre_p(n=4, m=2, z=cmplx(0.3_dp,0.2_dp,dp), branch_cut=2, norm=.true.)
        if (native_status /= 0) error stop 116
        allocate(c_value(2,size(value,1)))
        c_value = 99.0_c_double
        call scifort_complex_assoc_legendre_p_f64( &
            1_c_int, 4_c_int, 2_c_int, [0.3_c_double,0.2_c_double], 2_c_int, 1_c_int, c_value, status)
        if (status /= 0) error stop 216
        if (maxval(abs(c_value(1,:)-real(value,dp))) > 1.0e-12_dp) error stop 316
        if (maxval(abs(c_value(2,:)-aimag(value))) > 1.0e-12_dp) error stop 416
    end block

    block
        complex(dp), allocatable :: values(:)
        real(c_double), allocatable :: c_values(:, :)
        integer(c_int) :: status
        integer :: native_status
        allocate(values(0:2))
        native_status = 0
        call legendre_p_derivatives(n=4, z=cmplx(0.3_dp,0.2_dp,dp), diff_n=2, values=values)
        if (native_status /= 0) error stop 117
        allocate(c_values(2,size(values,1)))
        c_values = 99.0_c_double
        call scifort_complex_legendre_p_derivatives_f64( &
            3_c_int, 1_c_int, 4_c_int, [0.3_c_double,0.2_c_double], 2_c_int, c_values, status)
        if (status /= 0) error stop 217
        if (maxval(abs(c_values(1,:)-real(values,dp))) > 1.0e-12_dp) error stop 317
        if (maxval(abs(c_values(2,:)-aimag(values))) > 1.0e-12_dp) error stop 417
    end block

    block
        complex(dp), allocatable :: values(:)
        real(c_double), allocatable :: c_values(:, :)
        integer(c_int) :: status
        integer :: native_status
        allocate(values(0:2))
        native_status = 0
        call assoc_legendre_p_derivatives(n=4, m=2, z=cmplx(0.3_dp,0.2_dp,dp), diff_n=2, branch_cut=2, &
            norm=.true., values=values)
        if (native_status /= 0) error stop 118
        allocate(c_values(2,size(values,1)))
        c_values = 99.0_c_double
        call scifort_complex_assoc_legendre_p_derivatives_f64( &
            3_c_int, 1_c_int, 4_c_int, 2_c_int, [0.3_c_double,0.2_c_double], 2_c_int, 2_c_int, 1_c_int, c_values, status)
        if (status /= 0) error stop 218
        if (maxval(abs(c_values(1,:)-real(values,dp))) > 1.0e-12_dp) error stop 318
        if (maxval(abs(c_values(2,:)-aimag(values))) > 1.0e-12_dp) error stop 418
    end block

    block
        complex(dp), allocatable :: values(:, :)
        real(c_double), allocatable :: c_values(:, :, :)
        integer(c_int) :: status
        integer :: native_status
        call legendre_p_all(n=4, z=cmplx(0.3_dp,0.2_dp,dp), diff_n=2, values=values, status=native_status)
        if (native_status /= 0) error stop 119
        allocate(c_values(2,size(values,1),size(values,2)))
        c_values = 99.0_c_double
        call scifort_complex_legendre_p_all_f64( &
            3_c_int, 5_c_int, 1_c_int, 4_c_int, [0.3_c_double,0.2_c_double], 2_c_int, c_values, status)
        if (status /= 0) error stop 219
        if (maxval(abs(c_values(1,:,:)-real(values,dp))) > 1.0e-12_dp) error stop 319
        if (maxval(abs(c_values(2,:,:)-aimag(values))) > 1.0e-12_dp) error stop 419
    end block

    block
        complex(dp), allocatable :: values(:, :, :)
        real(c_double), allocatable :: c_values(:, :, :, :)
        integer(c_int) :: status
        integer :: native_status
        call assoc_legendre_p_all(n=4, m=2, z=cmplx(0.3_dp,0.2_dp,dp), diff_n=2, branch_cut=2, norm=.true., &
            values=values, status=native_status)
        if (native_status /= 0) error stop 120
        allocate(c_values(2,size(values,1),size(values,2),size(values,3)))
        c_values = 99.0_c_double
        call scifort_complex_assoc_legendre_p_all_f64( &
            3_c_int, 5_c_int, 5_c_int, 1_c_int, 4_c_int, 2_c_int, [0.3_c_double,0.2_c_double], 2_c_int, 2_c_int, &
            1_c_int, c_values, status)
        if (status /= 0) error stop 220
        if (maxval(abs(c_values(1,:,:,:)-real(values,dp))) > 1.0e-12_dp) error stop 320
        if (maxval(abs(c_values(2,:,:,:)-aimag(values))) > 1.0e-12_dp) error stop 420
    end block

    block
        complex(dp), allocatable :: qn(:), qnd(:)
        real(c_double), allocatable :: c_qn(:, :)
        real(c_double), allocatable :: c_qnd(:, :)
        integer(c_int) :: status
        integer :: native_status
        call lqn(n=4, z=cmplx(0.3_dp,0.2_dp,dp), qn=qn, qnd=qnd, status=native_status)
        if (native_status /= 0) error stop 121
        allocate(c_qn(2,size(qn,1)))
        c_qn = 99.0_c_double
        allocate(c_qnd(2,size(qnd,1)))
        c_qnd = 99.0_c_double
        call scifort_complex_lqn_f64( &
            5_c_int, 1_c_int, 4_c_int, [0.3_c_double,0.2_c_double], c_qn, c_qnd, status)
        if (status /= 0) error stop 221
        if (maxval(abs(c_qn(1,:)-real(qn,dp))) > 1.0e-12_dp) error stop 321
        if (maxval(abs(c_qn(2,:)-aimag(qn))) > 1.0e-12_dp) error stop 421
        if (maxval(abs(c_qnd(1,:)-real(qnd,dp))) > 1.0e-12_dp) error stop 321
        if (maxval(abs(c_qnd(2,:)-aimag(qnd))) > 1.0e-12_dp) error stop 421
    end block

    block
        complex(dp), allocatable :: qmn(:, :), qmnd(:, :)
        real(c_double), allocatable :: c_qmn(:, :, :)
        real(c_double), allocatable :: c_qmnd(:, :, :)
        integer(c_int) :: status
        integer :: native_status
        call lqmn(m=2, n=4, z=cmplx(0.3_dp,0.2_dp,dp), qmn=qmn, qmnd=qmnd, status=native_status)
        if (native_status /= 0) error stop 122
        allocate(c_qmn(2,size(qmn,1),size(qmn,2)))
        c_qmn = 99.0_c_double
        allocate(c_qmnd(2,size(qmnd,1),size(qmnd,2)))
        c_qmnd = 99.0_c_double
        call scifort_complex_lqmn_f64( &
            3_c_int, 5_c_int, 1_c_int, 2_c_int, 4_c_int, [0.3_c_double,0.2_c_double], c_qmn, c_qmnd, status)
        if (status /= 0) error stop 222
        if (maxval(abs(c_qmn(1,:,:)-real(qmn,dp))) > 1.0e-12_dp) error stop 322
        if (maxval(abs(c_qmn(2,:,:)-aimag(qmn))) > 1.0e-12_dp) error stop 422
        if (maxval(abs(c_qmnd(1,:,:)-real(qmnd,dp))) > 1.0e-12_dp) error stop 322
        if (maxval(abs(c_qmnd(2,:,:)-aimag(qmnd))) > 1.0e-12_dp) error stop 422
    end block

    print *, "test_associated_legendre_c_api: PASS"
end program test_associated_legendre_c_api
