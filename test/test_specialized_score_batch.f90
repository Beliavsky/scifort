! SPDX-License-Identifier: MIT
program test_specialized_score_batch
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_gausshyper, only : scalar_0 => gausshyper_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_0 => gausshyper_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_0 => scifort_gausshyper_logpdf_derivatives_batch_f64
    use scifort_genhyperbolic, only : scalar_1 => genhyperbolic_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_1 => genhyperbolic_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_1 => scifort_genhyperbolic_logpdf_derivatives_batch_f64
    use scifort_geninvgauss, only : scalar_2 => geninvgauss_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_2 => geninvgauss_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_2 => scifort_geninvgauss_logpdf_derivatives_batch_f64
    use scifort_norminvgauss, only : scalar_3 => norminvgauss_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_3 => norminvgauss_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_3 => scifort_norminvgauss_logpdf_derivatives_batch_f64
    use scifort_landau, only : scalar_4 => landau_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_4 => landau_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_4 => scifort_landau_logpdf_derivatives_batch_f64
    use scifort_ksone, only : scalar_5 => ksone_logpdf_derivative
    use scifort_ksone, only : logpdf_5 => ksone_logpdf
    use scifort_score_batch_bridge, only : &
        batch_5 => ksone_logpdf_derivative
    use scifort_c_api_generated_score_batch, only : &
        c_batch_5 => scifort_ksone_logpdf_derivative_batch_f64
    use scifort_kstwo, only : scalar_6 => kstwo_logpdf_derivative
    use scifort_kstwo, only : logpdf_6 => kstwo_logpdf
    use scifort_score_batch_bridge, only : &
        batch_6 => kstwo_logpdf_derivative
    use scifort_c_api_generated_score_batch, only : &
        c_batch_6 => scifort_kstwo_logpdf_derivative_batch_f64
    use scifort_kstwobign, only : scalar_7 => kstwobign_logpdf_derivative
    use scifort_kstwobign, only : logpdf_7 => kstwobign_logpdf
    use scifort_score_batch_bridge, only : &
        batch_7 => kstwobign_logpdf_derivative
    use scifort_c_api_generated_score_batch, only : &
        c_batch_7 => scifort_kstwobign_logpdf_derivative_batch_f64
    use scifort_irwinhall, only : scalar_8 => irwinhall_logpdf_derivative
    use scifort_irwinhall, only : logpdf_8 => irwinhall_logpdf
    use scifort_score_batch_bridge, only : &
        batch_8 => irwinhall_logpdf_derivative
    use scifort_c_api_generated_score_batch, only : &
        c_batch_8 => scifort_irwinhall_logpdf_derivative_batch_f64
    implicit none
    call case_0()
    call case_1()
    call case_2()
    call case_3()
    call case_4()
    call case_5()
    call case_6()
    call case_7()
    call case_8()
    print *, "test_specialized_score_batch: PASS"
contains
    subroutine case_0()
        real(c_double) :: q(3)
        real(c_double) :: a(3)
        real(c_double) :: b(3)
        real(c_double) :: c(3)
        real(c_double) :: z(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: da(3), c_da(3), scalar_da
        real(c_double) :: db(3), c_db(3), scalar_db
        real(c_double) :: dc(3), c_dc(3), scalar_dc
        real(c_double) :: dz_shape(3), c_dz_shape(3), scalar_dz_shape
        real(c_double) :: dq(3), c_dq(3), scalar_dq
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        q = 0.37_dp
        a = 2.0_dp
        b = 3.0_dp
        c = 0.7_dp
        z = 0.5_dp
        a(2) = -1.0_dp
        call batch_0( &
            q, a, b, c, z, &
            logf, da, db, dc, dz_shape, dq, point, status)
        if (status /= 0) error stop 1
        call c_batch_0( &
            3_c_int, q, a, b, c, z, &
            c_logf, c_da, c_db, c_dc, c_dz_shape, c_dq, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_0( &
                q(j), a(j), b(j), c(j), z(j), &
                scalar_logf, scalar_da, scalar_db, scalar_dc, scalar_dz_shape, scalar_dq)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(da(j),scalar_da)
            call same(c_da(j),scalar_da)
            call same(db(j),scalar_db)
            call same(c_db(j),scalar_db)
            call same(dc(j),scalar_dc)
            call same(c_dc(j),scalar_dc)
            call same(dz_shape(j),scalar_dz_shape)
            call same(c_dz_shape(j),scalar_dz_shape)
            call same(dq(j),scalar_dq)
            call same(c_dq(j),scalar_dq)
        end do
        logf = 777.0_dp
        da = 777.0_dp
        db = 777.0_dp
        dc = 777.0_dp
        dz_shape = 777.0_dp
        dq = 777.0_dp
        point = 777
        call batch_0( &
            q(:2), a, b, c, z, &
            logf, da, db, dc, dz_shape, dq, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(da /= 777.0_dp)) error stop 5
        if (any(db /= 777.0_dp)) error stop 5
        if (any(dc /= 777.0_dp)) error stop 5
        if (any(dz_shape /= 777.0_dp)) error stop 5
        if (any(dq /= 777.0_dp)) error stop 5
        call batch_0( &
            q(:0), a(:0), b(:0), c(:0), z(:0), &
            logf(:0), da(:0), db(:0), dc(:0), dz_shape(:0), dq(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_0
    subroutine case_1()
        real(c_double) :: z(3)
        real(c_double) :: p(3)
        real(c_double) :: a(3)
        real(c_double) :: b(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dp_shape(3), c_dp_shape(3), scalar_dp_shape
        real(c_double) :: da(3), c_da(3), scalar_da
        real(c_double) :: db(3), c_db(3), scalar_db
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 0.4_dp
        p = 0.7_dp
        a = 2.5_dp
        b = 0.3_dp
        a(2) = -1.0_dp
        call batch_1( &
            z, p, a, b, &
            logf, dp_shape, da, db, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_1( &
            3_c_int, z, p, a, b, &
            c_logf, c_dp_shape, c_da, c_db, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_1( &
                z(j), p(j), a(j), b(j), &
                scalar_logf, scalar_dp_shape, scalar_da, scalar_db, scalar_dz)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dp_shape(j),scalar_dp_shape)
            call same(c_dp_shape(j),scalar_dp_shape)
            call same(da(j),scalar_da)
            call same(c_da(j),scalar_da)
            call same(db(j),scalar_db)
            call same(c_db(j),scalar_db)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        dp_shape = 777.0_dp
        da = 777.0_dp
        db = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_1( &
            z(:2), p, a, b, &
            logf, dp_shape, da, db, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dp_shape /= 777.0_dp)) error stop 5
        if (any(da /= 777.0_dp)) error stop 5
        if (any(db /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_1( &
            z(:0), p(:0), a(:0), b(:0), &
            logf(:0), dp_shape(:0), da(:0), db(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_1
    subroutine case_2()
        real(c_double) :: z(3)
        real(c_double) :: p(3)
        real(c_double) :: b(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dp_shape(3), c_dp_shape(3), scalar_dp_shape
        real(c_double) :: db_shape(3), c_db_shape(3), scalar_db_shape
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 1.2_dp
        p = 0.7_dp
        b = 2.0_dp
        b(2) = -1.0_dp
        call batch_2( &
            z, p, b, &
            logf, dp_shape, db_shape, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_2( &
            3_c_int, z, p, b, &
            c_logf, c_dp_shape, c_db_shape, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_2( &
                z(j), p(j), b(j), &
                scalar_logf, scalar_dp_shape, scalar_db_shape, scalar_dz)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dp_shape(j),scalar_dp_shape)
            call same(c_dp_shape(j),scalar_dp_shape)
            call same(db_shape(j),scalar_db_shape)
            call same(c_db_shape(j),scalar_db_shape)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        dp_shape = 777.0_dp
        db_shape = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_2( &
            z(:2), p, b, &
            logf, dp_shape, db_shape, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dp_shape /= 777.0_dp)) error stop 5
        if (any(db_shape /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_2( &
            z(:0), p(:0), b(:0), &
            logf(:0), dp_shape(:0), db_shape(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_2
    subroutine case_3()
        real(c_double) :: z(3)
        real(c_double) :: a(3)
        real(c_double) :: b(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: da(3), c_da(3), scalar_da
        real(c_double) :: db(3), c_db(3), scalar_db
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 0.4_dp
        a = 2.5_dp
        b = 0.3_dp
        a(2) = -1.0_dp
        call batch_3( &
            z, a, b, &
            logf, da, db, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_3( &
            3_c_int, z, a, b, &
            c_logf, c_da, c_db, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_3( &
                z(j), a(j), b(j), &
                scalar_logf, scalar_da, scalar_db, scalar_dz)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(da(j),scalar_da)
            call same(c_da(j),scalar_da)
            call same(db(j),scalar_db)
            call same(c_db(j),scalar_db)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        da = 777.0_dp
        db = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_3( &
            z(:2), a, b, &
            logf, da, db, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(da /= 777.0_dp)) error stop 5
        if (any(db /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_3( &
            z(:0), a(:0), b(:0), &
            logf(:0), da(:0), db(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_3
    subroutine case_4()
        real(c_double) :: z(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 0.4_dp
        z(2) = ieee_value(0.0_dp,ieee_positive_inf)
        call batch_4( &
            z, &
            logf, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_4( &
            3_c_int, z, &
            c_logf, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_4( &
                z(j), &
                scalar_logf, scalar_dz)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_4( &
            z(:2), &
            logf, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_4( &
            z(:0), &
            logf(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_4
    subroutine case_5()
        real(c_double) :: x(3)
        real(c_double) :: n(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dx(3), c_dx(3), scalar_dx
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        x = 0.37_dp
        n = 8.0_dp
        x(2) = 0.0_dp
        call batch_5( &
            x, n, &
            logf, dx, point, status)
        if (status /= 0) error stop 1
        call c_batch_5( &
            3_c_int, x, n, &
            c_logf, c_dx, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            scalar_logf = logpdf_5(x(j), n(j))
            scalar_dx = scalar_5(x(j), n(j))
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dx(j),scalar_dx)
            call same(c_dx(j),scalar_dx)
        end do
        logf = 777.0_dp
        dx = 777.0_dp
        point = 777
        call batch_5( &
            x(:2), n, &
            logf, dx, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dx /= 777.0_dp)) error stop 5
        call batch_5( &
            x(:0), n(:0), &
            logf(:0), dx(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_5
    subroutine case_6()
        real(c_double) :: z(3)
        real(c_double) :: n(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 0.63_dp
        n = 8.0_dp
        z(2) = 0.0_dp
        call batch_6( &
            z, n, &
            logf, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_6( &
            3_c_int, z, n, &
            c_logf, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            scalar_logf = logpdf_6(z(j), n(j))
            scalar_dz = scalar_6(z(j), n(j))
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_6( &
            z(:2), n, &
            logf, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_6( &
            z(:0), n(:0), &
            logf(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_6
    subroutine case_7()
        real(c_double) :: z(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 0.9_dp
        z(2) = 0.0_dp
        call batch_7( &
            z, &
            logf, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_7( &
            3_c_int, z, &
            c_logf, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            ! Nonpositive inputs are guarded before unsafe native derivative evaluation.
            if (j == 2) then
                if (.not. ieee_is_nan(logf(j)) .or. .not. ieee_is_nan(dz(j))) error stop 9
                if (.not. ieee_is_nan(c_logf(j)) .or. .not. ieee_is_nan(c_dz(j))) error stop 10
                cycle
            end if
            scalar_logf = logpdf_7(z(j))
            scalar_dz = scalar_7(z(j))
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_7( &
            z(:2), &
            logf, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_7( &
            z(:0), &
            logf(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_7
    subroutine case_8()
        real(c_double) :: x(3)
        real(c_double) :: n(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dx(3), c_dx(3), scalar_dx
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        x = 1.7_dp
        n = 4.0_dp
        x(2) = 0.0_dp
        call batch_8( &
            x, n, &
            logf, dx, point, status)
        if (status /= 0) error stop 1
        call c_batch_8( &
            3_c_int, x, n, &
            c_logf, c_dx, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            scalar_logf = logpdf_8(x(j), n(j))
            scalar_dx = scalar_8(x(j), n(j))
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dx(j),scalar_dx)
            call same(c_dx(j),scalar_dx)
        end do
        logf = 777.0_dp
        dx = 777.0_dp
        point = 777
        call batch_8( &
            x(:2), n, &
            logf, dx, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dx /= 777.0_dp)) error stop 5
        call batch_8( &
            x(:0), n(:0), &
            logf(:0), dx(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_8
    subroutine same(a, b)
        real(dp), intent(in) :: a !! computed interface value
        real(dp), intent(in) :: b !! scalar native reference
        if (ieee_is_nan(a) .neqv. ieee_is_nan(b)) error stop 7
        if (.not. ieee_is_nan(b)) then
            if (a /= b) error stop 8
        end if
    end subroutine same
end program test_specialized_score_batch
