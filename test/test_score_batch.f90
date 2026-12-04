! SPDX-License-Identifier: MIT
program test_score_batch
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_ncf, only : scalar_0 => ncf_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_0 => ncf_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_0 => scifort_ncf_logpdf_derivatives_batch_f64
    use scifort_nct, only : scalar_1 => nct_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_1 => nct_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_1 => scifort_nct_logpdf_derivatives_batch_f64
    use scifort_ncx2, only : scalar_2 => ncx2_logpdf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_2 => ncx2_logpdf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_2 => scifort_ncx2_logpdf_derivatives_batch_f64
    use scifort_skellam, only : scalar_3 => skellam_logpmf_derivatives
    use scifort_score_batch_bridge, only : &
        batch_3 => skellam_logpmf_derivatives
    use scifort_c_api_generated_score_batch, only : &
        c_batch_3 => scifort_skellam_logpmf_derivatives_batch_f64
    use scifort_nchypergeom_fisher, only : scalar_4 => nchypergeom_fisher_logpmf_derivative_odds
    use scifort_score_batch_bridge, only : &
        batch_4 => nchypergeom_fisher_logpmf_derivative_odds
    use scifort_c_api_generated_score_batch, only : &
        c_batch_4 => scifort_nchypergeom_fisher_logpmf_derivative_odds_batch_f64
    use scifort_nchypergeom_wallenius, only : scalar_5 => nchypergeom_wallenius_logpmf_derivative_odds
    use scifort_score_batch_bridge, only : &
        batch_5 => nchypergeom_wallenius_logpmf_derivative_odds
    use scifort_c_api_generated_score_batch, only : &
        c_batch_5 => scifort_nchypergeom_wallenius_logpmf_derivative_odds_batch_f64
    implicit none
    call case_0()
    call case_1()
    call case_2()
    call case_3()
    call case_4()
    call case_5()
    print *, "test_score_batch: PASS"
contains
    subroutine case_0()
        real(c_double) :: x(3)
        real(c_double) :: dfn(3)
        real(c_double) :: dfd(3)
        real(c_double) :: nc(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: ddfn(3), c_ddfn(3), scalar_ddfn
        real(c_double) :: ddfd(3), c_ddfd(3), scalar_ddfd
        real(c_double) :: dnc(3), c_dnc(3), scalar_dnc
        real(c_double) :: dx(3), c_dx(3), scalar_dx
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        x = 1.5_dp
        dfn = 4.0_dp
        dfd = 9.0_dp
        nc = 2.0_dp
        dfn(2) = -1.0_dp
        call batch_0( &
            x, dfn, dfd, nc, &
            logf, ddfn, ddfd, dnc, dx, point, status)
        if (status /= 0) error stop 1
        call c_batch_0( &
            3_c_int, x, dfn, dfd, nc, &
            c_logf, c_ddfn, c_ddfd, c_dnc, c_dx, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_0( &
                x(j), dfn(j), dfd(j), nc(j), &
                scalar_logf, scalar_ddfn, scalar_ddfd, scalar_dnc, scalar_dx)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(ddfn(j),scalar_ddfn)
            call same(c_ddfn(j),scalar_ddfn)
            call same(ddfd(j),scalar_ddfd)
            call same(c_ddfd(j),scalar_ddfd)
            call same(dnc(j),scalar_dnc)
            call same(c_dnc(j),scalar_dnc)
            call same(dx(j),scalar_dx)
            call same(c_dx(j),scalar_dx)
        end do
        logf = 777.0_dp
        ddfn = 777.0_dp
        ddfd = 777.0_dp
        dnc = 777.0_dp
        dx = 777.0_dp
        point = 777
        call batch_0( &
            x(:2), dfn, dfd, nc, &
            logf, ddfn, ddfd, dnc, dx, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(ddfn /= 777.0_dp)) error stop 5
        if (any(ddfd /= 777.0_dp)) error stop 5
        if (any(dnc /= 777.0_dp)) error stop 5
        if (any(dx /= 777.0_dp)) error stop 5
        call batch_0( &
            x(:0), dfn(:0), dfd(:0), nc(:0), &
            logf(:0), ddfn(:0), ddfd(:0), dnc(:0), dx(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_0
    subroutine case_1()
        real(c_double) :: z(3)
        real(c_double) :: df(3)
        real(c_double) :: nc(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: ddf(3), c_ddf(3), scalar_ddf
        real(c_double) :: dnc(3), c_dnc(3), scalar_dnc
        real(c_double) :: dz(3), c_dz(3), scalar_dz
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        z = 0.7_dp
        df = 6.0_dp
        nc = 0.5_dp
        df(2) = -1.0_dp
        call batch_1( &
            z, df, nc, &
            logf, ddf, dnc, dz, point, status)
        if (status /= 0) error stop 1
        call c_batch_1( &
            3_c_int, z, df, nc, &
            c_logf, c_ddf, c_dnc, c_dz, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_1( &
                z(j), df(j), nc(j), &
                scalar_logf, scalar_ddf, scalar_dnc, scalar_dz)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(ddf(j),scalar_ddf)
            call same(c_ddf(j),scalar_ddf)
            call same(dnc(j),scalar_dnc)
            call same(c_dnc(j),scalar_dnc)
            call same(dz(j),scalar_dz)
            call same(c_dz(j),scalar_dz)
        end do
        logf = 777.0_dp
        ddf = 777.0_dp
        dnc = 777.0_dp
        dz = 777.0_dp
        point = 777
        call batch_1( &
            z(:2), df, nc, &
            logf, ddf, dnc, dz, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(ddf /= 777.0_dp)) error stop 5
        if (any(dnc /= 777.0_dp)) error stop 5
        if (any(dz /= 777.0_dp)) error stop 5
        call batch_1( &
            z(:0), df(:0), nc(:0), &
            logf(:0), ddf(:0), dnc(:0), dz(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_1
    subroutine case_2()
        real(c_double) :: x(3)
        real(c_double) :: df(3)
        real(c_double) :: nc(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: ddf(3), c_ddf(3), scalar_ddf
        real(c_double) :: dnc(3), c_dnc(3), scalar_dnc
        real(c_double) :: dx(3), c_dx(3), scalar_dx
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        x = 3.0_dp
        df = 5.0_dp
        nc = 2.0_dp
        df(2) = -1.0_dp
        call batch_2( &
            x, df, nc, &
            logf, ddf, dnc, dx, point, status)
        if (status /= 0) error stop 1
        call c_batch_2( &
            3_c_int, x, df, nc, &
            c_logf, c_ddf, c_dnc, c_dx, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_2( &
                x(j), df(j), nc(j), &
                scalar_logf, scalar_ddf, scalar_dnc, scalar_dx)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(ddf(j),scalar_ddf)
            call same(c_ddf(j),scalar_ddf)
            call same(dnc(j),scalar_dnc)
            call same(c_dnc(j),scalar_dnc)
            call same(dx(j),scalar_dx)
            call same(c_dx(j),scalar_dx)
        end do
        logf = 777.0_dp
        ddf = 777.0_dp
        dnc = 777.0_dp
        dx = 777.0_dp
        point = 777
        call batch_2( &
            x(:2), df, nc, &
            logf, ddf, dnc, dx, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(ddf /= 777.0_dp)) error stop 5
        if (any(dnc /= 777.0_dp)) error stop 5
        if (any(dx /= 777.0_dp)) error stop 5
        call batch_2( &
            x(:0), df(:0), nc(:0), &
            logf(:0), ddf(:0), dnc(:0), dx(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_2
    subroutine case_3()
        real(c_double) :: k(3)
        real(c_double) :: mu1(3)
        real(c_double) :: mu2(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dmu1(3), c_dmu1(3), scalar_dmu1
        real(c_double) :: dmu2(3), c_dmu2(3), scalar_dmu2
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        k = 1.0_dp
        mu1 = 3.0_dp
        mu2 = 2.0_dp
        mu1(2) = -1.0_dp
        call batch_3( &
            k, mu1, mu2, &
            logf, dmu1, dmu2, point, status)
        if (status /= 0) error stop 1
        call c_batch_3( &
            3_c_int, k, mu1, mu2, &
            c_logf, c_dmu1, c_dmu2, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_3( &
                k(j), mu1(j), mu2(j), &
                scalar_logf, scalar_dmu1, scalar_dmu2)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dmu1(j),scalar_dmu1)
            call same(c_dmu1(j),scalar_dmu1)
            call same(dmu2(j),scalar_dmu2)
            call same(c_dmu2(j),scalar_dmu2)
        end do
        logf = 777.0_dp
        dmu1 = 777.0_dp
        dmu2 = 777.0_dp
        point = 777
        call batch_3( &
            k(:2), mu1, mu2, &
            logf, dmu1, dmu2, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dmu1 /= 777.0_dp)) error stop 5
        if (any(dmu2 /= 777.0_dp)) error stop 5
        call batch_3( &
            k(:0), mu1(:0), mu2(:0), &
            logf(:0), dmu1(:0), dmu2(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_3
    subroutine case_4()
        real(c_double) :: count(3)
        real(c_double) :: m(3)
        real(c_double) :: n(3)
        real(c_double) :: draws(3)
        real(c_double) :: odds(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dodds(3), c_dodds(3), scalar_dodds
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        count = 2.0_dp
        m = 14.0_dp
        n = 6.0_dp
        draws = 5.0_dp
        odds = 1.5_dp
        odds(2) = -1.0_dp
        call batch_4( &
            count, m, n, draws, odds, &
            logf, dodds, point, status)
        if (status /= 0) error stop 1
        call c_batch_4( &
            3_c_int, count, m, n, draws, odds, &
            c_logf, c_dodds, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_4( &
                count(j), m(j), n(j), draws(j), odds(j), &
                scalar_logf, scalar_dodds)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dodds(j),scalar_dodds)
            call same(c_dodds(j),scalar_dodds)
        end do
        logf = 777.0_dp
        dodds = 777.0_dp
        point = 777
        call batch_4( &
            count(:2), m, n, draws, odds, &
            logf, dodds, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dodds /= 777.0_dp)) error stop 5
        call batch_4( &
            count(:0), m(:0), n(:0), draws(:0), odds(:0), &
            logf(:0), dodds(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_4
    subroutine case_5()
        real(c_double) :: count(3)
        real(c_double) :: m(3)
        real(c_double) :: n(3)
        real(c_double) :: draws(3)
        real(c_double) :: odds(3)
        real(c_double) :: logf(3), c_logf(3), scalar_logf
        real(c_double) :: dodds(3), c_dodds(3), scalar_dodds
        integer(c_int) :: point(3), c_point(3), status
        integer :: j

        count = 2.0_dp
        m = 14.0_dp
        n = 6.0_dp
        draws = 5.0_dp
        odds = 1.5_dp
        odds(2) = -1.0_dp
        call batch_5( &
            count, m, n, draws, odds, &
            logf, dodds, point, status)
        if (status /= 0) error stop 1
        call c_batch_5( &
            3_c_int, count, m, n, draws, odds, &
            c_logf, c_dodds, c_point, status)
        if (status /= 0 .or. any(point /= [0,1,0])) error stop 2
        if (any(c_point /= point)) error stop 3
        do j = 1, 3
            call scalar_5( &
                count(j), m(j), n(j), draws(j), odds(j), &
                scalar_logf, scalar_dodds)
            call same(logf(j),scalar_logf)
            call same(c_logf(j),scalar_logf)
            call same(dodds(j),scalar_dodds)
            call same(c_dodds(j),scalar_dodds)
        end do
        logf = 777.0_dp
        dodds = 777.0_dp
        point = 777
        call batch_5( &
            count(:2), m, n, draws, odds, &
            logf, dodds, point, status)
        if (status /= 1 .or. any(point /= 777)) error stop 4
        if (any(logf /= 777.0_dp)) error stop 5
        if (any(dodds /= 777.0_dp)) error stop 5
        call batch_5( &
            count(:0), m(:0), n(:0), draws(:0), odds(:0), &
            logf(:0), dodds(:0), point(:0), status)
        if (status /= 0 .or. any(point /= 777)) error stop 6
    end subroutine case_5
    subroutine same(a, b)
        real(dp), intent(in) :: a !! computed interface value
        real(dp), intent(in) :: b !! scalar native reference
        if (ieee_is_nan(a) .neqv. ieee_is_nan(b)) error stop 7
        if (.not. ieee_is_nan(b)) then
            if (a /= b) error stop 8
        end if
    end subroutine same
end program test_score_batch
