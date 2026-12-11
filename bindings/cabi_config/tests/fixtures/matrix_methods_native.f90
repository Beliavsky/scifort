! SPDX-License-Identifier: MIT
program matrix_methods_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_hessenberg, only: hessenberg
    use scifort_linalg_polar, only: polar
    use scifort_linalg_pinvh, only: pinvh
    use scifort_linalg_expm, only: expm
    use scifort_linalg_expm_frechet, only: expm_frechet
    use scifort_c_api_generated_hessenberg_real
    use scifort_c_api_generated_hessenberg_complex
    use scifort_c_api_generated_polar_real
    use scifort_c_api_generated_polar_complex
    use scifort_c_api_generated_pinvh_real
    use scifort_c_api_generated_pinvh_real_batch
    use scifort_c_api_generated_pinvh_complex
    use scifort_c_api_generated_pinvh_complex_batch
    use scifort_c_api_generated_expm_real
    use scifort_c_api_generated_expm_real_batch
    use scifort_c_api_generated_expm_complex
    use scifort_c_api_generated_expm_complex_batch
    use scifort_c_api_generated_expm_frechet_real
    use scifort_c_api_generated_expm_frechet_complex
    implicit none
    integer :: checks
    checks=0
    block
        ! hessenberg_real.hessenberg.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(n,n)
        real(dp) :: n_h(n,n)
        real(c_double) :: c_h(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_q(n,n)
        real(c_double) :: c_q(n,n)
        n_a=0
        do i=1,n
            n_a(i,i)=.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_h=-71
        c_status=-71
        c_q=-71
        call hessenberg( &
            a=n_a, &
            h=n_h, &
            status=n_status, &
            q=n_q)
        if (n_status/=0) error stop 2
        call scifort_hessenberg_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            h=c_h, &
            status=c_status, &
            want_q=1_c_int, &
            q=c_q)
        if (c_status/=0) error stop 3
        if (any(c_h/=n_h)) then
            print *, 'FAIL hessenberg_real.hessenberg: h'
            error stop 4
        end if
        if (any(c_q/=n_q)) then
            print *, 'FAIL hessenberg_real.hessenberg: q'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! hessenberg_complex.hessenberg.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_h(n,n)
        real(c_double) :: c_h(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        n_a=0
        do i=1,n
            n_a(i,i)=cmplx(.1_dp*i,.02_dp*i,dp)
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_h=-71
        c_status=-71
        c_q=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call hessenberg( &
            a=n_a, &
            h=n_h, &
            status=n_status, &
            q=n_q)
        if (n_status/=0) error stop 2
        call scifort_hessenberg_complex_f64( &
            n=int(n,c_int), &
            a=c_a, &
            h=c_h, &
            status=c_status, &
            want_q=1_c_int, &
            q=c_q)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_h(1,:,:),c_h(2,:,:),kind=dp)/=n_h)) then
            print *, 'FAIL hessenberg_complex.hessenberg: h'
            error stop 4
        end if
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) then
            print *, 'FAIL hessenberg_complex.hessenberg: q'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! polar_real.polar.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(m,n)
        real(dp) :: n_u(m,n)
        real(c_double) :: c_u(m,n)
        real(dp) :: n_p(k,k)
        real(c_double) :: c_p(k,k)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        real(dp) :: n_orthogonality
        real(c_double) :: c_orthogonality
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_u=-71
        c_p=-71
        c_status=-71
        c_residual=-71
        c_orthogonality=-71
        n_max_sweeps=0
        call polar( &
            a=n_a, &
            u=n_u, &
            p=n_p, &
            status=n_status, &
            side='right', &
            residual=n_residual, &
            orthogonality=n_orthogonality)
        if (n_status/=0) error stop 2
        call scifort_polar_real_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            u=c_u, &
            p=c_p, &
            status=c_status, &
            side=0_c_int, &
            residual=c_residual, &
            orthogonality=c_orthogonality, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(c_u/=n_u)) then
            print *, 'FAIL polar_real.polar: u'
            error stop 4
        end if
        if (any(c_p/=n_p)) then
            print *, 'FAIL polar_real.polar: p'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL polar_real.polar: residual'
            error stop 4
        end if
        if (c_orthogonality/=n_orthogonality) then
            print *, 'FAIL polar_real.polar: orthogonality'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! polar_complex.polar.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_u(m,n)
        real(c_double) :: c_u(2,m,n)
        complex(dp) :: n_p(k,k)
        real(c_double) :: c_p(2,k,k)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        real(dp) :: n_orthogonality
        real(c_double) :: c_orthogonality
        integer :: n_max_sweeps
        n_a=0
        do i=1,n
            n_a(i,i)=cmplx(.1_dp*i,.02_dp*i,dp)
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_u=-71
        c_p=-71
        c_status=-71
        c_residual=-71
        c_orthogonality=-71
        n_max_sweeps=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call polar( &
            a=n_a, &
            u=n_u, &
            p=n_p, &
            status=n_status, &
            side='right', &
            residual=n_residual, &
            orthogonality=n_orthogonality)
        if (n_status/=0) error stop 2
        call scifort_polar_complex_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            u=c_u, &
            p=c_p, &
            status=c_status, &
            side=0_c_int, &
            residual=c_residual, &
            orthogonality=c_orthogonality, &
            has_max_sweeps=0_c_int, &
            max_sweeps=n_max_sweeps)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_u(1,:,:),c_u(2,:,:),kind=dp)/=n_u)) then
            print *, 'FAIL polar_complex.polar: u'
            error stop 4
        end if
        if (any(cmplx(c_p(1,:,:),c_p(2,:,:),kind=dp)/=n_p)) then
            print *, 'FAIL polar_complex.polar: p'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL polar_complex.polar: residual'
            error stop 4
        end if
        if (c_orthogonality/=n_orthogonality) then
            print *, 'FAIL polar_complex.polar: orthogonality'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! pinvh_real.pinvh.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(n,n)
        real(dp) :: n_inverse(n,n)
        real(c_double) :: c_inverse(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_atol
        real(dp) :: n_rtol
        logical :: n_lower
        logical :: n_check_finite
        integer :: n_max_iterations
        n_a=0
        do i=1,n
            n_a(i,i)=.1_dp*i
        end do
        n_a(1,2)=.01_dp
        n_a(2,1)=n_a(1,2)
        c_inverse=-71
        c_status=-71
        c_rank=-71
        n_atol=0
        n_rtol=0
        n_lower=.true.
        n_check_finite=.true.
        n_max_iterations=0
        call pinvh( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status, &
            rank=n_rank, &
            lower=n_lower, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_pinvh_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            inverse=c_inverse, &
            status=c_status, &
            rank=c_rank, &
            has_atol=0_c_int, &
            atol=n_atol, &
            has_rtol=0_c_int, &
            rtol=n_rtol, &
            lower=1_c_int, &
            check_finite=1_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations)
        if (c_status/=0) error stop 3
        if (any(c_inverse/=n_inverse)) then
            print *, 'FAIL pinvh_real.pinvh: inverse'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL pinvh_real.pinvh: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! pinvh_real_batch.pinvh.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(b,n,n)
        real(dp) :: n_inverse(b,n,n)
        real(c_double) :: c_inverse(b,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_rank(b)
        integer(c_int) :: c_rank(b)
        real(dp) :: n_atol
        real(dp) :: n_rtol
        logical :: n_lower
        logical :: n_check_finite
        integer :: n_max_iterations
        n_a=0
        do i=1,n
            do bb=1,b
                n_a(bb,i,i)=.1_dp*i
            end do
        end do
        c_inverse=-71
        c_status=-71
        c_rank=-71
        n_atol=0
        n_rtol=0
        n_lower=.true.
        n_check_finite=.true.
        n_max_iterations=0
        call pinvh( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status, &
            rank=n_rank, &
            lower=n_lower, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_pinvh_real_batch_f64( &
            b=int(b,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            inverse=c_inverse, &
            status=c_status, &
            rank=c_rank, &
            has_atol=0_c_int, &
            atol=n_atol, &
            has_rtol=0_c_int, &
            rtol=n_rtol, &
            lower=1_c_int, &
            check_finite=1_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations)
        if (c_status/=0) error stop 3
        if (any(c_inverse/=n_inverse)) then
            print *, 'FAIL pinvh_real_batch.pinvh: inverse'
            error stop 4
        end if
        if (any(c_rank/=n_rank)) then
            print *, 'FAIL pinvh_real_batch.pinvh: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! pinvh_complex.pinvh.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_inverse(n,n)
        real(c_double) :: c_inverse(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_atol
        real(dp) :: n_rtol
        logical :: n_lower
        logical :: n_check_finite
        integer :: n_max_iterations
        n_a=0
        do i=1,n
            n_a(i,i)=.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        n_a(2,1)=conjg(n_a(1,2))
        c_inverse=-71
        c_status=-71
        c_rank=-71
        n_atol=0
        n_rtol=0
        n_lower=.true.
        n_check_finite=.true.
        n_max_iterations=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call pinvh( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status, &
            rank=n_rank, &
            lower=n_lower, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_pinvh_complex_f64( &
            n=int(n,c_int), &
            a=c_a, &
            inverse=c_inverse, &
            status=c_status, &
            rank=c_rank, &
            has_atol=0_c_int, &
            atol=n_atol, &
            has_rtol=0_c_int, &
            rtol=n_rtol, &
            lower=1_c_int, &
            check_finite=1_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_inverse(1,:,:),c_inverse(2,:,:),kind=dp)/=n_inverse)) then
            print *, 'FAIL pinvh_complex.pinvh: inverse'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL pinvh_complex.pinvh: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! pinvh_complex_batch.pinvh.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(b,n,n)
        real(c_double) :: c_a(2,b,n,n)
        complex(dp) :: n_inverse(b,n,n)
        real(c_double) :: c_inverse(2,b,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_rank(b)
        integer(c_int) :: c_rank(b)
        real(dp) :: n_atol
        real(dp) :: n_rtol
        logical :: n_lower
        logical :: n_check_finite
        integer :: n_max_iterations
        n_a=0
        do i=1,n
            do bb=1,b
                n_a(bb,i,i)=.1_dp*i
            end do
        end do
        c_inverse=-71
        c_status=-71
        c_rank=-71
        n_atol=0
        n_rtol=0
        n_lower=.true.
        n_check_finite=.true.
        n_max_iterations=0
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call pinvh( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status, &
            rank=n_rank, &
            lower=n_lower, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_pinvh_complex_batch_f64( &
            b=int(b,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            inverse=c_inverse, &
            status=c_status, &
            rank=c_rank, &
            has_atol=0_c_int, &
            atol=n_atol, &
            has_rtol=0_c_int, &
            rtol=n_rtol, &
            lower=1_c_int, &
            check_finite=1_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_inverse(1,:,:,:),c_inverse(2,:,:,:),kind=dp)/=n_inverse)) then
            print *, 'FAIL pinvh_complex_batch.pinvh: inverse'
            error stop 4
        end if
        if (any(c_rank/=n_rank)) then
            print *, 'FAIL pinvh_complex_batch.pinvh: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_real.expm.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_scalings
        integer(c_int) :: c_scalings
        n_a=0
        do i=1,n
            n_a(i,i)=.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_x=-71
        c_status=-71
        c_scalings=-71
        call expm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            scalings=n_scalings)
        if (n_status/=0) error stop 2
        call scifort_expm_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status, &
            scalings=c_scalings)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL expm_real.expm: x'
            error stop 4
        end if
        if (c_scalings/=n_scalings) then
            print *, 'FAIL expm_real.expm: scalings'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_real_batch.expm.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(b,n,n)
        real(dp) :: n_x(b,n,n)
        real(c_double) :: c_x(b,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            do bb=1,b
                n_a(bb,i,i)=.1_dp*i
            end do
        end do
        c_x=-71
        c_status=-71
        call expm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_expm_real_batch_f64( &
            b=int(b,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL expm_real_batch.expm: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_complex.expm.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_scalings
        integer(c_int) :: c_scalings
        n_a=0
        do i=1,n
            n_a(i,i)=cmplx(.1_dp*i,.02_dp*i,dp)
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_x=-71
        c_status=-71
        c_scalings=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call expm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            scalings=n_scalings)
        if (n_status/=0) error stop 2
        call scifort_expm_complex_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status, &
            scalings=c_scalings)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL expm_complex.expm: x'
            error stop 4
        end if
        if (c_scalings/=n_scalings) then
            print *, 'FAIL expm_complex.expm: scalings'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_complex_batch.expm.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(b,n,n)
        real(c_double) :: c_a(2,b,n,n)
        complex(dp) :: n_x(b,n,n)
        real(c_double) :: c_x(2,b,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            do bb=1,b
                n_a(bb,i,i)=cmplx(.1_dp*i,.02_dp*i,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:,:)=real(n_a,dp)
        c_a(2,:,:,:)=aimag(n_a)
        call expm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_expm_complex_batch_f64( &
            b=int(b,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:,:),c_x(2,:,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL expm_complex_batch.expm: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_frechet_real.expm_frechet.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        real(dp) :: n_a(n,n)
        real(dp) :: n_e(n,n)
        real(dp) :: n_exp_a(n,n)
        real(c_double) :: c_exp_a(n,n)
        real(dp) :: n_frechet(n,n)
        real(c_double) :: c_frechet(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_tol
        integer :: n_max_terms
        integer :: n_terms
        integer(c_int) :: c_terms
        integer :: n_scalings
        integer(c_int) :: c_scalings
        n_a=0
        do i=1,n
            n_a(i,i)=.1_dp*i
        end do
        n_a(1,2)=.01_dp
        n_e=0
        do i=1,n
            n_e(i,i)=.5_dp
        end do
        c_exp_a=-71
        c_frechet=-71
        c_status=-71
        n_tol=0
        n_max_terms=0
        c_terms=-71
        c_scalings=-71
        call expm_frechet( &
            a=n_a, &
            e=n_e, &
            exp_a=n_exp_a, &
            frechet=n_frechet, &
            status=n_status, &
            terms=n_terms, &
            scalings=n_scalings)
        if (n_status/=0) error stop 2
        call scifort_expm_frechet_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            e=n_e, &
            exp_a=c_exp_a, &
            frechet=c_frechet, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_terms=0_c_int, &
            max_terms=n_max_terms, &
            terms=c_terms, &
            scalings=c_scalings)
        if (c_status/=0) error stop 3
        if (any(c_exp_a/=n_exp_a)) then
            print *, 'FAIL expm_frechet_real.expm_frechet: exp_a'
            error stop 4
        end if
        if (any(c_frechet/=n_frechet)) then
            print *, 'FAIL expm_frechet_real.expm_frechet: frechet'
            error stop 4
        end if
        if (c_terms/=n_terms) then
            print *, 'FAIL expm_frechet_real.expm_frechet: terms'
            error stop 4
        end if
        if (c_scalings/=n_scalings) then
            print *, 'FAIL expm_frechet_real.expm_frechet: scalings'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_frechet_complex.expm_frechet.
        integer, parameter :: n=3,m=4,k=3,b=2
        integer :: i,bb
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_e(n,n)
        real(c_double) :: c_e(2,n,n)
        complex(dp) :: n_exp_a(n,n)
        real(c_double) :: c_exp_a(2,n,n)
        complex(dp) :: n_frechet(n,n)
        real(c_double) :: c_frechet(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_tol
        integer :: n_max_terms
        integer :: n_terms
        integer(c_int) :: c_terms
        integer :: n_scalings
        integer(c_int) :: c_scalings
        n_a=0
        do i=1,n
            n_a(i,i)=cmplx(.1_dp*i,.02_dp*i,dp)
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        n_e=0
        do i=1,n
            n_e(i,i)=.5_dp
        end do
        c_exp_a=-71
        c_frechet=-71
        c_status=-71
        n_tol=0
        n_max_terms=0
        c_terms=-71
        c_scalings=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_e(1,:,:)=real(n_e,dp)
        c_e(2,:,:)=aimag(n_e)
        call expm_frechet( &
            a=n_a, &
            e=n_e, &
            exp_a=n_exp_a, &
            frechet=n_frechet, &
            status=n_status, &
            terms=n_terms, &
            scalings=n_scalings)
        if (n_status/=0) error stop 2
        call scifort_expm_frechet_complex_f64( &
            n=int(n,c_int), &
            a=c_a, &
            e=c_e, &
            exp_a=c_exp_a, &
            frechet=c_frechet, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_terms=0_c_int, &
            max_terms=n_max_terms, &
            terms=c_terms, &
            scalings=c_scalings)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_exp_a(1,:,:),c_exp_a(2,:,:),kind=dp)/=n_exp_a)) then
            print *, 'FAIL expm_frechet_complex.expm_frechet: exp_a'
            error stop 4
        end if
        if (any(cmplx(c_frechet(1,:,:),c_frechet(2,:,:),kind=dp)/=n_frechet)) then
            print *, 'FAIL expm_frechet_complex.expm_frechet: frechet'
            error stop 4
        end if
        if (c_terms/=n_terms) then
            print *, 'FAIL expm_frechet_complex.expm_frechet: terms'
            error stop 4
        end if
        if (c_scalings/=n_scalings) then
            print *, 'FAIL expm_frechet_complex.expm_frechet: scalings'
            error stop 4
        end if
        checks=checks+1
    end block
    if (checks/=14) error stop 5
    print *, 'Matrix methods native/C exact agreement passed for 14 overloads'
end program
