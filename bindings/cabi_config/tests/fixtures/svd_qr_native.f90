! SPDX-License-Identifier: MIT
program svd_qr_native_comparison
    use iso_c_binding, only : c_int,c_double
    use scifort_kinds, only : dp
    use scifort_linalg_svd, only : svd,svdvals,diagsvd,pinv,svd_lstsq,cond2,matrix_rank
    use scifort_linalg_qr, only : qr,qr_factor,qr_unpack,qr_solve,lstsq
    use scifort_c_api_generated_svd_real
    use scifort_c_api_generated_svd_complex
    use scifort_c_api_generated_qr_real
    use scifort_c_api_generated_qr_complex
    use scifort_c_api_generated_qr_real_matrix
    use scifort_c_api_generated_qr_complex_matrix
    implicit none
    integer :: checks
    checks=0
    block
        ! svd_real.cond2; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_condition
        real(c_double) :: c_condition
        integer :: n_status
        integer :: n_max_sweeps
        real(dp) :: setup_a(m,n)
        n_a=0
        n_condition=0
        c_condition=-71
        n_status=0
        n_max_sweeps=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call cond2( &
            a=n_a, &
            condition=n_condition, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_cond2_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            condition=c_condition, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int)
        if (c_status/=0) error stop 3
        if (c_condition/=n_condition) then
            print *, 'FAIL scifort_cond2_f64: condition'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_real.diagsvd; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_s(k)
        integer :: n_m
        integer :: n_n
        real(dp) :: n_d(r,c)
        real(c_double) :: c_d(r,c)
        integer :: n_status
        n_s=0
        n_m=0
        n_n=0
        n_d=0
        c_d=-71
        n_status=0
        n_s=[3.0_dp,2.0_dp,1.0_dp]
        n_m=m
        n_n=n
        call diagsvd( &
            s=n_s, &
            m=n_m, &
            n=n_n, &
            d=n_d, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_diagsvd_f64( &
            k=int(k,c_int), &
            r=int(r,c_int), &
            c=int(c,c_int), &
            s=n_s, &
            m=n_m, &
            n=n_n, &
            d=c_d, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_d/=n_d)) then
            print *, 'FAIL scifort_diagsvd_f64: d'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_real.matrix_rank; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        integer :: n_rank
        integer(c_int) :: c_rank
        integer :: n_status
        real(dp) :: n_tol
        integer :: n_max_sweeps
        real(dp) :: setup_a(m,n)
        n_a=0
        n_rank=0
        c_rank=-71
        n_status=0
        n_tol=0
        n_max_sweeps=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call matrix_rank( &
            a=n_a, &
            rank=n_rank, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_rank_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            rank=c_rank, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=-7.0_dp, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int)
        if (c_status/=0) error stop 3
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_matrix_rank_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_real.pinv; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_ap(n,m)
        real(c_double) :: c_ap(n,m)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        real(dp) :: setup_a(m,n)
        n_a=0
        n_ap=0
        c_ap=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call pinv( &
            a=n_a, &
            ap=n_ap, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_pinv_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            ap=c_ap, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(c_ap/=n_ap)) then
            print *, 'FAIL scifort_pinv_f64: ap'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_pinv_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_real.svd; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_u(m,nu)
        real(c_double) :: c_u(m,nu)
        real(dp) :: n_s(k)
        real(c_double) :: c_s(k)
        real(dp) :: n_vh(nv,n)
        real(c_double) :: c_vh(nv,n)
        integer :: n_status
        integer :: n_max_sweeps
        logical :: n_full_matrices
        real(dp) :: setup_a(m,n)
        n_a=0
        n_u=0
        c_u=-71
        n_s=0
        c_s=-71
        n_vh=0
        c_vh=-71
        n_status=0
        n_max_sweeps=0
        n_full_matrices=.false.
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call svd( &
            a=n_a, &
            u=n_u, &
            s=n_s, &
            vh=n_vh, &
            status=n_status, &
            full_matrices=n_full_matrices)
        if (n_status/=0) error stop 2
        call scifort_svd_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nu=int(nu,c_int), &
            k=int(k,c_int), &
            nv=int(nv,c_int), &
            a=n_a, &
            u=c_u, &
            s=c_s, &
            vh=c_vh, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int, &
            full_matrices=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_u/=n_u)) then
            print *, 'FAIL scifort_svd_f64: u'
            error stop 4
        end if
        if (any(c_s/=n_s)) then
            print *, 'FAIL scifort_svd_f64: s'
            error stop 4
        end if
        if (any(c_vh/=n_vh)) then
            print *, 'FAIL scifort_svd_f64: vh'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_real.svd_lstsq; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_b(m,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        real(dp) :: setup_a(m,n)
        n_a=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        do i=1,m
            do j=1,h
                n_b(i,j)=real(i+j,dp)/5.0_dp
            end do
        end do
        call svd_lstsq( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_svd_lstsq_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            a=n_a, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL scifort_svd_lstsq_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_svd_lstsq_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_real.svdvals; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_s(k)
        real(c_double) :: c_s(k)
        integer :: n_status
        integer :: n_max_sweeps
        real(dp) :: setup_a(m,n)
        n_a=0
        n_s=0
        c_s=-71
        n_status=0
        n_max_sweeps=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call svdvals( &
            a=n_a, &
            s=n_s, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_svdvals_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            s=c_s, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int)
        if (c_status/=0) error stop 3
        if (any(c_s/=n_s)) then
            print *, 'FAIL scifort_svdvals_f64: s'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_complex.cond2; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        real(dp) :: n_condition
        real(c_double) :: c_condition
        integer :: n_status
        integer :: n_max_sweeps
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_condition=0
        c_condition=-71
        n_status=0
        n_max_sweeps=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call cond2( &
            a=n_a, &
            condition=n_condition, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_cond2_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=ci_a, &
            condition=c_condition, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int)
        if (c_status/=0) error stop 3
        if (c_condition/=n_condition) then
            print *, 'FAIL scifort_complex_cond2_f64: condition'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_complex.matrix_rank; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        integer :: n_rank
        integer(c_int) :: c_rank
        integer :: n_status
        real(dp) :: n_tol
        integer :: n_max_sweeps
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_rank=0
        c_rank=-71
        n_status=0
        n_tol=0
        n_max_sweeps=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call matrix_rank( &
            a=n_a, &
            rank=n_rank, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_matrix_rank_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=ci_a, &
            rank=c_rank, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=-7.0_dp, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int)
        if (c_status/=0) error stop 3
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_matrix_rank_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_complex.pinv; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_ap(n,m)
        real(c_double) :: c_ap(2,n,m)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_ap=0
        c_ap=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call pinv( &
            a=n_a, &
            ap=n_ap, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_complex_pinv_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=ci_a, &
            ap=c_ap, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_ap(1,:,:),c_ap(2,:,:),kind=dp)/=n_ap)) then
            print *, 'FAIL scifort_complex_pinv_f64: ap'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_pinv_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_complex.svd; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_u(m,nu)
        real(c_double) :: c_u(2,m,nu)
        real(dp) :: n_s(k)
        real(c_double) :: c_s(k)
        complex(dp) :: n_vh(nv,n)
        real(c_double) :: c_vh(2,nv,n)
        integer :: n_status
        integer :: n_max_sweeps
        logical :: n_full_matrices
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_u=0
        c_u=-71
        n_s=0
        c_s=-71
        n_vh=0
        c_vh=-71
        n_status=0
        n_max_sweeps=0
        n_full_matrices=.false.
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call svd( &
            a=n_a, &
            u=n_u, &
            s=n_s, &
            vh=n_vh, &
            status=n_status, &
            full_matrices=n_full_matrices)
        if (n_status/=0) error stop 2
        call scifort_complex_svd_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            nu=int(nu,c_int), &
            k=int(k,c_int), &
            nv=int(nv,c_int), &
            a=ci_a, &
            u=c_u, &
            s=c_s, &
            vh=c_vh, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int, &
            full_matrices=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_u(1,:,:),c_u(2,:,:),kind=dp)/=n_u)) then
            print *, 'FAIL scifort_complex_svd_f64: u'
            error stop 4
        end if
        if (any(c_s/=n_s)) then
            print *, 'FAIL scifort_complex_svd_f64: s'
            error stop 4
        end if
        if (any(cmplx(c_vh(1,:,:),c_vh(2,:,:),kind=dp)/=n_vh)) then
            print *, 'FAIL scifort_complex_svd_f64: vh'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_complex.svd_lstsq; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_b(m,h)
        real(c_double) :: ci_b(2,m,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        do i=1,m
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp)/5.0_dp,.02_dp*(i-j),kind=dp)
            end do
        end do
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        ci_b(1,:,:)=real(n_b,dp)
        ci_b(2,:,:)=aimag(n_b)
        call svd_lstsq( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_complex_svd_lstsq_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            a=ci_a, &
            b=ci_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL scifort_complex_svd_lstsq_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_svd_lstsq_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! svd_complex.svdvals; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        real(dp) :: n_s(k)
        real(c_double) :: c_s(k)
        integer :: n_status
        integer :: n_max_sweeps
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_s=0
        c_s=-71
        n_status=0
        n_max_sweeps=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call svdvals( &
            a=n_a, &
            s=n_s, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_svdvals_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=ci_a, &
            s=c_s, &
            status=c_status, &
            has_max_sweeps=0_c_int, &
            max_sweeps=-7_c_int)
        if (c_status/=0) error stop 3
        if (any(c_s/=n_s)) then
            print *, 'FAIL scifort_complex_svdvals_f64: s'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.lstsq; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_b(m)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        integer :: n_method
        real(dp) :: setup_a(m,n)
        n_a=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        n_method=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        do i=1,m
            n_b(i)=real(i,dp)/5.0_dp
        end do
        call lstsq( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_lstsq_vector_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL scifort_lstsq_vector_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_lstsq_vector_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.qr; optional pivot selection 0.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_q(m,qcols)
        real(c_double) :: c_q(m,qcols)
        real(dp) :: n_r(qcols,n)
        real(c_double) :: c_r(qcols,n)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        real(dp) :: setup_a(m,n)
        n_a=0
        n_q=0
        c_q=-71
        n_r=0
        c_r=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call qr( &
            a=n_a, &
            q=n_q, &
            r=n_r, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_qr_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            qcols=int(qcols,c_int), &
            a=n_a, &
            q=c_q, &
            r=c_r, &
            status=c_status, &
            want_pivots=0_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(c_q/=n_q)) then
            print *, 'FAIL scifort_qr_f64: q'
            error stop 4
        end if
        if (any(c_r/=n_r)) then
            print *, 'FAIL scifort_qr_f64: r'
            error stop 4
        end if
        if (any(c_pivots/=-71)) then
            print *, 'FAIL scifort_qr_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.qr; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_q(m,qcols)
        real(c_double) :: c_q(m,qcols)
        real(dp) :: n_r(qcols,n)
        real(c_double) :: c_r(qcols,n)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        real(dp) :: setup_a(m,n)
        n_a=0
        n_q=0
        c_q=-71
        n_r=0
        c_r=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call qr( &
            a=n_a, &
            q=n_q, &
            r=n_r, &
            status=n_status, &
            pivots=n_pivots)
        if (n_status/=0) error stop 2
        call scifort_qr_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            qcols=int(qcols,c_int), &
            a=n_a, &
            q=c_q, &
            r=c_r, &
            status=c_status, &
            want_pivots=1_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(c_q/=n_q)) then
            print *, 'FAIL scifort_qr_f64: q'
            error stop 4
        end if
        if (any(c_r/=n_r)) then
            print *, 'FAIL scifort_qr_f64: r'
            error stop 4
        end if
        if (any(c_pivots/=n_pivots)) then
            print *, 'FAIL scifort_qr_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.qr_factor; optional pivot selection 0.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_af(m,n)
        real(c_double) :: c_af(m,n)
        real(dp) :: n_tau(k)
        real(c_double) :: c_tau(k)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        real(dp) :: setup_a(m,n)
        n_a=0
        n_af=0
        c_af=-71
        n_tau=0
        c_tau=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call qr_factor( &
            a=n_a, &
            af=n_af, &
            tau=n_tau, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_qr_factor_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            af=c_af, &
            tau=c_tau, &
            status=c_status, &
            want_pivots=0_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(c_af/=n_af)) then
            print *, 'FAIL scifort_qr_factor_f64: af'
            error stop 4
        end if
        if (any(c_tau/=n_tau)) then
            print *, 'FAIL scifort_qr_factor_f64: tau'
            error stop 4
        end if
        if (any(c_pivots/=-71)) then
            print *, 'FAIL scifort_qr_factor_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.qr_factor; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_af(m,n)
        real(c_double) :: c_af(m,n)
        real(dp) :: n_tau(k)
        real(c_double) :: c_tau(k)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        real(dp) :: setup_a(m,n)
        n_a=0
        n_af=0
        c_af=-71
        n_tau=0
        c_tau=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        call qr_factor( &
            a=n_a, &
            af=n_af, &
            tau=n_tau, &
            status=n_status, &
            pivots=n_pivots)
        if (n_status/=0) error stop 2
        call scifort_qr_factor_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            af=c_af, &
            tau=c_tau, &
            status=c_status, &
            want_pivots=1_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(c_af/=n_af)) then
            print *, 'FAIL scifort_qr_factor_f64: af'
            error stop 4
        end if
        if (any(c_tau/=n_tau)) then
            print *, 'FAIL scifort_qr_factor_f64: tau'
            error stop 4
        end if
        if (any(c_pivots/=n_pivots)) then
            print *, 'FAIL scifort_qr_factor_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.qr_solve; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_af(m,n)
        real(dp) :: n_tau(k)
        integer :: n_pivots(p)
        real(dp) :: n_b(m)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        real(dp) :: setup_a(m,n)
        n_af=0
        n_tau=0
        n_pivots=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        call qr_factor(setup_a,n_af,n_tau,setup_status,setup_pivots)
        if (setup_status/=0) error stop 1
        n_pivots=setup_pivots
        do i=1,m
            n_b(i)=real(i,dp)/5.0_dp
        end do
        call qr_solve( &
            af=n_af, &
            tau=n_tau, &
            pivots=n_pivots, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_qr_solve_vector_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            af=n_af, &
            tau=n_tau, &
            pivots=n_pivots, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL scifort_qr_solve_vector_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_qr_solve_vector_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real.qr_unpack; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_af(m,n)
        real(dp) :: n_tau(k)
        real(dp) :: n_q(m,qcols)
        real(c_double) :: c_q(m,qcols)
        real(dp) :: n_r(qcols,n)
        real(c_double) :: c_r(qcols,n)
        integer :: n_status
        real(dp) :: setup_a(m,n)
        n_af=0
        n_tau=0
        n_q=0
        c_q=-71
        n_r=0
        c_r=-71
        n_status=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        call qr_factor(setup_a,n_af,n_tau,setup_status,setup_pivots)
        if (setup_status/=0) error stop 1
        call qr_unpack( &
            af=n_af, &
            tau=n_tau, &
            q=n_q, &
            r=n_r, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_qr_unpack_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            qcols=int(qcols,c_int), &
            af=n_af, &
            tau=n_tau, &
            q=c_q, &
            r=c_r, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_q/=n_q)) then
            print *, 'FAIL scifort_qr_unpack_f64: q'
            error stop 4
        end if
        if (any(c_r/=n_r)) then
            print *, 'FAIL scifort_qr_unpack_f64: r'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.lstsq; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_b(m)
        real(c_double) :: ci_b(2,m)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        integer :: n_method
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        n_method=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        do i=1,m
            n_b(i)=cmplx(real(i,dp)/5.0_dp,.02_dp*i,kind=dp)
        end do
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        ci_b(1,:)=real(n_b,dp)
        ci_b(2,:)=aimag(n_b)
        call lstsq( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_complex_lstsq_vector_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=ci_a, &
            b=ci_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL scifort_complex_lstsq_vector_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_lstsq_vector_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.qr; optional pivot selection 0.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_q(m,qcols)
        real(c_double) :: c_q(2,m,qcols)
        complex(dp) :: n_r(qcols,n)
        real(c_double) :: c_r(2,qcols,n)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_q=0
        c_q=-71
        n_r=0
        c_r=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call qr( &
            a=n_a, &
            q=n_q, &
            r=n_r, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            qcols=int(qcols,c_int), &
            a=ci_a, &
            q=c_q, &
            r=c_r, &
            status=c_status, &
            want_pivots=0_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) then
            print *, 'FAIL scifort_complex_qr_f64: q'
            error stop 4
        end if
        if (any(cmplx(c_r(1,:,:),c_r(2,:,:),kind=dp)/=n_r)) then
            print *, 'FAIL scifort_complex_qr_f64: r'
            error stop 4
        end if
        if (any(c_pivots/=-71)) then
            print *, 'FAIL scifort_complex_qr_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.qr; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_q(m,qcols)
        real(c_double) :: c_q(2,m,qcols)
        complex(dp) :: n_r(qcols,n)
        real(c_double) :: c_r(2,qcols,n)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_q=0
        c_q=-71
        n_r=0
        c_r=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call qr( &
            a=n_a, &
            q=n_q, &
            r=n_r, &
            status=n_status, &
            pivots=n_pivots)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            qcols=int(qcols,c_int), &
            a=ci_a, &
            q=c_q, &
            r=c_r, &
            status=c_status, &
            want_pivots=1_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) then
            print *, 'FAIL scifort_complex_qr_f64: q'
            error stop 4
        end if
        if (any(cmplx(c_r(1,:,:),c_r(2,:,:),kind=dp)/=n_r)) then
            print *, 'FAIL scifort_complex_qr_f64: r'
            error stop 4
        end if
        if (any(c_pivots/=n_pivots)) then
            print *, 'FAIL scifort_complex_qr_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.qr_factor; optional pivot selection 0.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_af(m,n)
        real(c_double) :: c_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: c_tau(2,k)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_af=0
        c_af=-71
        n_tau=0
        c_tau=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call qr_factor( &
            a=n_a, &
            af=n_af, &
            tau=n_tau, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_factor_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=ci_a, &
            af=c_af, &
            tau=c_tau, &
            status=c_status, &
            want_pivots=0_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_af(1,:,:),c_af(2,:,:),kind=dp)/=n_af)) then
            print *, 'FAIL scifort_complex_qr_factor_f64: af'
            error stop 4
        end if
        if (any(cmplx(c_tau(1,:),c_tau(2,:),kind=dp)/=n_tau)) then
            print *, 'FAIL scifort_complex_qr_factor_f64: tau'
            error stop 4
        end if
        if (any(c_pivots/=-71)) then
            print *, 'FAIL scifort_complex_qr_factor_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.qr_factor; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_af(m,n)
        real(c_double) :: c_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: c_tau(2,k)
        integer :: n_status
        integer :: n_pivots(n)
        integer(c_int) :: c_pivots(n)
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_af=0
        c_af=-71
        n_tau=0
        c_tau=-71
        n_status=0
        n_pivots=0
        c_pivots=-71
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        call qr_factor( &
            a=n_a, &
            af=n_af, &
            tau=n_tau, &
            status=n_status, &
            pivots=n_pivots)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_factor_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=ci_a, &
            af=c_af, &
            tau=c_tau, &
            status=c_status, &
            want_pivots=1_c_int, &
            pivots=c_pivots)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_af(1,:,:),c_af(2,:,:),kind=dp)/=n_af)) then
            print *, 'FAIL scifort_complex_qr_factor_f64: af'
            error stop 4
        end if
        if (any(cmplx(c_tau(1,:),c_tau(2,:),kind=dp)/=n_tau)) then
            print *, 'FAIL scifort_complex_qr_factor_f64: tau'
            error stop 4
        end if
        if (any(c_pivots/=n_pivots)) then
            print *, 'FAIL scifort_complex_qr_factor_f64: pivots'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.qr_solve; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_af(m,n)
        real(c_double) :: ci_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: ci_tau(2,k)
        integer :: n_pivots(p)
        complex(dp) :: n_b(m)
        real(c_double) :: ci_b(2,m)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        complex(dp) :: setup_a(m,n)
        n_af=0
        n_tau=0
        n_pivots=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        call qr_factor(setup_a,n_af,n_tau,setup_status,setup_pivots)
        if (setup_status/=0) error stop 1
        n_pivots=setup_pivots
        do i=1,m
            n_b(i)=cmplx(real(i,dp)/5.0_dp,.02_dp*i,kind=dp)
        end do
        ci_af(1,:,:)=real(n_af,dp)
        ci_af(2,:,:)=aimag(n_af)
        ci_tau(1,:)=real(n_tau,dp)
        ci_tau(2,:)=aimag(n_tau)
        ci_b(1,:)=real(n_b,dp)
        ci_b(2,:)=aimag(n_b)
        call qr_solve( &
            af=n_af, &
            tau=n_tau, &
            pivots=n_pivots, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_solve_vector_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            af=ci_af, &
            tau=ci_tau, &
            pivots=n_pivots, &
            b=ci_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL scifort_complex_qr_solve_vector_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_qr_solve_vector_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex.qr_unpack; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_af(m,n)
        real(c_double) :: ci_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: ci_tau(2,k)
        complex(dp) :: n_q(m,qcols)
        real(c_double) :: c_q(2,m,qcols)
        complex(dp) :: n_r(qcols,n)
        real(c_double) :: c_r(2,qcols,n)
        integer :: n_status
        complex(dp) :: setup_a(m,n)
        n_af=0
        n_tau=0
        n_q=0
        c_q=-71
        n_r=0
        c_r=-71
        n_status=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        call qr_factor(setup_a,n_af,n_tau,setup_status,setup_pivots)
        if (setup_status/=0) error stop 1
        ci_af(1,:,:)=real(n_af,dp)
        ci_af(2,:,:)=aimag(n_af)
        ci_tau(1,:)=real(n_tau,dp)
        ci_tau(2,:)=aimag(n_tau)
        call qr_unpack( &
            af=n_af, &
            tau=n_tau, &
            q=n_q, &
            r=n_r, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_unpack_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            qcols=int(qcols,c_int), &
            af=ci_af, &
            tau=ci_tau, &
            q=c_q, &
            r=c_r, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_q(1,:,:),c_q(2,:,:),kind=dp)/=n_q)) then
            print *, 'FAIL scifort_complex_qr_unpack_f64: q'
            error stop 4
        end if
        if (any(cmplx(c_r(1,:,:),c_r(2,:,:),kind=dp)/=n_r)) then
            print *, 'FAIL scifort_complex_qr_unpack_f64: r'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real_matrix.lstsq; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_b(m,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        integer :: n_method
        real(dp) :: setup_a(m,n)
        n_a=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        n_method=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        do i=1,m
            do j=1,h
                n_b(i,j)=real(i+j,dp)/5.0_dp
            end do
        end do
        call lstsq( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_lstsq_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            a=n_a, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL scifort_lstsq_matrix_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_lstsq_matrix_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_real_matrix.qr_solve; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        real(dp) :: n_af(m,n)
        real(dp) :: n_tau(k)
        integer :: n_pivots(p)
        real(dp) :: n_b(m,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        real(dp) :: setup_a(m,n)
        n_af=0
        n_tau=0
        n_pivots=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=real(i+2*j,dp)/11.0_dp
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        call qr_factor(setup_a,n_af,n_tau,setup_status,setup_pivots)
        if (setup_status/=0) error stop 1
        n_pivots=setup_pivots
        do i=1,m
            do j=1,h
                n_b(i,j)=real(i+j,dp)/5.0_dp
            end do
        end do
        call qr_solve( &
            af=n_af, &
            tau=n_tau, &
            pivots=n_pivots, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_qr_solve_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            h=int(h,c_int), &
            af=n_af, &
            tau=n_tau, &
            pivots=n_pivots, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL scifort_qr_solve_matrix_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_qr_solve_matrix_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex_matrix.lstsq; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: ci_a(2,m,n)
        complex(dp) :: n_b(m,h)
        real(c_double) :: ci_b(2,m,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        integer :: n_method
        complex(dp) :: setup_a(m,n)
        n_a=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        n_method=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        n_a=setup_a
        do i=1,m
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp)/5.0_dp,.02_dp*(i-j),kind=dp)
            end do
        end do
        ci_a(1,:,:)=real(n_a,dp)
        ci_a(2,:,:)=aimag(n_a)
        ci_b(1,:,:)=real(n_b,dp)
        ci_b(2,:,:)=aimag(n_b)
        call lstsq( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_complex_lstsq_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            a=ci_a, &
            b=ci_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL scifort_complex_lstsq_matrix_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_lstsq_matrix_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! qr_complex_matrix.qr_solve; optional pivot selection 1.
        integer, parameter :: m=4,n=3,k=3,h=2,nu=3,nv=3,qcols=3,p=3,r=4,c=3
        integer :: i,j,setup_status
        integer :: setup_pivots(n)
        integer(c_int) :: c_status
        complex(dp) :: n_af(m,n)
        real(c_double) :: ci_af(2,m,n)
        complex(dp) :: n_tau(k)
        real(c_double) :: ci_tau(2,k)
        integer :: n_pivots(p)
        complex(dp) :: n_b(m,h)
        real(c_double) :: ci_b(2,m,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer :: n_rank
        integer(c_int) :: c_rank
        real(dp) :: n_rcond
        complex(dp) :: setup_a(m,n)
        n_af=0
        n_tau=0
        n_pivots=0
        n_b=0
        n_x=0
        c_x=-71
        n_status=0
        n_rank=0
        c_rank=-71
        n_rcond=0
        do j=1,n
            do i=1,m
                setup_a(i,j)=cmplx(real(i+2*j,dp)/11.0_dp,.03_dp*(i-j),kind=dp)
                if (i==j) setup_a(i,j)=setup_a(i,j)+2
            end do
        end do
        call qr_factor(setup_a,n_af,n_tau,setup_status,setup_pivots)
        if (setup_status/=0) error stop 1
        n_pivots=setup_pivots
        do i=1,m
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp)/5.0_dp,.02_dp*(i-j),kind=dp)
            end do
        end do
        ci_af(1,:,:)=real(n_af,dp)
        ci_af(2,:,:)=aimag(n_af)
        ci_tau(1,:)=real(n_tau,dp)
        ci_tau(2,:)=aimag(n_tau)
        ci_b(1,:,:)=real(n_b,dp)
        ci_b(2,:,:)=aimag(n_b)
        call qr_solve( &
            af=n_af, &
            tau=n_tau, &
            pivots=n_pivots, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            rank=n_rank)
        if (n_status/=0) error stop 2
        call scifort_complex_qr_solve_matrix_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            h=int(h,c_int), &
            af=ci_af, &
            tau=ci_tau, &
            pivots=n_pivots, &
            b=ci_b, &
            x=c_x, &
            status=c_status, &
            want_rank=1_c_int, &
            rank=c_rank, &
            has_rcond=0_c_int, &
            rcond=-7.0_dp)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL scifort_complex_qr_solve_matrix_f64: x'
            error stop 4
        end if
        if (c_rank/=n_rank) then
            print *, 'FAIL scifort_complex_qr_solve_matrix_f64: rank'
            error stop 4
        end if
        checks=checks+1
    end block
    print *, 'SVD/QR native/C exact agreement passed for 27 overloads; cases=',checks
end program
