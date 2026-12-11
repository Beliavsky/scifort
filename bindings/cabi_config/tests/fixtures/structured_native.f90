! SPDX-License-Identifier: MIT
program structured_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_toeplitz, only: toeplitz,solve_toeplitz
    use scifort_linalg_banded_eigen, only: eigh_tridiagonal,eigvalsh_tridiagonal,eig_banded,eigvals_banded
    use scifort_c_api_generated_toeplitz_rr
    use scifort_c_api_generated_toeplitz_rr_matrix
    use scifort_c_api_generated_toeplitz_rc
    use scifort_c_api_generated_toeplitz_rc_matrix
    use scifort_c_api_generated_toeplitz_cr
    use scifort_c_api_generated_toeplitz_cr_matrix
    use scifort_c_api_generated_toeplitz_cc
    use scifort_c_api_generated_toeplitz_cc_matrix
    use scifort_c_api_generated_tridiagonal_eigen
    use scifort_c_api_generated_banded_eigen_real
    use scifort_c_api_generated_banded_eigen_complex
    implicit none
    integer :: checks
    checks=0
    block
        ! toeplitz_rr.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_c(n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=.2_dp
        do i=1,n
            n_b(i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=.2_dp
        n_check_finite=.true.
        c_used_dense=-71
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_rr_solve_toeplitz_f64( &
            n=int(n,c_int), &
            c=n_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL toeplitz_rr.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_rr.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_rr.toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_c(n)
        real(dp) :: n_t(n,m)
        real(c_double) :: c_t(n,m)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(m)
        n_c=0
        n_c(1)=4
        n_c(2)=.2_dp
        c_t=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=.2_dp
        call toeplitz( &
            c=n_c, &
            t=n_t, &
            status=n_status, &
            r=n_r)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_rr_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=n_c, &
            t=c_t, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r)
        if (c_status/=0) error stop 3
        if (any(c_t/=n_t)) then
            print *, 'FAIL toeplitz_rr.toeplitz: t'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_rr_matrix.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_c(n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=.2_dp
        do i=1,n
            do jj=1,h
                n_b(i,jj)=real(i+jj,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=.2_dp
        n_check_finite=.true.
        c_used_dense=-71
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_rr_matrix_solve_toeplitz_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            c=n_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL toeplitz_rr_matrix.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_rr_matrix.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_rc.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_c(n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=.2_dp
        do i=1,n
            n_b(i)=cmplx(real(i,dp),.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=.2_dp
        n_check_finite=.true.
        c_used_dense=-71
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_rc_solve_toeplitz_f64( &
            n=int(n,c_int), &
            c=n_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL toeplitz_rc.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_rc.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_rc_matrix.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_c(n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_r(n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=.2_dp
        do i=1,n
            do jj=1,h
                n_b(i,jj)=cmplx(real(i+jj,dp),.1_dp*(i-jj),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=.2_dp
        n_check_finite=.true.
        c_used_dense=-71
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_rc_matrix_solve_toeplitz_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            c=n_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=n_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL toeplitz_rc_matrix.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_rc_matrix.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_cr.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_b(n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(n)
        real(c_double) :: c_r(2,n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=cmplx(.2_dp,.1_dp,dp)
        do i=1,n
            n_b(i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=cmplx(.2_dp,.1_dp,dp)
        n_check_finite=.true.
        c_used_dense=-71
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_cr_solve_toeplitz_f64( &
            n=int(n,c_int), &
            c=c_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL toeplitz_cr.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_cr.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_cr_matrix.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        real(dp) :: n_b(n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(n)
        real(c_double) :: c_r(2,n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=cmplx(.2_dp,.1_dp,dp)
        do i=1,n
            do jj=1,h
                n_b(i,jj)=real(i+jj,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=cmplx(.2_dp,.1_dp,dp)
        n_check_finite=.true.
        c_used_dense=-71
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_cr_matrix_solve_toeplitz_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            c=c_c, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL toeplitz_cr_matrix.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_cr_matrix.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_cc.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(n)
        real(c_double) :: c_r(2,n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=cmplx(.2_dp,.1_dp,dp)
        do i=1,n
            n_b(i)=cmplx(real(i,dp),.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=cmplx(.2_dp,.1_dp,dp)
        n_check_finite=.true.
        c_used_dense=-71
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_cc_solve_toeplitz_f64( &
            n=int(n,c_int), &
            c=c_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL toeplitz_cc.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_cc.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_cc.toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_t(n,m)
        real(c_double) :: c_t(2,n,m)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(m)
        real(c_double) :: c_r(2,m)
        n_c=0
        n_c(1)=4
        n_c(2)=cmplx(.2_dp,.1_dp,dp)
        c_t=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=cmplx(.2_dp,.1_dp,dp)
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call toeplitz( &
            c=n_c, &
            t=n_t, &
            status=n_status, &
            r=n_r)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_cc_toeplitz_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            c=c_c, &
            t=c_t, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_t(1,:,:),c_t(2,:,:),kind=dp)/=n_t)) then
            print *, 'FAIL toeplitz_cc.toeplitz: t'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! toeplitz_cc_matrix.solve_toeplitz.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_c(n)
        real(c_double) :: c_c(2,n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_r(n)
        real(c_double) :: c_r(2,n)
        logical :: n_check_finite
        logical :: n_used_dense
        integer(c_int) :: c_used_dense
        n_c=0
        n_c(1)=4
        n_c(2)=cmplx(.2_dp,.1_dp,dp)
        do i=1,n
            do jj=1,h
                n_b(i,jj)=cmplx(real(i+jj,dp),.1_dp*(i-jj),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_r=0
        n_r(1)=4
        n_r(1)=99
        n_r(2)=cmplx(.2_dp,.1_dp,dp)
        n_check_finite=.true.
        c_used_dense=-71
        c_c(1,:)=real(n_c,dp)
        c_c(2,:)=aimag(n_c)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_r(1,:)=real(n_r,dp)
        c_r(2,:)=aimag(n_r)
        call solve_toeplitz( &
            c=n_c, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            r=n_r, &
            check_finite=n_check_finite, &
            used_dense=n_used_dense)
        if (n_status/=0) error stop 2
        call scifort_toeplitz_cc_matrix_solve_toeplitz_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            c=c_c, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            has_row=1_c_int, &
            r=c_r, &
            check_finite=1_c_int, &
            used_dense=c_used_dense)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL toeplitz_cc_matrix.solve_toeplitz: x'
            error stop 4
        end if
        if (c_used_dense/=merge(1_c_int,0_c_int,n_used_dense)) then
            print *, 'FAIL toeplitz_cc_matrix.solve_toeplitz: used_dense'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! tridiagonal_eigen.eigh_tridiagonal.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_d(n)
        real(dp) :: n_e(ne)
        real(dp) :: n_w(k)
        real(c_double) :: c_w(k)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_z(n,j)
        real(c_double) :: c_z(n,j)
        integer :: n_max_iterations
        integer :: n_subset_by_index(p)
        real(dp) :: n_subset_by_value(q)
        integer :: n_num_selected
        integer(c_int) :: c_num_selected
        real(dp) :: n_tol
        n_d=[2.0_dp,3.0_dp,4.0_dp]
        n_e=.1_dp
        c_w=-71
        c_status=-71
        c_z=-71
        n_max_iterations=120
        n_subset_by_index=[1,3]
        n_subset_by_value=[-10.0_dp,10.0_dp]
        c_num_selected=-71
        n_tol=0
        call eigh_tridiagonal( &
            d=n_d, &
            e=n_e, &
            w=n_w, &
            status=n_status, &
            z=n_z, &
            num_selected=n_num_selected, &
            eigenvector_method='auto')
        if (n_status/=0) error stop 2
        call scifort_tridiagonal_eigen_eigh_tridiagonal_f64( &
            n=int(n,c_int), &
            ne=int(ne,c_int), &
            k=int(k,c_int), &
            j=int(j,c_int), &
            p=int(p,c_int), &
            q=int(q,c_int), &
            d=n_d, &
            e=n_e, &
            w=c_w, &
            status=c_status, &
            want_z=1_c_int, &
            z=c_z, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            has_subset_index=0_c_int, &
            subset_by_index=n_subset_by_index, &
            has_subset_value=0_c_int, &
            subset_by_value=n_subset_by_value, &
            num_selected=c_num_selected, &
            has_tol=0_c_int, &
            tol=n_tol, &
            eigenvector_method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_w/=n_w)) then
            print *, 'FAIL tridiagonal_eigen.eigh_tridiagonal: w'
            error stop 4
        end if
        if (any(c_z/=n_z)) then
            print *, 'FAIL tridiagonal_eigen.eigh_tridiagonal: z'
            error stop 4
        end if
        if (c_num_selected/=n_num_selected) then
            print *, 'FAIL tridiagonal_eigen.eigh_tridiagonal: num_selected'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! tridiagonal_eigen.eigvalsh_tridiagonal.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_d(n)
        real(dp) :: n_e(ne)
        real(dp) :: n_w(k)
        real(c_double) :: c_w(k)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_max_iterations
        integer :: n_subset_by_index(p)
        real(dp) :: n_subset_by_value(q)
        integer :: n_num_selected
        integer(c_int) :: c_num_selected
        real(dp) :: n_tol
        n_d=[2.0_dp,3.0_dp,4.0_dp]
        n_e=.1_dp
        c_w=-71
        c_status=-71
        n_max_iterations=120
        n_subset_by_index=[1,3]
        n_subset_by_value=[-10.0_dp,10.0_dp]
        c_num_selected=-71
        n_tol=0
        call eigvalsh_tridiagonal( &
            d=n_d, &
            e=n_e, &
            w=n_w, &
            status=n_status, &
            num_selected=n_num_selected)
        if (n_status/=0) error stop 2
        call scifort_tridiagonal_eigen_eigvalsh_tridiagonal_f64( &
            n=int(n,c_int), &
            ne=int(ne,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            q=int(q,c_int), &
            d=n_d, &
            e=n_e, &
            w=c_w, &
            status=c_status, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            has_subset_index=0_c_int, &
            subset_by_index=n_subset_by_index, &
            has_subset_value=0_c_int, &
            subset_by_value=n_subset_by_value, &
            num_selected=c_num_selected, &
            has_tol=0_c_int, &
            tol=n_tol)
        if (c_status/=0) error stop 3
        if (any(c_w/=n_w)) then
            print *, 'FAIL tridiagonal_eigen.eigvalsh_tridiagonal: w'
            error stop 4
        end if
        if (c_num_selected/=n_num_selected) then
            print *, 'FAIL tridiagonal_eigen.eigvalsh_tridiagonal: num_selected'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_eigen_real.eig_banded.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_ab(r,n)
        real(dp) :: n_w(k)
        real(c_double) :: c_w(k)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_z(n,j)
        real(c_double) :: c_z(n,j)
        logical :: n_lower
        integer :: n_max_iterations
        integer :: n_subset_by_index(p)
        real(dp) :: n_subset_by_value(q)
        integer :: n_num_selected
        integer(c_int) :: c_num_selected
        real(dp) :: n_tol
        n_ab=0
        do i=1,n
            n_ab(r,i)=i+1
        end do
        n_ab(r-1,2)=.1_dp
        c_w=-71
        c_status=-71
        c_z=-71
        n_lower=.false.
        n_max_iterations=120
        n_subset_by_index=[1,3]
        n_subset_by_value=[-10.0_dp,10.0_dp]
        c_num_selected=-71
        n_tol=0
        call eig_banded( &
            ab=n_ab, &
            w=n_w, &
            status=n_status, &
            z=n_z, &
            lower=n_lower, &
            num_selected=n_num_selected, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_banded_eigen_real_eig_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            j=int(j,c_int), &
            p=int(p,c_int), &
            q=int(q,c_int), &
            ab=n_ab, &
            w=c_w, &
            status=c_status, &
            want_z=1_c_int, &
            z=c_z, &
            lower=0_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            has_subset_index=0_c_int, &
            subset_by_index=n_subset_by_index, &
            has_subset_value=0_c_int, &
            subset_by_value=n_subset_by_value, &
            num_selected=c_num_selected, &
            has_tol=0_c_int, &
            tol=n_tol, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_w/=n_w)) then
            print *, 'FAIL banded_eigen_real.eig_banded: w'
            error stop 4
        end if
        if (any(c_z/=n_z)) then
            print *, 'FAIL banded_eigen_real.eig_banded: z'
            error stop 4
        end if
        if (c_num_selected/=n_num_selected) then
            print *, 'FAIL banded_eigen_real.eig_banded: num_selected'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_eigen_real.eigvals_banded.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        real(dp) :: n_ab(r,n)
        real(dp) :: n_w(k)
        real(c_double) :: c_w(k)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        integer :: n_max_iterations
        integer :: n_subset_by_index(p)
        real(dp) :: n_subset_by_value(q)
        integer :: n_num_selected
        integer(c_int) :: c_num_selected
        real(dp) :: n_tol
        n_ab=0
        do i=1,n
            n_ab(r,i)=i+1
        end do
        n_ab(r-1,2)=.1_dp
        c_w=-71
        c_status=-71
        n_lower=.false.
        n_max_iterations=120
        n_subset_by_index=[1,3]
        n_subset_by_value=[-10.0_dp,10.0_dp]
        c_num_selected=-71
        n_tol=0
        call eigvals_banded( &
            ab=n_ab, &
            w=n_w, &
            status=n_status, &
            lower=n_lower, &
            num_selected=n_num_selected, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_banded_eigen_real_eigvals_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            q=int(q,c_int), &
            ab=n_ab, &
            w=c_w, &
            status=c_status, &
            lower=0_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            has_subset_index=0_c_int, &
            subset_by_index=n_subset_by_index, &
            has_subset_value=0_c_int, &
            subset_by_value=n_subset_by_value, &
            num_selected=c_num_selected, &
            has_tol=0_c_int, &
            tol=n_tol, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_w/=n_w)) then
            print *, 'FAIL banded_eigen_real.eigvals_banded: w'
            error stop 4
        end if
        if (c_num_selected/=n_num_selected) then
            print *, 'FAIL banded_eigen_real.eigvals_banded: num_selected'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_eigen_complex.eig_banded.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        real(dp) :: n_w(k)
        real(c_double) :: c_w(k)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_z(n,j)
        real(c_double) :: c_z(2,n,j)
        logical :: n_lower
        integer :: n_max_iterations
        integer :: n_subset_by_index(p)
        real(dp) :: n_subset_by_value(q)
        integer :: n_num_selected
        integer(c_int) :: c_num_selected
        real(dp) :: n_tol
        n_ab=0
        do i=1,n
            n_ab(r,i)=i+1
        end do
        n_ab(r-1,2)=cmplx(.1_dp,.05_dp,dp)
        c_w=-71
        c_status=-71
        c_z=-71
        n_lower=.false.
        n_max_iterations=120
        n_subset_by_index=[1,3]
        n_subset_by_value=[-10.0_dp,10.0_dp]
        c_num_selected=-71
        n_tol=0
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        call eig_banded( &
            ab=n_ab, &
            w=n_w, &
            status=n_status, &
            z=n_z, &
            lower=n_lower, &
            num_selected=n_num_selected, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_banded_eigen_complex_eig_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            j=int(j,c_int), &
            p=int(p,c_int), &
            q=int(q,c_int), &
            ab=c_ab, &
            w=c_w, &
            status=c_status, &
            want_z=1_c_int, &
            z=c_z, &
            lower=0_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            has_subset_index=0_c_int, &
            subset_by_index=n_subset_by_index, &
            has_subset_value=0_c_int, &
            subset_by_value=n_subset_by_value, &
            num_selected=c_num_selected, &
            has_tol=0_c_int, &
            tol=n_tol, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_w/=n_w)) then
            print *, 'FAIL banded_eigen_complex.eig_banded: w'
            error stop 4
        end if
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) then
            print *, 'FAIL banded_eigen_complex.eig_banded: z'
            error stop 4
        end if
        if (c_num_selected/=n_num_selected) then
            print *, 'FAIL banded_eigen_complex.eig_banded: num_selected'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_eigen_complex.eigvals_banded.
        integer, parameter :: n=3,m=4,h=2,r=2,ne=2,k=3,j=3,p=2,q=2
        integer :: i,jj
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        real(dp) :: n_w(k)
        real(c_double) :: c_w(k)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        integer :: n_max_iterations
        integer :: n_subset_by_index(p)
        real(dp) :: n_subset_by_value(q)
        integer :: n_num_selected
        integer(c_int) :: c_num_selected
        real(dp) :: n_tol
        n_ab=0
        do i=1,n
            n_ab(r,i)=i+1
        end do
        n_ab(r-1,2)=cmplx(.1_dp,.05_dp,dp)
        c_w=-71
        c_status=-71
        n_lower=.false.
        n_max_iterations=120
        n_subset_by_index=[1,3]
        n_subset_by_value=[-10.0_dp,10.0_dp]
        c_num_selected=-71
        n_tol=0
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        call eigvals_banded( &
            ab=n_ab, &
            w=n_w, &
            status=n_status, &
            lower=n_lower, &
            num_selected=n_num_selected, &
            method='auto')
        if (n_status/=0) error stop 2
        call scifort_banded_eigen_complex_eigvals_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            p=int(p,c_int), &
            q=int(q,c_int), &
            ab=c_ab, &
            w=c_w, &
            status=c_status, &
            lower=0_c_int, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            has_subset_index=0_c_int, &
            subset_by_index=n_subset_by_index, &
            has_subset_value=0_c_int, &
            subset_by_value=n_subset_by_value, &
            num_selected=c_num_selected, &
            has_tol=0_c_int, &
            tol=n_tol, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_w/=n_w)) then
            print *, 'FAIL banded_eigen_complex.eigvals_banded: w'
            error stop 4
        end if
        if (c_num_selected/=n_num_selected) then
            print *, 'FAIL banded_eigen_complex.eigvals_banded: num_selected'
            error stop 4
        end if
        checks=checks+1
    end block
    if (checks/=16) error stop 5
    print *, 'Structured native/C exact agreement passed for 16 overloads'
end program
