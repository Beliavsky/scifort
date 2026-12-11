! SPDX-License-Identifier: MIT
program lu_eigen_native
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_lu, only: lu,lu_indices,lu_permuted
    use scifort_linalg_general_eigen, only: ordinary_eig=>eig,ordinary_eigvals=>eigvals
    use scifort_linalg_generalized_eigen, only: generalized_eig=>eig,generalized_eigvals=>eigvals
    use scifort_c_api_generated_lu_real
    use scifort_c_api_generated_eig_real
    use scifort_c_api_generated_lu_complex
    use scifort_c_api_generated_eig_complex
    use scifort_c_api_generated_generalized_eig_rr
    use scifort_c_api_generated_generalized_eig_rc
    use scifort_c_api_generated_generalized_eig_cr
    use scifort_c_api_generated_generalized_eig_cc
    implicit none
    integer :: checks
    checks=0
    block
        ! lu_real.lu; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_p(m,m)
        real(c_double) :: c_p(m,m)
        real(dp) :: n_l(m,k)
        real(c_double) :: c_l(m,k)
        real(dp) :: n_u(k,n)
        real(c_double) :: c_u(k,n)
        logical :: n_check_finite
        n_a=0
        do j=1,n
            do i=1,m
                if (i<=j) n_a(i,j)=real(i+2*j,dp)/13.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_p=-71
        c_l=-71
        c_u=-71
        n_check_finite=.true.
        call lu( &
            a=n_a, &
            p=n_p, &
            l=n_l, &
            u=n_u, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 1
        call scifort_lu_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            p=c_p, &
            l=c_l, &
            u=c_u, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 2
        if (any(c_p/=n_p)) then
            print *, 'FAIL lu_real.lu: p'
            error stop 3
        end if
        if (any(c_l/=n_l)) then
            print *, 'FAIL lu_real.lu: l'
            error stop 3
        end if
        if (any(c_u/=n_u)) then
            print *, 'FAIL lu_real.lu: u'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! lu_real.lu_indices; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        integer :: n_perm(m)
        integer(c_int) :: c_perm(m)
        real(dp) :: n_l(m,k)
        real(c_double) :: c_l(m,k)
        real(dp) :: n_u(k,n)
        real(c_double) :: c_u(k,n)
        logical :: n_check_finite
        n_a=0
        do j=1,n
            do i=1,m
                if (i<=j) n_a(i,j)=real(i+2*j,dp)/13.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_perm=-71
        c_l=-71
        c_u=-71
        n_check_finite=.true.
        call lu_indices( &
            a=n_a, &
            perm=n_perm, &
            l=n_l, &
            u=n_u, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 1
        call scifort_lu_indices_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            perm=c_perm, &
            l=c_l, &
            u=c_u, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 2
        if (any(c_perm/=n_perm)) then
            print *, 'FAIL lu_real.lu_indices: perm'
            error stop 3
        end if
        if (any(c_l/=n_l)) then
            print *, 'FAIL lu_real.lu_indices: l'
            error stop 3
        end if
        if (any(c_u/=n_u)) then
            print *, 'FAIL lu_real.lu_indices: u'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! lu_real.lu_permuted; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(m,n)
        real(dp) :: n_pl(m,k)
        real(c_double) :: c_pl(m,k)
        real(dp) :: n_u(k,n)
        real(c_double) :: c_u(k,n)
        logical :: n_check_finite
        n_a=0
        do j=1,n
            do i=1,m
                if (i<=j) n_a(i,j)=real(i+2*j,dp)/13.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_pl=-71
        c_u=-71
        n_check_finite=.true.
        call lu_permuted( &
            a=n_a, &
            pl=n_pl, &
            u=n_u, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 1
        call scifort_lu_permuted_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=n_a, &
            pl=c_pl, &
            u=c_u, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 2
        if (any(c_pl/=n_pl)) then
            print *, 'FAIL lu_real.lu_permuted: pl'
            error stop 3
        end if
        if (any(c_u/=n_u)) then
            print *, 'FAIL lu_real.lu_permuted: u'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! eig_real.eig; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_w=-71
        c_vr=-71
        c_vl=-71
        call ordinary_eig( &
            a=n_a, &
            w=n_w, &
            status=n_status)
        if (n_status/=0) error stop 1
        call scifort_eig_f64( &
            n=int(n,c_int), &
            a=n_a, &
            w=c_w, &
            status=c_status, &
            want_vr=0_c_int, &
            vr=c_vr, &
            want_vl=0_c_int, &
            vl=c_vl)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL eig_real.eig: w'
            error stop 3
        end if
        if (any(c_vr/=-71)) then
            print *, 'FAIL eig_real.eig: vr'
            error stop 3
        end if
        if (any(c_vl/=-71)) then
            print *, 'FAIL eig_real.eig: vl'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! eig_real.eig; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_w=-71
        c_vr=-71
        c_vl=-71
        call ordinary_eig( &
            a=n_a, &
            w=n_w, &
            status=n_status, &
            vr=n_vr, &
            vl=n_vl)
        if (n_status/=0) error stop 1
        call scifort_eig_f64( &
            n=int(n,c_int), &
            a=n_a, &
            w=c_w, &
            status=c_status, &
            want_vr=1_c_int, &
            vr=c_vr, &
            want_vl=1_c_int, &
            vl=c_vl)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL eig_real.eig: w'
            error stop 3
        end if
        if (any(cmplx(c_vr(1,:,:),c_vr(2,:,:),kind=dp)/=n_vr)) then
            print *, 'FAIL eig_real.eig: vr'
            error stop 3
        end if
        if (any(cmplx(c_vl(1,:,:),c_vl(2,:,:),kind=dp)/=n_vl)) then
            print *, 'FAIL eig_real.eig: vl'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! eig_real.eigvals; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_w=-71
        call ordinary_eigvals( &
            a=n_a, &
            w=n_w, &
            status=n_status)
        if (n_status/=0) error stop 1
        call scifort_eigvals_f64( &
            n=int(n,c_int), &
            a=n_a, &
            w=c_w, &
            status=c_status)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL eig_real.eigvals: w'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! lu_complex.lu; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_p(m,m)
        real(c_double) :: c_p(2,m,m)
        complex(dp) :: n_l(m,k)
        real(c_double) :: c_l(2,m,k)
        complex(dp) :: n_u(k,n)
        real(c_double) :: c_u(2,k,n)
        logical :: n_check_finite
        n_a=0
        do j=1,n
            do i=1,m
                if (i<=j) n_a(i,j)=cmplx(real(i+2*j,dp)/13.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_p=-71
        c_l=-71
        c_u=-71
        n_check_finite=.true.
        call lu( &
            a=n_a, &
            p=n_p, &
            l=n_l, &
            u=n_u, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 1
        call scifort_complex_lu_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            p=c_p, &
            l=c_l, &
            u=c_u, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_p(1,:,:),c_p(2,:,:),kind=dp)/=n_p)) then
            print *, 'FAIL lu_complex.lu: p'
            error stop 3
        end if
        if (any(cmplx(c_l(1,:,:),c_l(2,:,:),kind=dp)/=n_l)) then
            print *, 'FAIL lu_complex.lu: l'
            error stop 3
        end if
        if (any(cmplx(c_u(1,:,:),c_u(2,:,:),kind=dp)/=n_u)) then
            print *, 'FAIL lu_complex.lu: u'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! lu_complex.lu_indices; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        integer :: n_perm(m)
        integer(c_int) :: c_perm(m)
        complex(dp) :: n_l(m,k)
        real(c_double) :: c_l(2,m,k)
        complex(dp) :: n_u(k,n)
        real(c_double) :: c_u(2,k,n)
        logical :: n_check_finite
        n_a=0
        do j=1,n
            do i=1,m
                if (i<=j) n_a(i,j)=cmplx(real(i+2*j,dp)/13.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_perm=-71
        c_l=-71
        c_u=-71
        n_check_finite=.true.
        call lu_indices( &
            a=n_a, &
            perm=n_perm, &
            l=n_l, &
            u=n_u, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 1
        call scifort_complex_lu_indices_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            perm=c_perm, &
            l=c_l, &
            u=c_u, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 2
        if (any(c_perm/=n_perm)) then
            print *, 'FAIL lu_complex.lu_indices: perm'
            error stop 3
        end if
        if (any(cmplx(c_l(1,:,:),c_l(2,:,:),kind=dp)/=n_l)) then
            print *, 'FAIL lu_complex.lu_indices: l'
            error stop 3
        end if
        if (any(cmplx(c_u(1,:,:),c_u(2,:,:),kind=dp)/=n_u)) then
            print *, 'FAIL lu_complex.lu_indices: u'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! lu_complex.lu_permuted; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(m,n)
        real(c_double) :: c_a(2,m,n)
        complex(dp) :: n_pl(m,k)
        real(c_double) :: c_pl(2,m,k)
        complex(dp) :: n_u(k,n)
        real(c_double) :: c_u(2,k,n)
        logical :: n_check_finite
        n_a=0
        do j=1,n
            do i=1,m
                if (i<=j) n_a(i,j)=cmplx(real(i+2*j,dp)/13.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_pl=-71
        c_u=-71
        n_check_finite=.true.
        call lu_permuted( &
            a=n_a, &
            pl=n_pl, &
            u=n_u, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 1
        call scifort_complex_lu_permuted_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            k=int(k,c_int), &
            a=c_a, &
            pl=c_pl, &
            u=c_u, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_pl(1,:,:),c_pl(2,:,:),kind=dp)/=n_pl)) then
            print *, 'FAIL lu_complex.lu_permuted: pl'
            error stop 3
        end if
        if (any(cmplx(c_u(1,:,:),c_u(2,:,:),kind=dp)/=n_u)) then
            print *, 'FAIL lu_complex.lu_permuted: u'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! eig_complex.eig; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_w=-71
        c_vr=-71
        c_vl=-71
        call ordinary_eig( &
            a=n_a, &
            w=n_w, &
            status=n_status)
        if (n_status/=0) error stop 1
        call scifort_complex_eig_f64( &
            n=int(n,c_int), &
            a=c_a, &
            w=c_w, &
            status=c_status, &
            want_vr=0_c_int, &
            vr=c_vr, &
            want_vl=0_c_int, &
            vl=c_vl)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL eig_complex.eig: w'
            error stop 3
        end if
        if (any(c_vr/=-71)) then
            print *, 'FAIL eig_complex.eig: vr'
            error stop 3
        end if
        if (any(c_vl/=-71)) then
            print *, 'FAIL eig_complex.eig: vl'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! eig_complex.eig; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_w=-71
        c_vr=-71
        c_vl=-71
        call ordinary_eig( &
            a=n_a, &
            w=n_w, &
            status=n_status, &
            vr=n_vr, &
            vl=n_vl)
        if (n_status/=0) error stop 1
        call scifort_complex_eig_f64( &
            n=int(n,c_int), &
            a=c_a, &
            w=c_w, &
            status=c_status, &
            want_vr=1_c_int, &
            vr=c_vr, &
            want_vl=1_c_int, &
            vl=c_vl)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL eig_complex.eig: w'
            error stop 3
        end if
        if (any(cmplx(c_vr(1,:,:),c_vr(2,:,:),kind=dp)/=n_vr)) then
            print *, 'FAIL eig_complex.eig: vr'
            error stop 3
        end if
        if (any(cmplx(c_vl(1,:,:),c_vl(2,:,:),kind=dp)/=n_vl)) then
            print *, 'FAIL eig_complex.eig: vl'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! eig_complex.eigvals; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_w=-71
        call ordinary_eigvals( &
            a=n_a, &
            w=n_w, &
            status=n_status)
        if (n_status/=0) error stop 1
        call scifort_complex_eigvals_f64( &
            n=int(n,c_int), &
            a=c_a, &
            w=c_w, &
            status=c_status)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL eig_complex.eigvals: w'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rr.eig; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_rr_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_vr=0_c_int, &
            vr=c_vr, &
            want_vl=0_c_int, &
            vl=c_vl, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rr.eig: w'
            error stop 3
        end if
        if (any(c_vr/=-71)) then
            print *, 'FAIL generalized_eig_rr.eig: vr'
            error stop 3
        end if
        if (any(c_vl/=-71)) then
            print *, 'FAIL generalized_eig_rr.eig: vl'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_rr.eig: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_rr.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rr.eig; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            vr=n_vr, &
            vl=n_vl, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_rr_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_vr=1_c_int, &
            vr=c_vr, &
            want_vl=1_c_int, &
            vl=c_vl, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rr.eig: w'
            error stop 3
        end if
        if (any(cmplx(c_vr(1,:,:),c_vr(2,:,:),kind=dp)/=n_vr)) then
            print *, 'FAIL generalized_eig_rr.eig: vr'
            error stop 3
        end if
        if (any(cmplx(c_vl(1,:,:),c_vl(2,:,:),kind=dp)/=n_vl)) then
            print *, 'FAIL generalized_eig_rr.eig: vl'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_rr.eig: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_rr.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rr.eigvals; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_rr_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rr.eigvals: w'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_rr.eigvals: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_rr.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rr.eigvals; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_rr_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rr.eigvals: w'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_rr.eigvals: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_rr.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rc.eig; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_rc_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_vr=0_c_int, &
            vr=c_vr, &
            want_vl=0_c_int, &
            vl=c_vl, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rc.eig: w'
            error stop 3
        end if
        if (any(c_vr/=-71)) then
            print *, 'FAIL generalized_eig_rc.eig: vr'
            error stop 3
        end if
        if (any(c_vl/=-71)) then
            print *, 'FAIL generalized_eig_rc.eig: vl'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_rc.eig: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_rc.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rc.eig; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            vr=n_vr, &
            vl=n_vl, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_rc_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_vr=1_c_int, &
            vr=c_vr, &
            want_vl=1_c_int, &
            vl=c_vl, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rc.eig: w'
            error stop 3
        end if
        if (any(cmplx(c_vr(1,:,:),c_vr(2,:,:),kind=dp)/=n_vr)) then
            print *, 'FAIL generalized_eig_rc.eig: vr'
            error stop 3
        end if
        if (any(cmplx(c_vl(1,:,:),c_vl(2,:,:),kind=dp)/=n_vl)) then
            print *, 'FAIL generalized_eig_rc.eig: vl'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_rc.eig: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_rc.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rc.eigvals; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_rc_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rc.eigvals: w'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_rc.eigvals: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_rc.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_rc.eigvals; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        real(dp) :: n_a(n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=real(i+j,dp)/10.0_dp
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_rc_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_rc.eigvals: w'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_rc.eigvals: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_rc.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cr.eig; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_cr_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_vr=0_c_int, &
            vr=c_vr, &
            want_vl=0_c_int, &
            vl=c_vl, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cr.eig: w'
            error stop 3
        end if
        if (any(c_vr/=-71)) then
            print *, 'FAIL generalized_eig_cr.eig: vr'
            error stop 3
        end if
        if (any(c_vl/=-71)) then
            print *, 'FAIL generalized_eig_cr.eig: vl'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_cr.eig: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_cr.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cr.eig; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            vr=n_vr, &
            vl=n_vl, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_cr_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_vr=1_c_int, &
            vr=c_vr, &
            want_vl=1_c_int, &
            vl=c_vl, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cr.eig: w'
            error stop 3
        end if
        if (any(cmplx(c_vr(1,:,:),c_vr(2,:,:),kind=dp)/=n_vr)) then
            print *, 'FAIL generalized_eig_cr.eig: vr'
            error stop 3
        end if
        if (any(cmplx(c_vl(1,:,:),c_vl(2,:,:),kind=dp)/=n_vl)) then
            print *, 'FAIL generalized_eig_cr.eig: vl'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_cr.eig: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_cr.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cr.eigvals; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_cr_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cr.eigvals: w'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_cr.eigvals: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_cr.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cr.eigvals; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_b(n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=0.0_dp
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_cr_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=n_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cr.eigvals: w'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_cr.eigvals: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_cr.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cc.eig; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_cc_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_vr=0_c_int, &
            vr=c_vr, &
            want_vl=0_c_int, &
            vl=c_vl, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cc.eig: w'
            error stop 3
        end if
        if (any(c_vr/=-71)) then
            print *, 'FAIL generalized_eig_cc.eig: vr'
            error stop 3
        end if
        if (any(c_vl/=-71)) then
            print *, 'FAIL generalized_eig_cc.eig: vl'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_cc.eig: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_cc.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cc.eig; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_vr(n,n)
        real(c_double) :: c_vr(2,n,n)
        complex(dp) :: n_vl(n,n)
        real(c_double) :: c_vl(2,n,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_vr=-71
        c_vl=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eig( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            vr=n_vr, &
            vl=n_vl, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eig_cc_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_vr=1_c_int, &
            vr=c_vr, &
            want_vl=1_c_int, &
            vl=c_vl, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cc.eig: w'
            error stop 3
        end if
        if (any(cmplx(c_vr(1,:,:),c_vr(2,:,:),kind=dp)/=n_vr)) then
            print *, 'FAIL generalized_eig_cc.eig: vr'
            error stop 3
        end if
        if (any(cmplx(c_vl(1,:,:),c_vl(2,:,:),kind=dp)/=n_vl)) then
            print *, 'FAIL generalized_eig_cc.eig: vl'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_cc.eig: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_cc.eig: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cc.eigvals; optional output selection 0.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_cc_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=0_c_int, &
            alpha=c_alpha, &
            want_beta=0_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cc.eigvals: w'
            error stop 3
        end if
        if (any(c_alpha/=-71)) then
            print *, 'FAIL generalized_eig_cc.eigvals: alpha'
            error stop 3
        end if
        if (any(c_beta/=-71)) then
            print *, 'FAIL generalized_eig_cc.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    block
        ! generalized_eig_cc.eigvals; optional output selection 1.
        integer, parameter :: m=4,n=3,k=3
        integer :: i,j,n_status
        integer(c_int) :: c_status
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_w(n)
        real(c_double) :: c_w(2,n)
        complex(dp) :: n_alpha(n)
        real(c_double) :: c_alpha(2,n)
        complex(dp) :: n_beta(n)
        real(c_double) :: c_beta(2,n)
        n_a=0
        do j=1,n
            do i=1,n
                if (i<=j) n_a(i,j)=cmplx(real(i+j,dp)/10.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_a(i,j)=n_a(i,j)+i+1
            end do
        end do
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        n_b=0
        do j=1,n
            do i=1,n
                if (i<=j) n_b(i,j)=cmplx(0.0_dp,.02_dp*(i+j),kind=dp)
                if (i==j) n_b(i,j)=n_b(i,j)+i+1
            end do
        end do
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_w=-71
        c_alpha=-71
        c_beta=-71
        call generalized_eigvals( &
            a=n_a, &
            b=n_b, &
            w=n_w, &
            status=n_status, &
            alpha=n_alpha, &
            beta=n_beta, &
            method='auto')
        if (n_status/=0) error stop 1
        call scifort_generalized_eigvals_cc_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            w=c_w, &
            status=c_status, &
            want_alpha=1_c_int, &
            alpha=c_alpha, &
            want_beta=1_c_int, &
            beta=c_beta, &
            method=0_c_int)
        if (c_status/=0) error stop 2
        if (any(cmplx(c_w(1,:),c_w(2,:),kind=dp)/=n_w)) then
            print *, 'FAIL generalized_eig_cc.eigvals: w'
            error stop 3
        end if
        if (any(cmplx(c_alpha(1,:),c_alpha(2,:),kind=dp)/=n_alpha)) then
            print *, 'FAIL generalized_eig_cc.eigvals: alpha'
            error stop 3
        end if
        if (any(cmplx(c_beta(1,:),c_beta(2,:),kind=dp)/=n_beta)) then
            print *, 'FAIL generalized_eig_cc.eigvals: beta'
            error stop 3
        end if
        checks=checks+1
    end block
    print *, 'LU/eigen native/C exact agreement passed for 18 overloads; cases=',checks
end program
