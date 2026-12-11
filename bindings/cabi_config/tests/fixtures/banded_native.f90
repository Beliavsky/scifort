! SPDX-License-Identifier: MIT
program banded_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_banded, only: solve_banded,lu_factor_banded,lu_solve_banded, &
        solveh_banded,cholesky_banded,cho_solve_banded
    use scifort_c_api_generated_banded_real
    use scifort_c_api_generated_banded_real_matrix
    use scifort_c_api_generated_banded_complex
    use scifort_c_api_generated_banded_complex_matrix
    implicit none
    integer :: checks
    checks=0
    block
        ! banded_real.cho_solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_cb(r,n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        do i=1,n
            n_b(i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cholesky_banded(hermitian,n_cb,setup_status)
        if (setup_status/=0) error stop 1
        call cho_solve_banded( &
            cb=n_cb, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cho_solve_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            cb=n_cb, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real.cho_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real.cholesky_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_ab(r,n)
        real(dp) :: n_cb(r,n)
        real(c_double) :: c_cb(r,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_ab=hermitian
        c_cb=-71
        c_status=-71
        n_lower=.false.
        call cholesky_banded( &
            ab=n_ab, &
            cb=n_cb, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cholesky_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            ab=n_ab, &
            cb=c_cb, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_cb/=n_cb)) then
            print *, 'FAIL banded_real.cholesky_banded: cb'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real.lu_factor_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_ab(r,n)
        integer :: n_lower
        integer :: n_upper
        real(dp) :: n_lu(t,n)
        real(c_double) :: c_lu(t,n)
        integer :: n_ipiv(n)
        integer(c_int) :: c_ipiv(n)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_ab=compact
        n_lower=1
        n_upper=1
        c_lu=-71
        c_ipiv=-71
        c_status=-71
        call lu_factor_banded( &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            lu=n_lu, &
            ipiv=n_ipiv, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_lu_factor_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            t=int(t,c_int), &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            lu=c_lu, &
            ipiv=c_ipiv, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_lu/=n_lu)) then
            print *, 'FAIL banded_real.lu_factor_banded: lu'
            error stop 4
        end if
        if (any(c_ipiv/=n_ipiv)) then
            print *, 'FAIL banded_real.lu_factor_banded: ipiv'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real.lu_solve_banded.
        integer, parameter :: r=4,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_lu(r,n)
        integer :: n_lower
        integer :: n_upper
        integer :: n_ipiv(n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_lower=1
        n_upper=1
        do i=1,n
            n_b(i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        call lu_factor_banded(compact,1,1,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        call lu_solve_banded( &
            lu=n_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_lu_solve_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            lu=n_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real.lu_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real.solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_ab(r,n)
        integer :: n_lower
        integer :: n_upper
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_ab=compact
        n_lower=1
        n_upper=1
        do i=1,n
            n_b(i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        call solve_banded( &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=n_b, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_solve_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=n_b, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real.solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real.solveh_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_ab(r,n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_ab=hermitian
        do i=1,n
            n_b(i)=real(i,dp)
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call solveh_banded( &
            ab=n_ab, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_solveh_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            ab=n_ab, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real.solveh_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real_matrix.cho_solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_cb(r,n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cholesky_banded(hermitian,n_cb,setup_status)
        if (setup_status/=0) error stop 1
        call cho_solve_banded( &
            cb=n_cb, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cho_solve_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            cb=n_cb, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real_matrix.cho_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real_matrix.lu_solve_banded.
        integer, parameter :: r=4,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_lu(r,n)
        integer :: n_lower
        integer :: n_upper
        integer :: n_ipiv(n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_lower=1
        n_upper=1
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        call lu_factor_banded(compact,1,1,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        call lu_solve_banded( &
            lu=n_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_lu_solve_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            lu=n_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real_matrix.lu_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real_matrix.solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_ab(r,n)
        integer :: n_lower
        integer :: n_upper
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_ab=compact
        n_lower=1
        n_upper=1
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        call solve_banded( &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=n_b, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_solve_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=n_b, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real_matrix.solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_real_matrix.solveh_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        real(dp) :: compact(3,n),hermitian(3,n)
        real(dp) :: n_ab(r,n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=.2_dp
        compact(3,1)=.1_dp
        hermitian(2,2)=.2_dp
        n_ab=hermitian
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call solveh_banded( &
            ab=n_ab, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_solveh_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            ab=n_ab, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL banded_real_matrix.solveh_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex.cho_solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_cb(r,n)
        real(c_double) :: c_cb(2,r,n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        do i=1,n
            n_b(i)=cmplx(real(i,dp),.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cholesky_banded(hermitian,n_cb,setup_status)
        if (setup_status/=0) error stop 1
        c_cb(1,:,:)=real(n_cb,dp)
        c_cb(2,:,:)=aimag(n_cb)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call cho_solve_banded( &
            cb=n_cb, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cho_solve_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            cb=c_cb, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex.cho_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex.cholesky_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        complex(dp) :: n_cb(r,n)
        real(c_double) :: c_cb(2,r,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_ab=hermitian
        c_cb=-71
        c_status=-71
        n_lower=.false.
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        call cholesky_banded( &
            ab=n_ab, &
            cb=n_cb, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cholesky_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            ab=c_ab, &
            cb=c_cb, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_cb(1,:,:),c_cb(2,:,:),kind=dp)/=n_cb)) then
            print *, 'FAIL banded_complex.cholesky_banded: cb'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex.lu_factor_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        integer :: n_lower
        integer :: n_upper
        complex(dp) :: n_lu(t,n)
        real(c_double) :: c_lu(2,t,n)
        integer :: n_ipiv(n)
        integer(c_int) :: c_ipiv(n)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_ab=compact
        n_lower=1
        n_upper=1
        c_lu=-71
        c_ipiv=-71
        c_status=-71
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        call lu_factor_banded( &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            lu=n_lu, &
            ipiv=n_ipiv, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_lu_factor_banded_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            t=int(t,c_int), &
            ab=c_ab, &
            lower=n_lower, &
            upper=n_upper, &
            lu=c_lu, &
            ipiv=c_ipiv, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_lu(1,:,:),c_lu(2,:,:),kind=dp)/=n_lu)) then
            print *, 'FAIL banded_complex.lu_factor_banded: lu'
            error stop 4
        end if
        if (any(c_ipiv/=n_ipiv)) then
            print *, 'FAIL banded_complex.lu_factor_banded: ipiv'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex.lu_solve_banded.
        integer, parameter :: r=4,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_lu(r,n)
        real(c_double) :: c_lu(2,r,n)
        integer :: n_lower
        integer :: n_upper
        integer :: n_ipiv(n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_lower=1
        n_upper=1
        do i=1,n
            n_b(i)=cmplx(real(i,dp),.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        call lu_factor_banded(compact,1,1,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        c_lu(1,:,:)=real(n_lu,dp)
        c_lu(2,:,:)=aimag(n_lu)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call lu_solve_banded( &
            lu=n_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_complex_lu_solve_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            lu=c_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex.lu_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex.solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        integer :: n_lower
        integer :: n_upper
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_ab=compact
        n_lower=1
        n_upper=1
        do i=1,n
            n_b(i)=cmplx(real(i,dp),.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call solve_banded( &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=n_b, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_solve_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            ab=c_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=c_b, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex.solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex.solveh_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_ab=hermitian
        do i=1,n
            n_b(i)=cmplx(real(i,dp),.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call solveh_banded( &
            ab=n_ab, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_solveh_banded_vector_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            ab=c_ab, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex.solveh_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex_matrix.cho_solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_cb(r,n)
        real(c_double) :: c_cb(2,r,n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp),.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cholesky_banded(hermitian,n_cb,setup_status)
        if (setup_status/=0) error stop 1
        c_cb(1,:,:)=real(n_cb,dp)
        c_cb(2,:,:)=aimag(n_cb)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call cho_solve_banded( &
            cb=n_cb, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cho_solve_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            cb=c_cb, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex_matrix.cho_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex_matrix.lu_solve_banded.
        integer, parameter :: r=4,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_lu(r,n)
        real(c_double) :: c_lu(2,r,n)
        integer :: n_lower
        integer :: n_upper
        integer :: n_ipiv(n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_lower=1
        n_upper=1
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp),.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        call lu_factor_banded(compact,1,1,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        c_lu(1,:,:)=real(n_lu,dp)
        c_lu(2,:,:)=aimag(n_lu)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call lu_solve_banded( &
            lu=n_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_complex_lu_solve_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            lu=c_lu, &
            lower=n_lower, &
            upper=n_upper, &
            ipiv=n_ipiv, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex_matrix.lu_solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex_matrix.solve_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        integer :: n_lower
        integer :: n_upper
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_ab=compact
        n_lower=1
        n_upper=1
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp),.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call solve_banded( &
            ab=n_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=n_b, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_solve_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            ab=c_ab, &
            lower=n_lower, &
            upper=n_upper, &
            b=c_b, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex_matrix.solve_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! banded_complex_matrix.solveh_banded.
        integer, parameter :: r=3,n=4,t=4,h=2
        integer :: i,j,setup_status
        complex(dp) :: compact(3,n),hermitian(3,n)
        complex(dp) :: n_ab(r,n)
        real(c_double) :: c_ab(2,r,n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        compact=0
        hermitian=0
        do i=1,n
            compact(2,i)=i+3
            hermitian(3,i)=i+3
        end do
        compact(1,2)=cmplx(.2_dp,.1_dp,dp)
        compact(3,1)=.1_dp
        hermitian(2,2)=cmplx(.2_dp,.1_dp,dp)
        n_ab=hermitian
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp),.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        c_ab(1,:,:)=real(n_ab,dp)
        c_ab(2,:,:)=aimag(n_ab)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call solveh_banded( &
            ab=n_ab, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_solveh_banded_matrix_f64( &
            r=int(r,c_int), &
            n=int(n,c_int), &
            h=int(h,c_int), &
            ab=c_ab, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL banded_complex_matrix.solveh_banded: x'
            error stop 4
        end if
        checks=checks+1
    end block
    if (checks/=20) error stop 5
    print *, 'Banded native/C exact agreement passed for 20 overloads'
end program
