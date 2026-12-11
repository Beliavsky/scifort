! SPDX-License-Identifier: MIT
program dense_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_dense, only: solve_triangular,lu_factor,lu_solve, &
        cholesky,cho_factor,cho_solve
    use scifort_linalg_det_inv, only: det,inv
    use scifort_c_api_generated_dense_real
    use scifort_c_api_generated_dense_real_matrix
    use scifort_c_api_generated_det_inv_real
    use scifort_c_api_generated_dense_complex
    use scifort_c_api_generated_dense_complex_matrix
    use scifort_c_api_generated_det_inv_complex
    implicit none
    integer :: checks
    checks=0
    block
        ! dense_real.cho_factor.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_f(n,n)
        real(c_double) :: c_f(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        c_f=-71
        c_status=-71
        n_lower=.false.
        call cho_factor( &
            a=n_a, &
            f=n_f, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cho_factor_f64( &
            n=int(n,c_int), &
            a=n_a, &
            f=c_f, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) then
            print *, 'FAIL dense_real.cho_factor: f'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real.cho_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_f(n,n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        do i=1,n
            n_b(i)=real(i,dp)/7
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cho_factor(setup_a,n_f,setup_status)
        if (setup_status/=0) error stop 1
        call cho_solve( &
            f=n_f, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cho_solve_vector_f64( &
            n=int(n,c_int), &
            f=n_f, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL dense_real.cho_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real.cholesky.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_f(n,n)
        real(c_double) :: c_f(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        c_f=-71
        c_status=-71
        n_lower=.false.
        call cholesky( &
            a=n_a, &
            f=n_f, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cholesky_f64( &
            n=int(n,c_int), &
            a=n_a, &
            f=c_f, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_f/=n_f)) then
            print *, 'FAIL dense_real.cholesky: f'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real.lu_factor.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(n,n)
        integer :: n_ipiv(n)
        integer(c_int) :: c_ipiv(n)
        integer :: n_status
        integer(c_int) :: c_status
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        c_lu=-71
        c_ipiv=-71
        c_status=-71
        call lu_factor( &
            a=n_a, &
            lu=n_lu, &
            ipiv=n_ipiv, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_lu_factor_f64( &
            n=int(n,c_int), &
            a=n_a, &
            lu=c_lu, &
            ipiv=c_ipiv, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_lu/=n_lu)) then
            print *, 'FAIL dense_real.lu_factor: lu'
            error stop 4
        end if
        if (any(c_ipiv/=n_ipiv)) then
            print *, 'FAIL dense_real.lu_factor: ipiv'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real.lu_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_lu(n,n)
        integer :: n_ipiv(n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_trans
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        do i=1,n
            n_b(i)=real(i,dp)/7
        end do
        c_x=-71
        c_status=-71
        call lu_factor(setup_a,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        call lu_solve( &
            lu=n_lu, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_lu_solve_vector_f64( &
            n=int(n,c_int), &
            lu=n_lu, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL dense_real.lu_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real.solve_triangular.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n)
        real(dp) :: n_x(n)
        real(c_double) :: c_x(n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        integer :: n_trans
        logical :: n_unit_diagonal
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        do i=1,n
            n_b(i)=real(i,dp)/7
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        n_unit_diagonal=.false.
        call solve_triangular( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower, &
            trans='N', &
            unit_diagonal=n_unit_diagonal)
        if (n_status/=0) error stop 2
        call scifort_solve_triangular_vector_f64( &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int, &
            trans=0_c_int, &
            unit_diagonal=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL dense_real.solve_triangular: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real_matrix.cho_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_f(n,n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)/7
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cho_factor(setup_a,n_f,setup_status)
        if (setup_status/=0) error stop 1
        call cho_solve( &
            f=n_f, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_cho_solve_matrix_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            f=n_f, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL dense_real_matrix.cho_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real_matrix.lu_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_lu(n,n)
        integer :: n_ipiv(n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_trans
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)/7
            end do
        end do
        c_x=-71
        c_status=-71
        call lu_factor(setup_a,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        call lu_solve( &
            lu=n_lu, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_lu_solve_matrix_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            lu=n_lu, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL dense_real_matrix.lu_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_real_matrix.solve_triangular.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,h)
        real(dp) :: n_x(n,h)
        real(c_double) :: c_x(n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        integer :: n_trans
        logical :: n_unit_diagonal
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        do i=1,n
            do j=1,h
                n_b(i,j)=real(i+j,dp)/7
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        n_unit_diagonal=.false.
        call solve_triangular( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower, &
            trans='N', &
            unit_diagonal=n_unit_diagonal)
        if (n_status/=0) error stop 2
        call scifort_solve_triangular_matrix_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            a=n_a, &
            b=n_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int, &
            trans=0_c_int, &
            unit_diagonal=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL dense_real_matrix.solve_triangular: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! det_inv_real.det.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_value
        real(c_double) :: c_value
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_check_finite
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        c_value=-71
        c_status=-71
        n_check_finite=.true.
        call det( &
            a=n_a, &
            value=n_value, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_det_f64( &
            n=int(n,c_int), &
            a=n_a, &
            value=c_value, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (c_value/=n_value) then
            print *, 'FAIL det_inv_real.det: value'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! det_inv_real.inv.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        real(dp) :: setup_a(n,n)
        real(dp) :: n_a(n,n)
        real(dp) :: n_inverse(n,n)
        real(c_double) :: c_inverse(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_check_finite
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=.2_dp
        setup_a(2,1)=.2_dp
        n_a=setup_a
        c_inverse=-71
        c_status=-71
        n_check_finite=.true.
        call inv( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_inv_f64( &
            n=int(n,c_int), &
            a=n_a, &
            inverse=c_inverse, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_inverse/=n_inverse)) then
            print *, 'FAIL det_inv_real.inv: inverse'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex.cho_factor.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_f(n,n)
        real(c_double) :: c_f(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        c_f=-71
        c_status=-71
        n_lower=.false.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call cho_factor( &
            a=n_a, &
            f=n_f, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cho_factor_f64( &
            n=int(n,c_int), &
            a=c_a, &
            f=c_f, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_f(1,:,:),c_f(2,:,:),kind=dp)/=n_f)) then
            print *, 'FAIL dense_complex.cho_factor: f'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex.cho_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_f(n,n)
        real(c_double) :: c_f(2,n,n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        do i=1,n
            n_b(i)=cmplx(real(i,dp)/7,.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cho_factor(setup_a,n_f,setup_status)
        if (setup_status/=0) error stop 1
        c_f(1,:,:)=real(n_f,dp)
        c_f(2,:,:)=aimag(n_f)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call cho_solve( &
            f=n_f, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cho_solve_vector_f64( &
            n=int(n,c_int), &
            f=c_f, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL dense_complex.cho_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex.cholesky.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_f(n,n)
        real(c_double) :: c_f(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        c_f=-71
        c_status=-71
        n_lower=.false.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call cholesky( &
            a=n_a, &
            f=n_f, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cholesky_f64( &
            n=int(n,c_int), &
            a=c_a, &
            f=c_f, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_f(1,:,:),c_f(2,:,:),kind=dp)/=n_f)) then
            print *, 'FAIL dense_complex.cholesky: f'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex.lu_factor.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(2,n,n)
        integer :: n_ipiv(n)
        integer(c_int) :: c_ipiv(n)
        integer :: n_status
        integer(c_int) :: c_status
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        c_lu=-71
        c_ipiv=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call lu_factor( &
            a=n_a, &
            lu=n_lu, &
            ipiv=n_ipiv, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_complex_lu_factor_f64( &
            n=int(n,c_int), &
            a=c_a, &
            lu=c_lu, &
            ipiv=c_ipiv, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_lu(1,:,:),c_lu(2,:,:),kind=dp)/=n_lu)) then
            print *, 'FAIL dense_complex.lu_factor: lu'
            error stop 4
        end if
        if (any(c_ipiv/=n_ipiv)) then
            print *, 'FAIL dense_complex.lu_factor: ipiv'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex.lu_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(2,n,n)
        integer :: n_ipiv(n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_trans
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        do i=1,n
            n_b(i)=cmplx(real(i,dp)/7,.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        call lu_factor(setup_a,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        c_lu(1,:,:)=real(n_lu,dp)
        c_lu(2,:,:)=aimag(n_lu)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call lu_solve( &
            lu=n_lu, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_complex_lu_solve_vector_f64( &
            n=int(n,c_int), &
            lu=c_lu, &
            ipiv=n_ipiv, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL dense_complex.lu_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex.solve_triangular.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n)
        real(c_double) :: c_b(2,n)
        complex(dp) :: n_x(n)
        real(c_double) :: c_x(2,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        integer :: n_trans
        logical :: n_unit_diagonal
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        do i=1,n
            n_b(i)=cmplx(real(i,dp)/7,.1_dp*i,dp)
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        n_unit_diagonal=.false.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:)=real(n_b,dp)
        c_b(2,:)=aimag(n_b)
        call solve_triangular( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower, &
            trans='N', &
            unit_diagonal=n_unit_diagonal)
        if (n_status/=0) error stop 2
        call scifort_complex_solve_triangular_vector_f64( &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int, &
            trans=0_c_int, &
            unit_diagonal=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:),c_x(2,:),kind=dp)/=n_x)) then
            print *, 'FAIL dense_complex.solve_triangular: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex_matrix.cho_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_f(n,n)
        real(c_double) :: c_f(2,n,n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp)/7,.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        call cho_factor(setup_a,n_f,setup_status)
        if (setup_status/=0) error stop 1
        c_f(1,:,:)=real(n_f,dp)
        c_f(2,:,:)=aimag(n_f)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call cho_solve( &
            f=n_f, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower)
        if (n_status/=0) error stop 2
        call scifort_complex_cho_solve_matrix_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            f=c_f, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL dense_complex_matrix.cho_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex_matrix.lu_solve.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_lu(n,n)
        real(c_double) :: c_lu(2,n,n)
        integer :: n_ipiv(n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        integer :: n_trans
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp)/7,.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        call lu_factor(setup_a,n_lu,n_ipiv,setup_status)
        if (setup_status/=0) error stop 1
        c_lu(1,:,:)=real(n_lu,dp)
        c_lu(2,:,:)=aimag(n_lu)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call lu_solve( &
            lu=n_lu, &
            ipiv=n_ipiv, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            trans='N')
        if (n_status/=0) error stop 2
        call scifort_complex_lu_solve_matrix_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            lu=c_lu, &
            ipiv=n_ipiv, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            trans=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL dense_complex_matrix.lu_solve: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! dense_complex_matrix.solve_triangular.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,h)
        real(c_double) :: c_b(2,n,h)
        complex(dp) :: n_x(n,h)
        real(c_double) :: c_x(2,n,h)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_lower
        integer :: n_trans
        logical :: n_unit_diagonal
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        do i=1,n
            do j=1,h
                n_b(i,j)=cmplx(real(i+j,dp)/7,.1_dp*(i-j),dp)
            end do
        end do
        c_x=-71
        c_status=-71
        n_lower=.false.
        n_unit_diagonal=.false.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        call solve_triangular( &
            a=n_a, &
            b=n_b, &
            x=n_x, &
            status=n_status, &
            lower=n_lower, &
            trans='N', &
            unit_diagonal=n_unit_diagonal)
        if (n_status/=0) error stop 2
        call scifort_complex_solve_triangular_matrix_f64( &
            n=int(n,c_int), &
            h=int(h,c_int), &
            a=c_a, &
            b=c_b, &
            x=c_x, &
            status=c_status, &
            lower=0_c_int, &
            trans=0_c_int, &
            unit_diagonal=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL dense_complex_matrix.solve_triangular: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! det_inv_complex.det.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_value
        real(c_double) :: c_value(2)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_check_finite
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        c_value=-71
        c_status=-71
        n_check_finite=.true.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call det( &
            a=n_a, &
            value=n_value, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_complex_det_f64( &
            n=int(n,c_int), &
            a=c_a, &
            value=c_value, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (cmplx(c_value(1),c_value(2),kind=dp)/=n_value) then
            print *, 'FAIL det_inv_complex.det: value'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! det_inv_complex.inv.
        integer, parameter :: n=3,h=2
        integer :: i,j,setup_status
        complex(dp) :: setup_a(n,n)
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_inverse(n,n)
        real(c_double) :: c_inverse(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_check_finite
        setup_a=0
        do i=1,n
            setup_a(i,i)=i+2
        end do
        setup_a(1,2)=cmplx(.2_dp,.1_dp,dp)
        setup_a(2,1)=conjg(setup_a(1,2))
        n_a=setup_a
        c_inverse=-71
        c_status=-71
        n_check_finite=.true.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call inv( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status, &
            check_finite=n_check_finite)
        if (n_status/=0) error stop 2
        call scifort_complex_inv_f64( &
            n=int(n,c_int), &
            a=c_a, &
            inverse=c_inverse, &
            status=c_status, &
            check_finite=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_inverse(1,:,:),c_inverse(2,:,:),kind=dp)/=n_inverse)) then
            print *, 'FAIL det_inv_complex.inv: inverse'
            error stop 4
        end if
        checks=checks+1
    end block
    print *, 'Dense native/C exact agreement passed for 22 overloads; cases=',checks
end program
