! SPDX-License-Identifier: MIT
program matrix_solvers_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_trigonometric, only: sinm,cosm,tanm,sinhm,coshm,tanhm
    use scifort_linalg_matrix_equations, only: solve_sylvester, &
        solve_continuous_lyapunov,solve_discrete_lyapunov, &
        matrix_equation_max_unknowns,matrix_equation_schur_max_order
    use scifort_linalg_riccati, only: solve_continuous_are,solve_discrete_are,riccati_max_states
    use scifort_c_api_generated_trigonometric_real
    use scifort_c_api_generated_matrix_equations_real
    use scifort_c_api_generated_riccati_real
    use scifort_c_api_generated_trigonometric_complex
    use scifort_c_api_generated_matrix_equations_complex
    use scifort_c_api_generated_riccati_complex
    use scifort_c_api_generated_matrix_equation_limits
    use scifort_c_api_generated_riccati_limits
    implicit none
    block
        ! trigonometric_real.coshm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        call coshm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_real_coshm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! trigonometric_real.cosm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        call cosm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_real_cosm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! trigonometric_real.sinhm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        call sinhm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_real_sinhm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! trigonometric_real.sinm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        call sinm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_real_sinm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! trigonometric_real.tanhm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        call tanhm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_real_tanhm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! trigonometric_real.tanm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        call tanm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_real_tanm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_continuous_lyapunov, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='auto'
        call solve_continuous_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_continuous_lyapunov_f64( &
            n=int(n,c_int), &
            a=n_a, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_continuous_lyapunov, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='direct'
        call solve_continuous_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_continuous_lyapunov_f64( &
            n=int(n,c_int), &
            a=n_a, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_continuous_lyapunov, option case 2.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='schur'
        call solve_continuous_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_continuous_lyapunov_f64( &
            n=int(n,c_int), &
            a=n_a, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=2_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_discrete_lyapunov, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='auto'
        call solve_discrete_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_discrete_lyapunov_f64( &
            n=int(n,c_int), &
            a=n_a, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_discrete_lyapunov, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='direct'
        call solve_discrete_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_discrete_lyapunov_f64( &
            n=int(n,c_int), &
            a=n_a, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_discrete_lyapunov, option case 2.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_q(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='schur'
        call solve_discrete_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_discrete_lyapunov_f64( &
            n=int(n,c_int), &
            a=n_a, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=2_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_sylvester, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(m,m)
        real(dp) :: n_b(n,n)
        real(dp) :: n_q(m,n)
        real(dp) :: n_x(m,n)
        real(c_double) :: c_x(m,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=2._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=3._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='auto'
        call solve_sylvester( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_sylvester_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_sylvester, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(m,m)
        real(dp) :: n_b(n,n)
        real(dp) :: n_q(m,n)
        real(dp) :: n_x(m,n)
        real(c_double) :: c_x(m,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=2._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=3._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='direct'
        call solve_sylvester( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_sylvester_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=1_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_real.solve_sylvester, option case 2.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(m,m)
        real(dp) :: n_b(n,n)
        real(dp) :: n_q(m,n)
        real(dp) :: n_x(m,n)
        real(c_double) :: c_x(m,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=2._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=3._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='schur'
        call solve_sylvester( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_real_solve_sylvester_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=c_x, &
            status=c_status, &
            method=2_c_int)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
    end block
    block
        ! riccati_real.solve_continuous_are, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,m)
        real(dp) :: n_q(n,n)
        real(dp) :: n_r(m,m)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_e(n,n)
        real(dp) :: n_s(n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        call solve_continuous_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_real_solve_continuous_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=c_x, &
            status=c_status, &
            has_e=0_c_int, &
            e=n_e, &
            has_s=0_c_int, &
            s=n_s, &
            has_max_iter=0_c_int, &
            max_iter=n_max_iter, &
            has_tol=0_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! riccati_real.solve_continuous_are, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,m)
        real(dp) :: n_q(n,n)
        real(dp) :: n_r(m,m)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_e(n,n)
        real(dp) :: n_s(n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        call solve_continuous_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            e=n_e, &
            s=n_s, &
            max_iter=n_max_iter, &
            tol=n_tol, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_real_solve_continuous_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=c_x, &
            status=c_status, &
            has_e=1_c_int, &
            e=n_e, &
            has_s=1_c_int, &
            s=n_s, &
            has_max_iter=1_c_int, &
            max_iter=n_max_iter, &
            has_tol=1_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! riccati_real.solve_discrete_are, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,m)
        real(dp) :: n_q(n,n)
        real(dp) :: n_r(m,m)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_e(n,n)
        real(dp) :: n_s(n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        call solve_discrete_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_real_solve_discrete_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=c_x, &
            status=c_status, &
            has_e=0_c_int, &
            e=n_e, &
            has_s=0_c_int, &
            s=n_s, &
            has_max_iter=0_c_int, &
            max_iter=n_max_iter, &
            has_tol=0_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! riccati_real.solve_discrete_are, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_b(n,m)
        real(dp) :: n_q(n,n)
        real(dp) :: n_r(m,m)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_e(n,n)
        real(dp) :: n_s(n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        call solve_discrete_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            e=n_e, &
            s=n_s, &
            max_iter=n_max_iter, &
            tol=n_tol, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_real_solve_discrete_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=c_x, &
            status=c_status, &
            has_e=1_c_int, &
            e=n_e, &
            has_s=1_c_int, &
            s=n_s, &
            has_max_iter=1_c_int, &
            max_iter=n_max_iter, &
            has_tol=1_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! trigonometric_complex.coshm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call coshm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_complex_coshm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! trigonometric_complex.cosm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call cosm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_complex_cosm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! trigonometric_complex.sinhm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call sinhm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_complex_sinhm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! trigonometric_complex.sinm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call sinm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_complex_sinm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! trigonometric_complex.tanhm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call tanhm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_complex_tanhm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! trigonometric_complex.tanm, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=.2_dp
        end do
        c_x=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call tanm( &
            a=n_a, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_trigonometric_complex_tanm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_continuous_lyapunov, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_continuous_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_continuous_lyapunov_f64( &
            n=int(n,c_int), &
            a=c_a, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_continuous_lyapunov, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='direct'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_continuous_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_continuous_lyapunov_f64( &
            n=int(n,c_int), &
            a=c_a, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_continuous_lyapunov, option case 2.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='schur'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_continuous_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_continuous_lyapunov_f64( &
            n=int(n,c_int), &
            a=c_a, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=2_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_discrete_lyapunov, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_discrete_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_discrete_lyapunov_f64( &
            n=int(n,c_int), &
            a=c_a, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_discrete_lyapunov, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='direct'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_discrete_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_discrete_lyapunov_f64( &
            n=int(n,c_int), &
            a=c_a, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_discrete_lyapunov, option case 2.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='schur'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_discrete_lyapunov( &
            a=n_a, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_discrete_lyapunov_f64( &
            n=int(n,c_int), &
            a=c_a, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=2_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_sylvester, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(m,m)
        real(c_double) :: c_a(2,m,m)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_q(m,n)
        real(c_double) :: c_q(2,m,n)
        complex(dp) :: n_x(m,n)
        real(c_double) :: c_x(2,m,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=2._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=3._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='auto'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_sylvester( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_sylvester_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_sylvester, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(m,m)
        real(c_double) :: c_a(2,m,m)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_q(m,n)
        real(c_double) :: c_q(2,m,n)
        complex(dp) :: n_x(m,n)
        real(c_double) :: c_x(2,m,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=2._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=3._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='direct'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_sylvester( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_sylvester_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=1_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! matrix_equations_complex.solve_sylvester, option case 2.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(m,m)
        real(c_double) :: c_a(2,m,m)
        complex(dp) :: n_b(n,n)
        real(c_double) :: c_b(2,n,n)
        complex(dp) :: n_q(m,n)
        real(c_double) :: c_q(2,m,n)
        complex(dp) :: n_x(m,n)
        real(c_double) :: c_x(2,m,n)
        integer :: n_status
        integer(c_int) :: c_status
        character(len=8) :: n_method
        n_a=0
        do i=1,n
            n_a(i,i)=2._dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=3._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_method='schur'
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        call solve_sylvester( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            x=n_x, &
            status=n_status, &
            method=n_method)
        if (n_status/=0) error stop 2
        call scifort_matrix_equations_complex_solve_sylvester_f64( &
            m=int(m,c_int), &
            n=int(n,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            x=c_x, &
            status=c_status, &
            method=2_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
    end block
    block
        ! riccati_complex.solve_continuous_are, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,m)
        real(c_double) :: c_b(2,n,m)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_r(m,m)
        real(c_double) :: c_r(2,m,m)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_e(n,n)
        real(c_double) :: c_e(2,n,n)
        complex(dp) :: n_s(n,m)
        real(c_double) :: c_s(2,n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        c_e(1,:,:)=real(n_e,dp)
        c_e(2,:,:)=aimag(n_e)
        c_s(1,:,:)=real(n_s,dp)
        c_s(2,:,:)=aimag(n_s)
        call solve_continuous_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_complex_solve_continuous_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            r=c_r, &
            x=c_x, &
            status=c_status, &
            has_e=0_c_int, &
            e=c_e, &
            has_s=0_c_int, &
            s=c_s, &
            has_max_iter=0_c_int, &
            max_iter=n_max_iter, &
            has_tol=0_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! riccati_complex.solve_continuous_are, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,m)
        real(c_double) :: c_b(2,n,m)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_r(m,m)
        real(c_double) :: c_r(2,m,m)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_e(n,n)
        real(c_double) :: c_e(2,n,n)
        complex(dp) :: n_s(n,m)
        real(c_double) :: c_s(2,n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        c_e(1,:,:)=real(n_e,dp)
        c_e(2,:,:)=aimag(n_e)
        c_s(1,:,:)=real(n_s,dp)
        c_s(2,:,:)=aimag(n_s)
        call solve_continuous_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            e=n_e, &
            s=n_s, &
            max_iter=n_max_iter, &
            tol=n_tol, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_complex_solve_continuous_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            r=c_r, &
            x=c_x, &
            status=c_status, &
            has_e=1_c_int, &
            e=c_e, &
            has_s=1_c_int, &
            s=c_s, &
            has_max_iter=1_c_int, &
            max_iter=n_max_iter, &
            has_tol=1_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! riccati_complex.solve_discrete_are, option case 0.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,m)
        real(c_double) :: c_b(2,n,m)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_r(m,m)
        real(c_double) :: c_r(2,m,m)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_e(n,n)
        real(c_double) :: c_e(2,n,n)
        complex(dp) :: n_s(n,m)
        real(c_double) :: c_s(2,n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        c_e(1,:,:)=real(n_e,dp)
        c_e(2,:,:)=aimag(n_e)
        c_s(1,:,:)=real(n_s,dp)
        c_s(2,:,:)=aimag(n_s)
        call solve_discrete_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_complex_solve_discrete_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            r=c_r, &
            x=c_x, &
            status=c_status, &
            has_e=0_c_int, &
            e=c_e, &
            has_s=0_c_int, &
            s=c_s, &
            has_max_iter=0_c_int, &
            max_iter=n_max_iter, &
            has_tol=0_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        ! riccati_complex.solve_discrete_are, option case 1.
        integer, parameter :: n=3,m=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_b(n,m)
        real(c_double) :: c_b(2,n,m)
        complex(dp) :: n_q(n,n)
        real(c_double) :: c_q(2,n,n)
        complex(dp) :: n_r(m,m)
        real(c_double) :: c_r(2,m,m)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        complex(dp) :: n_e(n,n)
        real(c_double) :: c_e(2,n,n)
        complex(dp) :: n_s(n,m)
        real(c_double) :: c_s(2,n,m)
        integer :: n_max_iter
        real(dp) :: n_tol
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=-.5_dp
        end do
        n_b=0
        do i=1,n
            n_b(i,i)=1._dp
        end do
        n_q=0
        do i=1,n
            n_q(i,i)=1._dp
        end do
        n_r=0
        do i=1,n
            n_r(i,i)=1._dp
        end do
        c_x=-71
        c_status=-71
        n_e=0
        do i=1,n
            n_e(i,i)=1.1_dp
        end do
        n_s=0
        do i=1,n
            n_s(i,i)=.01_dp
        end do
        n_max_iter=100
        n_tol=1.e-11_dp
        c_iterations=-71
        c_residual=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        c_b(1,:,:)=real(n_b,dp)
        c_b(2,:,:)=aimag(n_b)
        c_q(1,:,:)=real(n_q,dp)
        c_q(2,:,:)=aimag(n_q)
        c_r(1,:,:)=real(n_r,dp)
        c_r(2,:,:)=aimag(n_r)
        c_e(1,:,:)=real(n_e,dp)
        c_e(2,:,:)=aimag(n_e)
        c_s(1,:,:)=real(n_s,dp)
        c_s(2,:,:)=aimag(n_s)
        call solve_discrete_are( &
            a=n_a, &
            b=n_b, &
            q=n_q, &
            r=n_r, &
            x=n_x, &
            status=n_status, &
            e=n_e, &
            s=n_s, &
            max_iter=n_max_iter, &
            tol=n_tol, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_riccati_complex_solve_discrete_are_f64( &
            n=int(n,c_int), &
            m=int(m,c_int), &
            a=c_a, &
            b=c_b, &
            q=c_q, &
            r=c_r, &
            x=c_x, &
            status=c_status, &
            has_e=1_c_int, &
            e=c_e, &
            has_s=1_c_int, &
            s=c_s, &
            has_max_iter=1_c_int, &
            max_iter=n_max_iter, &
            has_tol=1_c_int, &
            tol=n_tol, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) error stop 4
        if (c_iterations/=n_iterations) error stop 4
        if (c_residual/=n_residual) error stop 4
    end block
    block
        integer(c_int) :: value,status
        call scifort_matrix_equation_max_unknowns_i32(value,status)
        if (status/=0 .or. value/=matrix_equation_max_unknowns) error stop 5
    end block
    block
        integer(c_int) :: value,status
        call scifort_matrix_equation_schur_max_order_i32(value,status)
        if (status/=0 .or. value/=matrix_equation_schur_max_order) error stop 5
    end block
    block
        integer(c_int) :: value,status
        call scifort_riccati_max_states_i32(value,status)
        if (status/=0 .or. value/=riccati_max_states) error stop 5
    end block
    print *, 'Matrix solvers native/C agreement passed for 22 overloads and 3 constants'
end program
