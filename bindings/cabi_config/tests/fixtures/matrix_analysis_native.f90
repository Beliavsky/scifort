! SPDX-License-Identifier: MIT
program matrix_analysis_native_comparison
    use iso_c_binding, only: c_int,c_double
    use scifort_kinds, only: dp
    use scifort_linalg_matrix_functions, only: sqrtm,sqrtm_real,signm, &
        dense_inverse,dense_complex_schur,matrix_function_max_order
    use scifort_linalg_logarithm, only: logm,logm_real,fractional_matrix_power, &
        fractional_matrix_power_real,logm_max_order
    use scifort_linalg_expm_condition, only: expm_cond
    use scifort_linalg_polar, only: polar_max_min_dimension,polar_max_max_dimension
    use scifort_linalg_expm_frechet, only: expm_frechet_max_order
    use scifort_c_api_generated_matrix_functions_real
    use scifort_c_api_generated_matrix_functions_complex
    use scifort_c_api_generated_logarithm_real
    use scifort_c_api_generated_logarithm_complex
    use scifort_c_api_generated_expm_condition_real
    use scifort_c_api_generated_expm_condition_complex
    use scifort_c_api_generated_polar_limits
    use scifort_c_api_generated_frechet_limits
    use scifort_c_api_generated_matrix_function_limits
    use scifort_c_api_generated_logarithm_limits
    implicit none
    integer :: checks
    checks=0
    block
        ! matrix_functions_real.signm.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_tol
        integer :: n_max_iter
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_x=-71
        c_status=-71
        n_tol=0
        n_max_iter=0
        c_iterations=-71
        c_residual=-71
        call signm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_real_signm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_iter=0_c_int, &
            max_iter=n_max_iter, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL matrix_functions_real.signm: x'
            error stop 4
        end if
        if (c_iterations/=n_iterations) then
            print *, 'FAIL matrix_functions_real.signm: iterations'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL matrix_functions_real.signm: residual'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! matrix_functions_real.sqrtm.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_x=-71
        c_status=-71
        c_residual=-71
        call sqrtm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_real_sqrtm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL matrix_functions_real.sqrtm: x'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL matrix_functions_real.sqrtm: residual'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! matrix_functions_real.sqrtm_real.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_x=-71
        c_status=-71
        c_residual=-71
        call sqrtm_real( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_real_sqrtm_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL matrix_functions_real.sqrtm_real: x'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL matrix_functions_real.sqrtm_real: residual'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! matrix_functions_complex.dense_complex_schur.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_t(n,n)
        real(c_double) :: c_t(2,n,n)
        complex(dp) :: n_z(n,n)
        real(c_double) :: c_z(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_t=-71
        c_z=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call dense_complex_schur( &
            a=n_a, &
            t=n_t, &
            z=n_z, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_complex_dense_complex_schur_f64( &
            n=int(n,c_int), &
            a=c_a, &
            t=c_t, &
            z=c_z, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_t(1,:,:),c_t(2,:,:),kind=dp)/=n_t)) then
            print *, 'FAIL matrix_functions_complex.dense_complex_schur: t'
            error stop 4
        end if
        if (any(cmplx(c_z(1,:,:),c_z(2,:,:),kind=dp)/=n_z)) then
            print *, 'FAIL matrix_functions_complex.dense_complex_schur: z'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! matrix_functions_complex.dense_inverse.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_inverse(n,n)
        real(c_double) :: c_inverse(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_inverse=-71
        c_status=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call dense_inverse( &
            a=n_a, &
            inverse=n_inverse, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_complex_dense_inverse_f64( &
            n=int(n,c_int), &
            a=c_a, &
            inverse=c_inverse, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_inverse(1,:,:),c_inverse(2,:,:),kind=dp)/=n_inverse)) then
            print *, 'FAIL matrix_functions_complex.dense_inverse: inverse'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! matrix_functions_complex.signm.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_tol
        integer :: n_max_iter
        integer :: n_iterations
        integer(c_int) :: c_iterations
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_x=-71
        c_status=-71
        n_tol=0
        n_max_iter=0
        c_iterations=-71
        c_residual=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call signm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            iterations=n_iterations, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_complex_signm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_iter=0_c_int, &
            max_iter=n_max_iter, &
            iterations=c_iterations, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL matrix_functions_complex.signm: x'
            error stop 4
        end if
        if (c_iterations/=n_iterations) then
            print *, 'FAIL matrix_functions_complex.signm: iterations'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL matrix_functions_complex.signm: residual'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! matrix_functions_complex.sqrtm.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        logical :: n_real_input
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_x=-71
        c_status=-71
        c_residual=-71
        n_real_input=.false.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call sqrtm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            residual=n_residual, &
            real_input=n_real_input)
        if (n_status/=0) error stop 2
        call scifort_matrix_functions_complex_sqrtm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status, &
            residual=c_residual, &
            real_input=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL matrix_functions_complex.sqrtm: x'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL matrix_functions_complex.sqrtm: residual'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! logarithm_real.fractional_matrix_power.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_t
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        n_t=.5_dp
        c_x=-71
        c_status=-71
        call fractional_matrix_power( &
            a=n_a, &
            t=n_t, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_logarithm_real_fractional_matrix_power_f64( &
            n=int(n,c_int), &
            a=n_a, &
            t=n_t, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL logarithm_real.fractional_matrix_power: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! logarithm_real.fractional_matrix_power_real.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_t
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        n_t=.5_dp
        c_x=-71
        c_status=-71
        call fractional_matrix_power_real( &
            a=n_a, &
            t=n_t, &
            x=n_x, &
            status=n_status)
        if (n_status/=0) error stop 2
        call scifort_logarithm_real_fractional_matrix_power_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            t=n_t, &
            x=c_x, &
            status=c_status)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL logarithm_real.fractional_matrix_power_real: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! logarithm_real.logm.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        integer :: n_square_roots
        integer(c_int) :: c_square_roots
        integer :: n_terms
        integer(c_int) :: c_terms
        real(dp) :: n_tol
        integer :: n_max_sqrt
        integer :: n_max_terms
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_x=-71
        c_status=-71
        c_residual=-71
        c_square_roots=-71
        c_terms=-71
        n_tol=0
        n_max_sqrt=0
        n_max_terms=0
        call logm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            residual=n_residual, &
            square_roots=n_square_roots, &
            terms=n_terms)
        if (n_status/=0) error stop 2
        call scifort_logarithm_real_logm_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status, &
            residual=c_residual, &
            square_roots=c_square_roots, &
            terms=c_terms, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_sqrt=0_c_int, &
            max_sqrt=n_max_sqrt, &
            has_max_terms=0_c_int, &
            max_terms=n_max_terms)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL logarithm_real.logm: x'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL logarithm_real.logm: residual'
            error stop 4
        end if
        if (c_square_roots/=n_square_roots) then
            print *, 'FAIL logarithm_real.logm: square_roots'
            error stop 4
        end if
        if (c_terms/=n_terms) then
            print *, 'FAIL logarithm_real.logm: terms'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! logarithm_real.logm_real.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_x(n,n)
        real(c_double) :: c_x(n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=.01_dp
        c_x=-71
        c_status=-71
        c_residual=-71
        call logm_real( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            residual=n_residual)
        if (n_status/=0) error stop 2
        call scifort_logarithm_real_logm_real_f64( &
            n=int(n,c_int), &
            a=n_a, &
            x=c_x, &
            status=c_status, &
            residual=c_residual)
        if (c_status/=0) error stop 3
        if (any(c_x/=n_x)) then
            print *, 'FAIL logarithm_real.logm_real: x'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL logarithm_real.logm_real: residual'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! logarithm_complex.fractional_matrix_power.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_t
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        logical :: n_real_input
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        n_t=.5_dp
        c_x=-71
        c_status=-71
        n_real_input=.false.
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call fractional_matrix_power( &
            a=n_a, &
            t=n_t, &
            x=n_x, &
            status=n_status, &
            real_input=n_real_input)
        if (n_status/=0) error stop 2
        call scifort_logarithm_complex_fractional_matrix_power_f64( &
            n=int(n,c_int), &
            a=c_a, &
            t=n_t, &
            x=c_x, &
            status=c_status, &
            real_input=0_c_int)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL logarithm_complex.fractional_matrix_power: x'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! logarithm_complex.logm.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        complex(dp) :: n_x(n,n)
        real(c_double) :: c_x(2,n,n)
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_residual
        real(c_double) :: c_residual
        integer :: n_square_roots
        integer(c_int) :: c_square_roots
        integer :: n_terms
        integer(c_int) :: c_terms
        real(dp) :: n_tol
        integer :: n_max_sqrt
        integer :: n_max_terms
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        n_a(1,2)=cmplx(.01_dp,.02_dp,dp)
        c_x=-71
        c_status=-71
        c_residual=-71
        c_square_roots=-71
        c_terms=-71
        n_tol=0
        n_max_sqrt=0
        n_max_terms=0
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call logm( &
            a=n_a, &
            x=n_x, &
            status=n_status, &
            residual=n_residual, &
            square_roots=n_square_roots, &
            terms=n_terms)
        if (n_status/=0) error stop 2
        call scifort_logarithm_complex_logm_f64( &
            n=int(n,c_int), &
            a=c_a, &
            x=c_x, &
            status=c_status, &
            residual=c_residual, &
            square_roots=c_square_roots, &
            terms=c_terms, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_sqrt=0_c_int, &
            max_sqrt=n_max_sqrt, &
            has_max_terms=0_c_int, &
            max_terms=n_max_terms)
        if (c_status/=0) error stop 3
        if (any(cmplx(c_x(1,:,:),c_x(2,:,:),kind=dp)/=n_x)) then
            print *, 'FAIL logarithm_complex.logm: x'
            error stop 4
        end if
        if (c_residual/=n_residual) then
            print *, 'FAIL logarithm_complex.logm: residual'
            error stop 4
        end if
        if (c_square_roots/=n_square_roots) then
            print *, 'FAIL logarithm_complex.logm: square_roots'
            error stop 4
        end if
        if (c_terms/=n_terms) then
            print *, 'FAIL logarithm_complex.logm: terms'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_condition_real.expm_cond.
        integer, parameter :: n=3
        integer :: i
        real(dp) :: n_a(n,n)
        real(dp) :: n_condition
        real(c_double) :: c_condition
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_tol
        integer :: n_max_iterations
        integer :: n_iterations
        integer(c_int) :: c_iterations
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        c_condition=-71
        c_status=-71
        n_tol=0
        n_max_iterations=0
        c_iterations=-71
        call expm_cond( &
            a=n_a, &
            condition=n_condition, &
            status=n_status, &
            iterations=n_iterations)
        if (n_status/=0) error stop 2
        call scifort_expm_condition_real_expm_cond_f64( &
            n=int(n,c_int), &
            a=n_a, &
            condition=c_condition, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            iterations=c_iterations)
        if (c_status/=0) error stop 3
        if (c_condition/=n_condition) then
            print *, 'FAIL expm_condition_real.expm_cond: condition'
            error stop 4
        end if
        if (c_iterations/=n_iterations) then
            print *, 'FAIL expm_condition_real.expm_cond: iterations'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        ! expm_condition_complex.expm_cond.
        integer, parameter :: n=3
        integer :: i
        complex(dp) :: n_a(n,n)
        real(c_double) :: c_a(2,n,n)
        real(dp) :: n_condition
        real(c_double) :: c_condition
        integer :: n_status
        integer(c_int) :: c_status
        real(dp) :: n_tol
        integer :: n_max_iterations
        integer :: n_iterations
        integer(c_int) :: c_iterations
        n_a=0
        do i=1,n
            n_a(i,i)=1.0_dp+.1_dp*i
        end do
        c_condition=-71
        c_status=-71
        n_tol=0
        n_max_iterations=0
        c_iterations=-71
        c_a(1,:,:)=real(n_a,dp)
        c_a(2,:,:)=aimag(n_a)
        call expm_cond( &
            a=n_a, &
            condition=n_condition, &
            status=n_status, &
            iterations=n_iterations)
        if (n_status/=0) error stop 2
        call scifort_expm_condition_complex_expm_cond_f64( &
            n=int(n,c_int), &
            a=c_a, &
            condition=c_condition, &
            status=c_status, &
            has_tol=0_c_int, &
            tol=n_tol, &
            has_max_iterations=0_c_int, &
            max_iterations=n_max_iterations, &
            iterations=c_iterations)
        if (c_status/=0) error stop 3
        if (c_condition/=n_condition) then
            print *, 'FAIL expm_condition_complex.expm_cond: condition'
            error stop 4
        end if
        if (c_iterations/=n_iterations) then
            print *, 'FAIL expm_condition_complex.expm_cond: iterations'
            error stop 4
        end if
        checks=checks+1
    end block
    block
        integer(c_int) :: value,status
        call scifort_polar_max_min_dimension_i32(value,status)
        if (status/=0 .or. value/=polar_max_min_dimension) error stop 5
        checks=checks+1
    end block
    block
        integer(c_int) :: value,status
        call scifort_polar_max_max_dimension_i32(value,status)
        if (status/=0 .or. value/=polar_max_max_dimension) error stop 5
        checks=checks+1
    end block
    block
        integer(c_int) :: value,status
        call scifort_expm_frechet_max_order_i32(value,status)
        if (status/=0 .or. value/=expm_frechet_max_order) error stop 5
        checks=checks+1
    end block
    block
        integer(c_int) :: value,status
        call scifort_matrix_function_max_order_i32(value,status)
        if (status/=0 .or. value/=matrix_function_max_order) error stop 5
        checks=checks+1
    end block
    block
        integer(c_int) :: value,status
        call scifort_logm_max_order_i32(value,status)
        if (status/=0 .or. value/=logm_max_order) error stop 5
        checks=checks+1
    end block
    if (checks/=20) error stop 6
    print *, 'Matrix analysis native/C agreement passed for 15 overloads and 5 constants'
end program
