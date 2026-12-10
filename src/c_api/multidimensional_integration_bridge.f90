! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_multidimensional_integration_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_random, only : rng_state
    use scifort_integrate_tanhsinh, only : tanhsinh
    use scifort_integrate_qmc_quad, only : qmc_quad
    use scifort_integrate_cubature, only : cubature
    implicit none
    private
    public :: integration_tanhsinh, integration_qmc_quad, integration_cubature, integration_cubature_vec
    abstract interface
        function scalar_integrand(x) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: x !! integration point
            real(dp) :: value
        end function
        function point_integrand(x) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: x(:) !! point coordinates; length defined by integration caller
            real(dp) :: value
        end function
        subroutine point_vector_integrand(x, values)
            import dp
            implicit none
            real(dp), intent(in) :: x(:) !! point coordinates; length defined by integration caller
            real(dp), intent(out) :: values(:) !! components; length defined by integration caller
        end subroutine
    end interface
contains
    recursive subroutine integration_tanhsinh(f,a,b,maxlevel,minlevel,atol,rtol,value,abserr,neval,status)
        !! Native tanh-sinh integration with conservative integer-counter preflight.
        procedure(scalar_integrand) :: f !! caller scalar integrand
        real(dp), intent(in) :: a !! lower bound, possibly infinite
        real(dp), intent(in) :: b !! upper bound, possibly infinite; reversal allowed
        integer, intent(in) :: maxlevel !! nonnegative maximum refinement level within counter capacity
        integer, intent(in) :: minlevel !! earliest convergence level, between zero and maxlevel
        real(dp), intent(in) :: atol !! finite nonnegative absolute tolerance
        real(dp), intent(in) :: rtol !! finite nonnegative relative tolerance
        real(dp), intent(out) :: value !! native integral estimate
        real(dp), intent(out) :: abserr !! native last-level/tail error estimate
        integer, intent(out) :: neval !! callback evaluation count
        integer, intent(out) :: status !! native 0 success, 2 argument, 3 numerical failure, 4 maxlevel
        integer(int64) :: maximum_evaluations
        value = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        neval = 0
        status = 2
        if (maxlevel >= 0) then
            if (maxlevel >= bit_size(0)-1) return
            ! Each level visits at most 12*2**level+1 nodes on transformed [-6,6].
            maximum_evaluations = 12_int64*(2_int64**(maxlevel+1)-1_int64)+int(maxlevel+1,int64)
            if (maximum_evaluations > int(huge(0),int64)) return
        end if
        call tanhsinh(f,a,b,value,abserr,maxlevel,minlevel,atol,rtol,neval,status)
    end subroutine

    recursive subroutine integration_qmc_quad(f,a,b,state,n_estimates,n_points,value,standard_error,neval,status)
        !! Native scrambled-Halton integration with explicit caller RNG state.
        !! @dimension d = size(a)
        !! @require d >= 0
        !! Native success requires d>=1 and size(b)=d; bounds are finite.
        procedure(point_integrand) :: f !! caller scalar function of a d-coordinate point
        real(dp), intent(in) :: a(:) !! shape (d); lower bounds by coordinate
        real(dp), intent(in) :: b(:) !! shape (d); upper bounds; reversed bounds permitted
        type(rng_state), intent(inout) :: state !! explicit caller RNG stream, advanced natively
        integer, intent(in) :: n_estimates !! positive number of independent scrambled estimates
        integer, intent(in) :: n_points !! positive number of Halton points per estimate
        real(dp), intent(out) :: value !! native mean integral estimate
        real(dp), intent(out) :: standard_error !! standard error; NaN for a single estimate
        integer, intent(out) :: neval !! native evaluation count, zero on early failure
        integer, intent(out) :: status !! native 0 success, 1 shape, 2 argument, 3 numerical failure
        value = quiet_nan(0.0_dp)
        standard_error = quiet_nan(0.0_dp)
        neval = 0
        status = 1
        if (size(a) < 1 .or. size(b) /= size(a)) return
        status = 2
        if (n_points == huge(0)) return
        if (n_estimates > 0 .and. n_points > 0) then
            if (int(n_estimates,int64)*int(n_points,int64) > int(huge(0),int64)) return
            if (int(n_estimates,int64)*int(n_estimates-1,int64) > int(huge(0),int64)) return
        end if
        call qmc_quad(f,a,b,value,standard_error,state,n_estimates,n_points,neval,status)
    end subroutine

    recursive subroutine integration_cubature(f,a,b,points,has_points,rule,rtol,atol, &
            max_subdivisions,value,abserr,neval,subdivisions,status)
        !! Native scalar cubature on a possibly infinite/reversed hyperrectangle.
        !! @dimension d = size(a)
        !! @require d >= 0
        !! @dimension p = size(points,2)
        !! @require p >= 0
        !! Native success requires d>=1; points has d rows and p columns, including p=0.
        procedure(point_integrand) :: f !! caller scalar function of a d-coordinate point
        real(dp), intent(in) :: a(:) !! shape (d); lower bounds by coordinate
        real(dp), intent(in) :: b(:) !! shape (d); upper bounds by coordinate
        real(dp), intent(in) :: points(:,:) !! shape (d,p); points to avoid, one per column
        integer, intent(in) :: has_points !! 0 omits optional points; 1 supplies them, including empty
        integer, intent(in) :: rule !! 0 gk21, 1 gk15, 2 gauss-kronrod, 3 genz-malik
        real(dp), intent(in) :: rtol !! relative tolerance, nonnegative
        real(dp), intent(in) :: atol !! absolute tolerance, nonnegative
        integer, intent(in) :: max_subdivisions !! maximum refinements, nonnegative
        real(dp), intent(out) :: value !! native scalar integral estimate
        real(dp), intent(out) :: abserr !! native absolute-error estimate
        integer, intent(out) :: neval !! callback evaluation count
        integer, intent(out) :: subdivisions !! completed adaptive refinements
        integer, intent(out) :: status !! native 0 success, 1 shape, 2 argument, 3 numerical failure, 4 limit
        character(len=20) :: selected
        value = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        neval = 0
        subdivisions = 0
        status = 1
        if (size(b) /= size(a) .or. size(points,1) /= size(a)) return
        status = 2
        if (has_points /= 0 .and. has_points /= 1) return
        selected = cubature_rule(rule)
        if (has_points == 1) then
            call cubature(f,a,b,value,abserr,trim(selected),rtol,atol,max_subdivisions, &
                points,neval,subdivisions,status)
        else
            call cubature(f,a,b,value,abserr,trim(selected),rtol,atol,max_subdivisions, &
                neval=neval,subdivisions=subdivisions,status=status)
        end if
    end subroutine

    recursive subroutine integration_cubature_vec(f,a,b,points,has_points,rule,rtol,atol, &
            max_subdivisions,values,errors,neval,subdivisions,status)
        !! Native vector cubature; all components share each multidimensional evaluation.
        !! @dimension d = size(a)
        !! @require d >= 0
        !! @dimension p = size(points,2)
        !! @require p >= 0
        !! @dimension m = size(values)
        !! @require m >= 0
        !! Native success requires d>=1, m>=1; errors has m entries; points has d rows.
        procedure(point_vector_integrand) :: f !! caller m-component function of a d-coordinate point
        real(dp), intent(in) :: a(:) !! shape (d); lower bounds by coordinate
        real(dp), intent(in) :: b(:) !! shape (d); upper bounds by coordinate
        real(dp), intent(in) :: points(:,:) !! shape (d,p); points to avoid, one per column
        integer, intent(in) :: has_points !! 0 omits optional points; 1 supplies them, including empty
        integer, intent(in) :: rule !! 0 gk21, 1 gk15, 2 gauss-kronrod, 3 genz-malik
        real(dp), intent(in) :: rtol !! relative tolerance, nonnegative
        real(dp), intent(in) :: atol !! absolute tolerance, nonnegative
        integer, intent(in) :: max_subdivisions !! maximum refinements, nonnegative
        real(dp), intent(out) :: values(:) !! shape (m); native component integral estimates
        real(dp), intent(out) :: errors(:) !! shape (m); native component absolute-error estimates
        integer, intent(out) :: neval !! callback evaluation count
        integer, intent(out) :: subdivisions !! completed adaptive refinements
        integer, intent(out) :: status !! native 0..4; adapter maps C callback failure to 8
        character(len=20) :: selected
        values = quiet_nan(0.0_dp)
        errors = quiet_nan(0.0_dp)
        neval = 0
        subdivisions = 0
        status = 1
        if (size(b) /= size(a) .or. size(points,1) /= size(a)) return
        if (size(errors) /= size(values)) return
        status = 2
        if (has_points /= 0 .and. has_points /= 1) return
        selected = cubature_rule(rule)
        if (has_points == 1) then
            call cubature(f,a,b,values,errors,trim(selected),rtol,atol,max_subdivisions, &
                points,neval,subdivisions,status)
        else
            call cubature(f,a,b,values,errors,trim(selected),rtol,atol,max_subdivisions, &
                neval=neval,subdivisions=subdivisions,status=status)
        end if
    end subroutine

    function cubature_rule(rule) result(name)
        integer, intent(in) :: rule !! stable ABI rule selector
        character(len=20) :: name
        select case (rule)
        case (0)
            name = 'gk21'
        case (1)
            name = 'gk15'
        case (2)
            name = 'gauss-kronrod'
        case (3)
            name = 'genz-malik'
        case default
            name = '_invalid_'
        end select
    end function
end module
