! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_adaptive_quadrature_bridge
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_integrate_quadpack, only : quad
    use scifort_integrate_quad_vec, only : quad_vec
    implicit none
    private
    public :: adaptive_quad, adaptive_quad_vec
    abstract interface
        function scalar_integrand(x) result(value)
            import dp
            implicit none
            real(dp), intent(in) :: x !! integration point
            real(dp) :: value
        end function
        subroutine vector_integrand(x, values)
            import dp
            implicit none
            real(dp), intent(in) :: x !! integration point
            real(dp), intent(out) :: values(:) !! component values; callback-defined length
        end subroutine
    end interface
contains
    recursive subroutine adaptive_quad(f, a, b, points, epsabs, epsrel, limit, has_points, &
            weight, wvar, wvar2, limlst, maxp1, value, abserr, neval, status)
        !! Adaptive scalar quadrature with explicit breakpoint presence and weight selection.
        !! @dimension p = size(points)
        !! @require p >= 0
        !! p>=0 is unrestricted; native validation checks breakpoint location/count.
        procedure(scalar_integrand) :: f !! caller scalar integrand, without weighting applied
        real(dp), intent(in) :: a !! lower bound, possibly infinite
        real(dp), intent(in) :: b !! upper bound, possibly infinite; reversal permitted
        real(dp), intent(in) :: epsabs !! absolute tolerance following native QUADPACK rules
        real(dp), intent(in) :: epsrel !! relative tolerance following native QUADPACK rules
        integer, intent(in) :: limit !! maximum adaptive subintervals, positive
        real(dp), intent(in) :: points(:) !! shape (p); breakpoints, ignored when omitted
        integer, intent(in) :: has_points !! 1 supplies points, including empty; 0 omits them
        integer, intent(in) :: weight !! 0 none, 1 cos, 2 sin, 3 alg, 4 alg-loga, 5 alg-logb, 6 alg-log, 7 cauchy
        real(dp), intent(in) :: wvar !! frequency, alpha or pole; NaN represents absent required option
        real(dp), intent(in) :: wvar2 !! beta for algebraic weights; NaN represents absent option
        integer, intent(in) :: limlst !! maximum infinite Fourier cycles, at least 3 when used
        integer, intent(in) :: maxp1 !! positive Chebyshev-moment capacity when used
        real(dp), intent(out) :: value !! native adaptive estimate
        real(dp), intent(out) :: abserr !! native absolute-error estimate
        integer, intent(out) :: neval !! native integrand evaluation count
        integer, intent(out) :: status !! native 0..7; 6 invalid option/workspace; callback failure handled by adapter
        character(len=16) :: selected_weight
        value = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        neval = 0
        status = 6
        if (has_points /= 0 .and. has_points /= 1) return
        if (.not. workspace_safe(limit, size(points), has_points, weight, limlst, maxp1)) return
        selected_weight = weight_name(weight)
        if (weight == 0) then
            if (has_points == 1) then
                call quad(f,a,b,value,abserr,epsabs,epsrel,limit,neval,status,points=points)
            else
                call quad(f,a,b,value,abserr,epsabs,epsrel,limit,neval,status)
            end if
        else
            if (has_points == 1) then
                call quad(f,a,b,value,abserr,epsabs,epsrel,limit,neval,status, &
                    points=points,weight=trim(selected_weight),wvar=wvar,wvar2=wvar2,limlst=limlst,maxp1=maxp1)
            else
                call quad(f,a,b,value,abserr,epsabs,epsrel,limit,neval,status, &
                    weight=trim(selected_weight),wvar=wvar,wvar2=wvar2,limlst=limlst,maxp1=maxp1)
            end if
        end if
    end subroutine

    recursive subroutine adaptive_quad_vec(f, a, b, points, epsabs, epsrel, limit, has_points, &
            norm, values, abserr, neval, status)
        !! Adaptive vector integration using native componentwise scalar QUADPACK calls.
        !! @dimension p = size(points)
        !! @require p >= 0
        !! @dimension m = size(values)
        !! @require m >= 0
        !! Native success requires m>=1. Every callback output has m entries.
        procedure(vector_integrand) :: f !! caller vector integrand at a scalar integration point
        real(dp), intent(in) :: a !! lower bound, possibly infinite
        real(dp), intent(in) :: b !! upper bound, possibly infinite; reversal permitted
        real(dp), intent(in) :: epsabs !! absolute error-norm tolerance
        real(dp), intent(in) :: epsrel !! relative error tolerance
        integer, intent(in) :: limit !! maximum scalar subintervals per component
        real(dp), intent(in) :: points(:) !! shape (p); breakpoints, ignored when omitted
        integer, intent(in) :: has_points !! 1 supplies points, including empty; 0 omits them
        integer, intent(in) :: norm !! 0 Euclidean error norm; 1 maximum component error
        real(dp), intent(out) :: values(:) !! shape (m); integral of each callback component
        real(dp), intent(out) :: abserr !! native norm of component absolute-error estimates
        integer, intent(out) :: neval !! total native callback evaluations across components
        integer, intent(out) :: status !! native 0..7; 6 invalid option/workspace; adapter maps callback failure to 8
        character(len=3) :: selected_norm
        values = quiet_nan(0.0_dp)
        abserr = quiet_nan(0.0_dp)
        neval = 0
        status = 6
        if (has_points /= 0 .and. has_points /= 1) return
        if (.not. workspace_safe(limit, size(points), has_points, 0, 0, 0)) return
        selected_norm = 'bad'
        if (norm == 0) selected_norm = '2'
        if (norm == 1) selected_norm = 'max'
        if (has_points == 1) then
            call quad_vec(f,a,b,values,abserr,epsabs,epsrel,limit,points,trim(selected_norm),neval,status)
        else
            call quad_vec(f,a,b,values,abserr,epsabs,epsrel,limit,norm=trim(selected_norm),neval=neval,status=status)
        end if
    end subroutine

    pure function workspace_safe(limit, p, has_points, weight, limlst, maxp1) result(ok)
        !! Check workspace integer arithmetic before native default-integer size calculations.
        integer, intent(in) :: limit !! requested scalar subdivision capacity
        integer, intent(in) :: p !! breakpoint count, nonnegative
        integer, intent(in) :: has_points !! breakpoint-presence flag
        integer, intent(in) :: weight !! weight selector
        integer, intent(in) :: limlst !! requested Fourier-cycle capacity
        integer, intent(in) :: maxp1 !! requested moment capacity
        logical :: ok
        integer(int64) :: needed
        needed = 4_int64*max(0,limit)
        if (weight == 0 .and. has_points == 1) needed = needed + int(p,int64) + 2_int64
        if (weight == 1 .or. weight == 2) then
            ! Bound both finite and infinite Fourier workspace formulas.
            needed = needed + 2_int64*max(0,limlst) + 25_int64*max(0,maxp1)
        end if
        ok = needed <= int(huge(0),int64)
    end function

    function weight_name(weight) result(name)
        integer, intent(in) :: weight !! ABI weight selector
        character(len=16) :: name
        select case (weight)
        case (0)
            name = ''
        case (1)
            name = 'cos'
        case (2)
            name = 'sin'
        case (3)
            name = 'alg'
        case (4)
            name = 'alg-loga'
        case (5)
            name = 'alg-logb'
        case (6)
            name = 'alg-log'
        case (7)
            name = 'cauchy'
        case default
            name = '_invalid_'
        end select
    end function
end module
