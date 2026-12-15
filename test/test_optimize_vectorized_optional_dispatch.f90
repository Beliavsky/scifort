! SPDX-License-Identifier: MIT
program test_optimize_vectorized_optional_dispatch
    use scifort_kinds, only: dp
    use scifort_optimize_root_scalar, only: find_root_result, bracket_root_result, &
        find_root_vectorized_into, bracket_root_vectorized_into
    use scifort_optimize_minimize_scalar, only: find_minimum_result, bracket_minimum_result, &
        find_minimum_vectorized_into, bracket_minimum_vectorized_into
    implicit none
    real(dp) :: root_bracket(2,2,3), minimum_bracket(3,2,3), points(2,3), tolerance(2,1)
    real(dp) :: empty_bracket(2,0)
    type(find_root_result) :: roots(2,3), roots_empty(0)
    type(find_minimum_result) :: minima(2,3)
    type(bracket_root_result) :: root_intervals(2,3)
    type(bracket_minimum_result) :: minimum_intervals(2,3)
    integer :: checks, root_calls, saved_calls

    checks=0
    root_calls=0
    root_bracket(1,:,:)=0
    root_bracket(2,:,:)=10
    minimum_bracket(1,:,:)=0
    minimum_bracket(2,:,:)=2
    minimum_bracket(3,:,:)=10
    tolerance=1e-10_dp

    ! Optional typed snapshots, parameter matrices and callbacks are all absent.
    call find_root_vectorized_into(f=root_objective,bracket=root_bracket,res=roots, &
        xatol=tolerance,maxiter=64)
    call check(all(roots%success),'root grid dispatch with absent typed arguments')
    call check(maxval(abs(roots%x-sqrt(2.0_dp)))<1e-8_dp,'root grid values')
    call find_minimum_vectorized_into(f=minimum_objective,bracket=minimum_bracket, &
        res=minima,xatol=tolerance,maxiter=64)
    call check(all(minima%success),'minimum grid dispatch with absent typed arguments')
    call check(maxval(abs(minima%x-2.0_dp))<1e-6_dp,'minimum grid values')

    points=0
    call bracket_root_vectorized_into(f=root_objective,xl0=points,res=root_intervals,maxiter=64)
    call check(all(root_intervals%success),'root bracket dispatch with absent optional arrays')
    call check(all(root_intervals%xl<=sqrt(2.0_dp)).and. &
        all(root_intervals%xr>=sqrt(2.0_dp)),'root bracket containment')
    points=5
    call bracket_minimum_vectorized_into(f=minimum_objective,xm0=points, &
        res=minimum_intervals,maxiter=64)
    call check(all(minimum_intervals%success),'minimum bracket dispatch with absent arrays')
    call check(all(minimum_intervals%fm<=minimum_intervals%fl).and. &
        all(minimum_intervals%fm<=minimum_intervals%fr),'minimum bracket inequalities')

    saved_calls=root_calls
    call find_root_vectorized_into(f=root_objective,bracket=empty_bracket,res=roots_empty)
    call check(root_calls==saved_calls,'empty grid does not call objective')
    roots%x=713
    call find_root_vectorized_into(f=root_objective,bracket=root_bracket,res=roots,maxiter=-1)
    call check(all(roots%status==-5).and.all(roots%x==0), &
        'early controller return initializes every result field')
    call check(root_calls==saved_calls,'invalid iteration limit does not call objective')
    write(*,'(a,i0)') 'vectorized optional dispatch checks: ',checks
contains
    subroutine check(condition,label)
        logical, intent(in) :: condition !! required numerical or dispatch property
        character(len=*), intent(in) :: label !! diagnostic name on failure
        checks=checks+1
        if (.not.condition) then
            write(*,'(a)') 'FAIL: '//label
            error stop 1
        end if
    end subroutine check

    subroutine root_objective(x,y)
        !! n=size(x)>=0; callback output has the same extent.
        real(dp), intent(in) :: x(:) !! shape (n); packed active abscissae
        real(dp), intent(out) :: y(:) !! shape (n); polynomial objective values
        root_calls=root_calls+1
        y=x*x-2
    end subroutine root_objective

    subroutine minimum_objective(x,y)
        !! n=size(x)>=0; callback output has the same extent.
        real(dp), intent(in) :: x(:) !! shape (n); packed active abscissae
        real(dp), intent(out) :: y(:) !! shape (n); squared distance to minimum
        y=(x-2)**2
    end subroutine minimum_objective
end program test_optimize_vectorized_optional_dispatch
