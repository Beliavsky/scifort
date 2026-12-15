! SPDX-License-Identifier: MIT
! Also compiled from the standalone module plan to check its MINPACK dependency.
program test_vector_root_standalone
    use scifort_kinds, only : dp
    use scifort_optimize_root, only : fsolve, root, vector_root_result
    implicit none
    type(vector_root_result) :: result

    result=fsolve(residual,[0.0_dp,0.0_dp])
    call check_result(result)
    result=fsolve(residual,[0.0_dp,0.0_dp],jac=jacobian)
    call check_result(result)
    result=root(residual,[0.0_dp,0.0_dp],method='lm',jac=jacobian)
    call check_result(result)
    print '(a)', 'test_vector_root_standalone: PASS'
contains
    subroutine residual(x,values)
        !! This fixture has two parameters and two residual equations.
        real(dp), intent(in) :: x(:) !! shape (2); candidate parameters
        real(dp), intent(out) :: values(:) !! shape (2); linear residuals
        values=x-[1.0_dp,2.0_dp]
    end subroutine residual

    subroutine jacobian(x,values)
        !! The residual Jacobian is the two-by-two identity matrix.
        real(dp), intent(in) :: x(:) !! shape (2); candidate parameters
        real(dp), intent(out) :: values(:,:) !! shape (2,2); residual Jacobian
        if (size(x)/=2) error stop 'standalone Jacobian input shape'
        values=0.0_dp
        values(1,1)=1.0_dp
        values(2,2)=1.0_dp
    end subroutine jacobian

    subroutine check_result(result)
        type(vector_root_result), intent(in) :: result !! complete native solver diagnostics
        if (.not.result%success) error stop 'standalone MINPACK convergence'
        if (.not.allocated(result%x)) error stop 'standalone MINPACK result allocation'
        if (.not.allocated(result%fun)) error stop 'standalone MINPACK residual allocation'
        if (size(result%x)/=2.or.size(result%fun)/=2) error stop 'standalone result shapes'
        if (any(abs(result%x-[1.0_dp,2.0_dp])>1.e-12_dp)) error stop 'standalone MINPACK solution'
        if (any(abs(result%fun)>1.e-12_dp)) error stop 'standalone MINPACK residual'
        if (result%nfev<1) error stop 'standalone MINPACK evaluation accounting'
    end subroutine check_result
end program test_vector_root_standalone
