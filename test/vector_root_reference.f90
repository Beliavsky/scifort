! SPDX-License-Identifier: MIT
! Independent direct native calls for foreign-interface integration tests.
module vector_root_reference_module
    use iso_c_binding, only : c_int, c_double
    use scifort_kinds, only : dp
    use scifort_optimize_root, only : vector_root_result, fsolve, broyden1, broyden2, &
        anderson, linearmixing, diagbroyden, excitingmixing, root, newton_krylov, &
        vector_root_linear_operator
    implicit none
    private
    public :: vector_root_reference
contains
    recursive subroutine vector_root_reference(which, custom, data, counts, text) bind(c)
        integer(c_int), value, intent(in) :: which !! reviewed test case index, zero through thirteen
        integer(c_int), value, intent(in) :: custom !! one uses analytic Jacobian/custom norm
        real(c_double), intent(out) :: data(15) !! copied numeric fields, zero for absent workspaces
        integer(c_int), intent(out) :: counts(13) !! counters, native status, success and extents
        integer(c_int), intent(out) :: text(176) !! full fixed-length method and message ASCII codes
        type(vector_root_result) :: value
        integer :: i
        procedure(norm), pointer :: norm_ptr
        procedure(jacobian), pointer :: jac_ptr

        nullify(norm_ptr)
        nullify(jac_ptr)
        if (custom == 1) then
            norm_ptr => norm
            jac_ptr => jacobian
        end if
        select case (which)
        case (0)
            value = fsolve(residual, [0.0_dp, 0.0_dp], jac=jac_ptr)
        case (1)
            value = broyden1(residual, [0.0_dp, 0.0_dp], alpha=1.0_dp, &
                maxiter=100, f_tol=1.0e-10_dp, tol_norm=norm_ptr)
        case (2)
            value = broyden2(residual, [0.0_dp, 0.0_dp], alpha=1.0_dp, &
                maxiter=100, f_tol=1.0e-10_dp, tol_norm=norm_ptr)
        case (3)
            value = anderson(residual, [0.0_dp, 0.0_dp], alpha=1.0_dp, &
                maxiter=100, f_tol=1.0e-10_dp, tol_norm=norm_ptr)
        case (4)
            value = linearmixing(residual, [0.0_dp, 0.0_dp], alpha=1.0_dp, &
                maxiter=100, f_tol=1.0e-10_dp, tol_norm=norm_ptr)
        case (5)
            value = diagbroyden(residual, [0.0_dp, 0.0_dp], alpha=1.0_dp, &
                maxiter=100, f_tol=1.0e-10_dp, tol_norm=norm_ptr)
        case (6)
            value = excitingmixing(residual, [0.0_dp, 0.0_dp], alpha=1.0_dp, &
                maxiter=100, f_tol=1.0e-10_dp, tol_norm=norm_ptr)
        case (7)
            value = root(residual, [0.0_dp, 0.0_dp], method='lm', jac=jac_ptr)
        case (8)
            value = root(residual, [0.0_dp, 0.0_dp], method='df-sane')
        case (9)
            value = root(residual, [0.0_dp, 0.0_dp], method='krylov', tol_norm=norm_ptr)
        case (10)
            value = newton_krylov(residual, [0.0_dp, 0.0_dp], tol_norm=norm_ptr)
        case (11)
            value = root(residual, [0.0_dp, 0.0_dp], method='krylov', &
                inner_solver=linear_solver, inner_m=identity_operator, &
                inner_m_update=accepted_update, jacobian_product=exact_product)
        case (12)
            value = newton_krylov(residual, [0.0_dp, 0.0_dp], &
                inner_solver=linear_solver, inner_m=identity_operator, &
                inner_m_update=accepted_update, jacobian_product=exact_product)
        case (13)
            value = root(nonsymmetric_residual, [0.0_dp, 0.0_dp], method='lm', &
                jac=nonsymmetric_jacobian)
        end select
        data = 0.0_c_double
        counts = 0_c_int
        data(1:2) = value%x
        data(3:4) = value%fun
        counts(1:5) = [value%nfev, value%njev, value%nit, value%status, &
            merge(1, 0, value%success)]
        counts(6:7) = [size(value%x), size(value%fun)]
        if (allocated(value%fjac)) then
            counts(8:9) = shape(value%fjac)
            data(5:8) = reshape(value%fjac, [4])
        end if
        if (allocated(value%r)) then
            counts(10) = size(value%r)
            data(9:11) = value%r
        end if
        if (allocated(value%qtf)) then
            counts(11) = size(value%qtf)
            data(12:13) = value%qtf
        end if
        if (allocated(value%ipvt)) then
            counts(12) = size(value%ipvt)
            data(14:15) = real(value%ipvt, dp)
        end if
        text(1:16) = [(iachar(value%method(i:i)), i=1,16)]
        text(17:176) = [(iachar(value%message(i:i)), i=1,160)]
    end subroutine vector_root_reference

    recursive subroutine residual(x, f)
        !! n = size(x) = 2; this fixture uses two equations.
        real(dp), intent(in) :: x(:) !! shape (n); current point
        real(dp), intent(out) :: f(:) !! shape (n); linear residual
        f = [1.0_dp, 2.0_dp]-x
    end subroutine residual

    recursive subroutine jacobian(x, jac)
        !! n = size(x) = 2.
        real(dp), intent(in) :: x(:) !! shape (n); current point
        real(dp), intent(out) :: jac(:, :) !! shape (n,n); exact residual Jacobian
        jac = 0.0_dp
        jac(1,1) = -1.0_dp
        jac(2,2) = -1.0_dp
    end subroutine jacobian

    recursive function norm(x) result(value)
        !! n = size(x) >= 1.
        real(dp), intent(in) :: x(:) !! shape (n); residual or step to measure
        real(dp) :: value
        value = maxval(abs(x))
    end function norm

    recursive subroutine identity_operator(x, y, ok)
        !! n = size(x) >= 1.
        real(dp), intent(in) :: x(:) !! shape (n); input vector
        real(dp), intent(out) :: y(:) !! shape (n); identity product
        logical, intent(out) :: ok !! true for successful evaluation
        y = x
        ok = .true.
    end subroutine identity_operator

    recursive subroutine exact_product(x, v, y, ok)
        !! n = size(x) >= 1.
        real(dp), intent(in) :: x(:) !! shape (n); current nonlinear point
        real(dp), intent(in) :: v(:) !! shape (n); product direction
        real(dp), intent(out) :: y(:) !! shape (n); exact J(x)*v for this linear system
        logical, intent(out) :: ok !! true for successful evaluation
        y = -v
        ok = .true.
    end subroutine exact_product

    recursive subroutine accepted_update(x, f)
        !! n = size(x) >= 1; this reference preconditioner requires no update.
        real(dp), intent(in) :: x(:) !! shape (n); accepted point
        real(dp), intent(in) :: f(:) !! shape (n); corresponding residual
    end subroutine accepted_update

    recursive subroutine linear_solver(action, preconditioner, rhs, rtol, budget, solution, ok)
        !! n = size(rhs) = 2; both operators act on vectors of length n.
        procedure(vector_root_linear_operator) :: action !! native Jacobian action
        procedure(vector_root_linear_operator) :: preconditioner !! native preconditioner action
        real(dp), intent(in) :: rhs(:) !! shape (n); requested right-hand side
        real(dp), intent(in) :: rtol !! requested relative tolerance
        integer, intent(in) :: budget !! requested iteration budget
        real(dp), intent(out) :: solution(:) !! shape (n); solution for J=-I
        logical, intent(out) :: ok !! true when all native operator calls succeeded
        real(dp) :: work(size(rhs)), basis(size(rhs))
        logical :: success
        integer :: i
        call preconditioner(rhs, work, ok)
        do i = 1, size(rhs)
            basis = 0.0_dp
            basis(i) = 1.0_dp
            call action(basis, work, success)
            ok = ok.and.success
        end do
        solution = -rhs
    end subroutine linear_solver

    recursive subroutine nonsymmetric_residual(x, f)
        !! n = size(x) = 2.
        real(dp), intent(in) :: x(:) !! shape (n); current point
        real(dp), intent(out) :: f(:) !! shape (n); nonsymmetric linear-system residual
        f = [x(1)+2*x(2)-5, 3*x(1)+4*x(2)-11]
    end subroutine nonsymmetric_residual

    recursive subroutine nonsymmetric_jacobian(x, jac)
        !! n = size(x) = 2.
        real(dp), intent(in) :: x(:) !! shape (n); current point
        real(dp), intent(out) :: jac(:, :) !! shape (n,n); exact nonsymmetric Jacobian
        jac = reshape([1.0_dp, 3.0_dp, 2.0_dp, 4.0_dp], [2,2])
    end subroutine nonsymmetric_jacobian
end module vector_root_reference_module
