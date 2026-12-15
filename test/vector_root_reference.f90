! SPDX-License-Identifier: MIT
! Independent direct native calls for foreign-interface integration tests.
module vector_root_reference_module
    use iso_c_binding, only : c_int, c_double
    use scifort_kinds, only : dp
    use scifort_optimize_root, only : vector_root_result, fsolve, broyden1, broyden2, &
        anderson, linearmixing, diagbroyden, excitingmixing
    implicit none
    private
    public :: vector_root_reference
contains
    recursive subroutine vector_root_reference(which, custom, data, counts, text) bind(c)
        integer(c_int), value, intent(in) :: which !! method index, zero through six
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
end module vector_root_reference_module
