! SPDX-License-Identifier: MIT
! Value transfer only; numerical algorithms remain in their native modules.
module scifort_linear_optimization_support
    use scifort_optimize_linear_least_squares, only : linear_lsq_result
    use scifort_optimize_isotonic, only : isotonic_result
    use scifort_optimize_quadratic_assignment, only : qap_result
    use scifort_optimize_linprog, only : linprog_result
    use scifort_optimize_milp, only : milp_result
    implicit none
    private
    public :: linear_lsq_returned
    public :: isotonic_returned
    public :: qap_returned
    public :: linprog_returned
    public :: milp_returned
    public :: linear_lsq_message_codes
    public :: linprog_message_codes
    public :: milp_message_codes
contains
    pure recursive function linear_lsq_returned(value) result(completed)
        !! Returned numerical failures are transferable diagnostics.
        type(linear_lsq_result), intent(in) :: value !! native result, independent of convergence
        logical :: completed
        completed=.true.
    end function linear_lsq_returned
    pure recursive function linear_lsq_message_codes(value) result(codes)
        type(linear_lsq_result), intent(in) :: value !! native result whose message is copied
        integer, allocatable :: codes(:) !! trimmed ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function linear_lsq_message_codes
    pure recursive function isotonic_returned(value) result(completed)
        !! Returned numerical failures are transferable diagnostics.
        type(isotonic_result), intent(in) :: value !! native result, independent of convergence
        logical :: completed
        completed=.true.
    end function isotonic_returned
    pure recursive function qap_returned(value) result(completed)
        !! Returned numerical failures are transferable diagnostics.
        type(qap_result), intent(in) :: value !! native result, independent of convergence
        logical :: completed
        completed=.true.
    end function qap_returned
    pure recursive function linprog_returned(value) result(completed)
        !! Returned numerical failures are transferable diagnostics.
        type(linprog_result), intent(in) :: value !! native result, independent of convergence
        logical :: completed
        completed=.true.
    end function linprog_returned
    pure recursive function linprog_message_codes(value) result(codes)
        type(linprog_result), intent(in) :: value !! native result whose message is copied
        integer, allocatable :: codes(:) !! trimmed ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function linprog_message_codes
    pure recursive function milp_returned(value) result(completed)
        !! Returned numerical failures are transferable diagnostics.
        type(milp_result), intent(in) :: value !! native result, independent of convergence
        logical :: completed
        completed=.true.
    end function milp_returned
    pure recursive function milp_message_codes(value) result(codes)
        type(milp_result), intent(in) :: value !! native result whose message is copied
        integer, allocatable :: codes(:) !! trimmed ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function milp_message_codes
end module scifort_linear_optimization_support
