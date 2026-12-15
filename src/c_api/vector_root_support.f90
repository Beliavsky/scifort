! SPDX-License-Identifier: MIT
! Value-transfer helpers; numerical algorithms remain in scifort_optimize_root.
module scifort_vector_root_support
    use scifort_optimize_root, only : vector_root_result
    implicit none
    private
    public :: root_result_returned, root_message_codes, root_method_codes
contains
    pure recursive function root_result_returned(value) result(completed)
        !! A returned record is transferable independently of numerical convergence.
        !! Callback transport failure is checked by the forwarding bridge first.
        type(vector_root_result), intent(in) :: value !! returned diagnostics; no success test
        logical :: completed
        completed=.true.
    end function root_result_returned

    pure recursive function root_message_codes(value) result(codes)
        !! Return trimmed diagnostic text as ASCII codes, without compiler character data.
        type(vector_root_result), intent(in) :: value !! native result whose message is copied
        integer, allocatable :: codes(:) !! allocated trimmed message; empty text gives length zero
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function root_message_codes

    pure recursive function root_method_codes(value) result(codes)
        !! Return the actual native method name as ASCII codes.
        type(vector_root_result), intent(in) :: value !! native result whose method name is copied
        integer, allocatable :: codes(:) !! allocated trimmed name; empty text gives length zero
        integer :: i
        codes=[(iachar(value%method(i:i)),i=1,len_trim(value%method))]
    end function root_method_codes
end module scifort_vector_root_support
