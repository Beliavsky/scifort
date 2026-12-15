! SPDX-License-Identifier: MIT
! Result transfer only; numerical implementations remain native.
module scifort_least_squares_support
    use scifort_optimize_least_squares, only : &
        least_squares_result, leastsq_result, curve_fit_result
    implicit none
    private
    public :: least_squares_returned, least_squares_message_codes
    public :: leastsq_returned, leastsq_message_codes
    public :: curve_fit_returned, curve_fit_message_codes
    public :: least_squares_method_codes
contains
    pure recursive function least_squares_returned(value) result(completed)
        !! Numerical nonconvergence still returns transferable diagnostics.
        type(least_squares_result), intent(in) :: value !! native diagnostics; no success test
        logical :: completed
        completed=.true.
    end function least_squares_returned
    pure recursive function least_squares_message_codes(value) result(codes)
        !! Copy trimmed text without exposing compiler character data.
        type(least_squares_result), intent(in) :: value !! result whose text is copied
        integer, allocatable :: codes(:) !! allocated ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function least_squares_message_codes
    pure recursive function least_squares_method_codes(value) result(codes)
        !! Copy trimmed text without exposing compiler character data.
        type(least_squares_result), intent(in) :: value !! result whose text is copied
        integer, allocatable :: codes(:) !! allocated ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%method(i:i)),i=1,len_trim(value%method))]
    end function least_squares_method_codes
    pure recursive function leastsq_returned(value) result(completed)
        !! Numerical nonconvergence still returns transferable diagnostics.
        type(leastsq_result), intent(in) :: value !! native diagnostics; no success test
        logical :: completed
        completed=.true.
    end function leastsq_returned
    pure recursive function leastsq_message_codes(value) result(codes)
        !! Copy trimmed text without exposing compiler character data.
        type(leastsq_result), intent(in) :: value !! result whose text is copied
        integer, allocatable :: codes(:) !! allocated ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function leastsq_message_codes
    pure recursive function curve_fit_returned(value) result(completed)
        !! Numerical nonconvergence still returns transferable diagnostics.
        type(curve_fit_result), intent(in) :: value !! native diagnostics; no success test
        logical :: completed
        completed=.true.
    end function curve_fit_returned
    pure recursive function curve_fit_message_codes(value) result(codes)
        !! Copy trimmed text without exposing compiler character data.
        type(curve_fit_result), intent(in) :: value !! result whose text is copied
        integer, allocatable :: codes(:) !! allocated ASCII codes; empty text has zero length
        integer :: i
        codes=[(iachar(value%message(i:i)),i=1,len_trim(value%message))]
    end function curve_fit_message_codes
end module scifort_least_squares_support
