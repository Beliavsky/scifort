! SPDX-License-Identifier: MIT
module scifort_structured_matrix_bridge
    use scifort_linalg_convolution_matrix, only: convolution_matrix_rows
    implicit none
    private
    public :: convolution_rows
contains
    subroutine convolution_rows(m,n,mode,rows,status)
        !! Read native convolution output geometry without duplicating its arithmetic.
        integer, intent(in) :: m !! positive kernel length
        integer, intent(in) :: n !! positive multiplier length
        character(*), intent(in) :: mode !! full, same or valid convolution
        integer, intent(out) :: rows !! native output row count; zero on error
        integer, intent(out) :: status !! native geometry status
        rows=convolution_matrix_rows(m,n,mode,status)
    end subroutine
end module scifort_structured_matrix_bridge
