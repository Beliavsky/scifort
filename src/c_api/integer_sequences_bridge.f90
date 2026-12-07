! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_integer_sequences_bridge
    !! Checked transport for existing numerical routines.
    use scifort_kinds, only : dp
    use scifort_integer_sequences, only : native_bernoulli => bernoulli
    use scifort_integer_sequences, only : native_euler => euler
    use scifort_integer_sequences, only : native_stirling2 => stirling2
    implicit none
    private
    public :: values_bernoulli
    public :: values_euler
    public :: values_stirling2
    public :: values_stirling2_array
contains

    pure subroutine values_bernoulli(n, values, status)
        !! Successful result count = n+1; the first C/Python element represents native index zero.
        !! @dimension count = size(values)
        !! @require count >= 1
        integer, intent(in) :: n !! highest number index or set size; ABI magnitude <= 32766
        real(dp), allocatable, intent(out) :: values(:) !! shape (count); number sequence for indices 0 through n
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        call native_bernoulli(n, values, status)
    end subroutine values_bernoulli

    pure subroutine values_euler(n, values, status)
        !! Successful result count = n+1; the first C/Python element represents native index zero.
        !! @dimension count = size(values)
        !! @require count >= 1
        integer, intent(in) :: n !! highest number index or set size; ABI magnitude <= 32766
        real(dp), allocatable, intent(out) :: values(:) !! shape (count); number sequence for indices 0 through n
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (n < 0 .or. n > 32766) return
        call native_euler(n, values, status)
    end subroutine values_euler

    pure subroutine values_stirling2(n, k, value, status)
        !! Native invalid combinatorial indices return zero with valid transport status.
        integer, intent(in) :: n !! highest number index or set size; ABI magnitude <= 32766
        integer, intent(in) :: k !! number of nonempty subsets; ABI magnitude <= 32766
        real(dp), intent(out) :: value !! binary64 Stirling number of the second kind
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error

        status = 1
        if (n < -32766 .or. n > 32766) return
        if (k < -32766 .or. k > 32766) return
        value = native_stirling2(n, k)
        status = 0
    end subroutine values_stirling2

    pure subroutine values_stirling2_array(n, k, value, status)
        !! Native invalid combinatorial indices return zero with valid transport status.
        !! @dimension count = size(n)
        !! @require count >= 0
        integer, intent(in) :: n(:) !! shape (count); highest number index or set size; ABI magnitude <= 32766
        integer, intent(in) :: k(:) !! shape (count); number of nonempty subsets; ABI magnitude <= 32766
        real(dp), intent(out) :: value(:) !! shape (count); binary64 Stirling number of the second kind
        integer, intent(out) :: status !! 0 valid call; 1 invalid request; 2 numerical failure; 3 allocation shape error
        integer :: i

        status = 1
        if (size(k) /= size(n) .or. size(value) /= size(n)) return
        if (any(n < -32766) .or. any(n > 32766)) return
        if (any(k < -32766) .or. any(k > 32766)) return
        do i = 1, size(n)
            value(i) = native_stirling2(n(i), k(i))
        end do
        status = 0
    end subroutine values_stirling2_array

end module scifort_integer_sequences_bridge
