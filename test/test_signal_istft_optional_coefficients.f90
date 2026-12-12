! SPDX-License-Identifier: MIT
! Native omission/presence around allocated window results, including -ftrapv builds.
program test_signal_istft_optional_coefficients
    use scifort_kinds, only : dp
    use scifort_signal_spectral, only : stft, stft_result
    use scifort_signal_istft, only : istft, check_cola, check_nola
    implicit none
    real(dp) :: x(16), empty(0)
    real(dp), allocatable :: a(:), b(:)
    type(stft_result) :: transform
    logical :: valid
    integer :: i, status

    x = [(sin(0.3_dp*real(i,dp)), i=1,16)]
    transform = stft(x, nperseg=8, noverlap=4)
    if (transform%status /= 0) error stop 1
    call istft(transform%values, a, status)
    if (status /= 0) error stop 2
    call istft(transform%values, b, status, window='general_cosine', &
        window_coefficients=[0.5_dp,0.5_dp])
    if (status /= 0) error stop 3
    if (size(a) /= size(x) .or. size(b) /= size(x)) error stop 4
    if (maxval(abs(a-x)) > 3.0e-13_dp) error stop 5
    if (maxval(abs(b-x)) > 3.0e-13_dp) error stop 6
    valid = check_cola('hann', 8, 4, status=status)
    if (status /= 0 .or. .not. valid) error stop 7
    valid = check_nola('hann', 8, 4, status=status)
    if (status /= 0 .or. .not. valid) error stop 8
    valid = check_cola('general_cosine', 8, 4, status=status, &
        window_coefficients=[0.5_dp,0.5_dp])
    if (status /= 0 .or. .not. valid) error stop 9
    valid = check_nola('general_cosine', 8, 4, status=status, window_coefficients=empty)
    if (status /= 0 .or. valid) error stop 10
    valid = check_nola('general_cosine', 8, 4, status=status)
    if (status == 0) error stop 11
    print *, 'test_signal_istft_optional_coefficients: PASS'
end program test_signal_istft_optional_coefficients
