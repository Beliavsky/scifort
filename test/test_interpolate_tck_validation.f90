! SPDX-License-Identifier: MIT
program test_interpolate_tck_validation
    use scifort_kinds, only: dp
    use scifort_interpolate_fitpack_compat, only: fitpack_tck_type
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    type(fitpack_tck_type) :: tuple

    if (tuple%valid()) error stop 1
    tuple%t = [real(dp) ::]
    tuple%c = [real(dp) ::]
    tuple%k = huge(0)
    if (tuple%valid()) error stop 2
    tuple%t = [0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp]
    tuple%c = [0.0_dp, 1.0_dp]
    if (tuple%valid()) error stop 3
    tuple%k = huge(0)-1
    if (tuple%valid()) error stop 4
    tuple%k = 1
    if (.not.tuple%valid()) error stop 5
    if (tuple%ncoeff()/=2) error stop 6
    ! Unused padded coefficients do not affect the native validity contract.
    tuple%c = [0.0_dp, 1.0_dp, ieee_value(0.0_dp, ieee_quiet_nan)]
    if (.not.tuple%valid()) error stop 7
    tuple%t = [0.0_dp, 1.0_dp]
    tuple%c = [2.0_dp]
    tuple%k = 0
    if (.not.tuple%valid()) error stop 8
    tuple%t = [spread(0.0_dp, 1, 7), spread(1.0_dp, 1, 7)]
    tuple%c = spread(2.0_dp, 1, 7)
    tuple%k = 6
    if (.not.tuple%valid()) error stop 9
    tuple%k = -1
    if (tuple%valid()) error stop 10
    print '(a)', 'test_interpolate_tck_validation: PASS'
end program test_interpolate_tck_validation
