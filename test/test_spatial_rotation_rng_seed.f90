! SPDX-License-Identifier: MIT
program test_spatial_rotation_rng_seed
    use, intrinsic :: iso_fortran_env, only: int64
    use scifort_spatial_rotation_stack, only: rotation_rng_type, rotation_rng
    implicit none
    integer(int64), parameter :: smallest = -huge(0_int64)-1_int64
    integer(int64), parameter :: seeds(9) = [smallest, smallest+1_int64, &
        smallest+2_int64, -1_int64, 0_int64, 1_int64, 9007199254740993_int64, &
        huge(0_int64)-1_int64, huge(0_int64)]
    integer(int64), parameter :: residues(9) = [2147483638_int64, 2147483639_int64, &
        2147483640_int64, 2147483645_int64, 0_int64, 1_int64, 8388609_int64, &
        6_int64, 7_int64]
    type(rotation_rng_type) :: actual, expected
    integer :: i, j
    do i=1,size(seeds)
        actual=rotation_rng(seeds(i))
        expected=rotation_rng(residues(i))
        if (.not.actual%valid()) error stop 'invalid extreme seed state'
        do j=1,8
            if (actual%uniform()/=expected%uniform()) error stop 'seed residue stream mismatch'
        end do
    end do
    print *, 'test_spatial_rotation_rng_seed: PASS'
end program test_spatial_rotation_rng_seed
