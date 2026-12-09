! SPDX-License-Identifier: MIT
program test_descriptive_mean_optional_weights
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_descriptive_lowrank, only : gmean, hmean, pmean, &
        gmean_keepdims, hmean_keepdims, pmean_keepdims
    implicit none
    real(dp) :: x(3,4), weights(3,1), vector_weights(4), nan, empty(0,3)
    real(dp), allocatable :: kept(:, :), expected(:)
    integer :: axis, i

    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    x = reshape([(real(i,dp),i=1,12)],[3,4])
    weights(:,1) = [1.0_dp,2.0_dp,4.0_dp]
    vector_weights = [1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    do axis=1,2
        kept = gmean_keepdims(x,axis=axis)
        expected = gmean(x,axis=axis)
        call check(kept,expected,axis)
        kept = hmean_keepdims(x,axis=axis)
        expected = hmean(x,axis=axis)
        call check(kept,expected,axis)
        kept = pmean_keepdims(x,2.0_dp,axis=axis)
        expected = pmean(x,2.0_dp,axis=axis)
        call check(kept,expected,axis)
        kept = gmean_keepdims(x,axis=axis,weights=vector_weights)
        expected = gmean(x,axis=axis,weights=vector_weights)
        call check(kept,expected,axis)
        kept = hmean_keepdims(x,axis=axis,weights=vector_weights)
        expected = hmean(x,axis=axis,weights=vector_weights)
        call check(kept,expected,axis)
        kept = pmean_keepdims(x,2.0_dp,axis=axis,weights=vector_weights)
        expected = pmean(x,2.0_dp,axis=axis,weights=vector_weights)
        call check(kept,expected,axis)
    end do
    x(2,1) = nan
    x(1,3) = nan
    weights(2,1) = nan
    do axis=1,2
        kept = gmean_keepdims(x,axis=axis,nan_policy='omit')
        expected = gmean(x,axis=axis,nan_policy='omit')
        call check(kept,expected,axis)
        kept = hmean_keepdims(x,axis=axis,nan_policy='omit')
        expected = hmean(x,axis=axis,nan_policy='omit')
        call check(kept,expected,axis)
        kept = pmean_keepdims(x,2.0_dp,axis=axis,nan_policy='omit')
        expected = pmean(x,2.0_dp,axis=axis,nan_policy='omit')
        call check(kept,expected,axis)
        kept = gmean_keepdims(x,axis=axis,weights=vector_weights,nan_policy='omit')
        expected = gmean(x,axis=axis,weights=vector_weights,nan_policy='omit')
        call check(kept,expected,axis)
        kept = hmean_keepdims(x,axis=axis,weights=vector_weights,nan_policy='omit')
        expected = hmean(x,axis=axis,weights=vector_weights,nan_policy='omit')
        call check(kept,expected,axis)
        kept = pmean_keepdims(x,2.0_dp,axis=axis,weights=vector_weights,nan_policy='omit')
        expected = pmean(x,2.0_dp,axis=axis,weights=vector_weights,nan_policy='omit')
        call check(kept,expected,axis)
        kept = gmean_keepdims(x,axis=axis,weights=weights,nan_policy='omit')
        expected = gmean(x,axis=axis,weights=weights,nan_policy='omit')
        call check(kept,expected,axis)
        kept = hmean_keepdims(x,axis=axis,weights=weights,nan_policy='omit')
        expected = hmean(x,axis=axis,weights=weights,nan_policy='omit')
        call check(kept,expected,axis)
        kept = pmean_keepdims(x,2.0_dp,axis=axis,weights=weights,nan_policy='omit')
        expected = pmean(x,2.0_dp,axis=axis,weights=weights,nan_policy='omit')
        call check(kept,expected,axis)
        kept = gmean_keepdims(x,axis=axis,nan_policy='propagate')
        expected = gmean(x,axis=axis,nan_policy='propagate')
        call check(kept,expected,axis)
        kept = hmean_keepdims(x,axis=axis,nan_policy='propagate')
        expected = hmean(x,axis=axis,nan_policy='propagate')
        call check(kept,expected,axis)
        kept = pmean_keepdims(x,2.0_dp,axis=axis,nan_policy='propagate')
        expected = pmean(x,2.0_dp,axis=axis,nan_policy='propagate')
        call check(kept,expected,axis)
    end do
    kept = gmean_keepdims(x,nan_policy='omit')
    expected = gmean(x,nan_policy='omit')
    call check(kept,expected,1)
    kept = gmean_keepdims(empty,axis=1,nan_policy='omit')
    expected = gmean(empty,axis=1,nan_policy='omit')
    call check(kept,expected,1)
    kept = hmean_keepdims(empty,axis=2,nan_policy='omit')
    expected = hmean(empty,axis=2,nan_policy='omit')
    call check(kept,expected,2)
    kept = pmean_keepdims(x,2.0_dp,axis=3,nan_policy='omit')
    if (any(shape(kept)/=[0,0])) error stop 'invalid kept axis'
    print '(a)', 'test_descriptive_mean_optional_weights: PASS'
contains
    subroutine check(actual,reference,axis)
        !! m=size(reference), r=size(actual,1), c=size(actual,2).
        !! actual is (1,m) for axis=1 or (m,1) for axis=2.
        real(dp), intent(in) :: actual(:, :) !! shape (r,c); kept matrix result
        real(dp), intent(in) :: reference(:) !! shape (m); ordinary native reduction
        integer, intent(in) :: axis !! reduced Fortran axis, 1 or 2
        real(dp), allocatable :: flat(:)
        integer :: j
        if (axis==1) then
            if (any(shape(actual)/=[1,size(reference)])) error stop 'kept shape'
        else
            if (any(shape(actual)/=[size(reference),1])) error stop 'kept shape'
        end if
        flat = reshape(actual,[size(actual)])
        do j=1,size(reference)
            if (ieee_is_nan(reference(j))) then
                if (.not. ieee_is_nan(flat(j))) error stop 'expected NaN'
            else
                if (flat(j)/=reference(j)) error stop 'native kept agreement'
            end if
        end do
    end subroutine check
end program test_descriptive_mean_optional_weights
