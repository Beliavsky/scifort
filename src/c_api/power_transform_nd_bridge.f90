! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_power_transform_nd_bridge
    !! Flat-buffer shape adapters; native scalar likelihood kernels remain authoritative.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_power_transform_bridge, only : power_boxcox_llf, power_yeojohnson_llf
    implicit none
    private
    public :: power_boxcox_llf_reduce, power_yeojohnson_llf_reduce
contains
    subroutine power_boxcox_llf_reduce(flat, dims, lmbda, axis, keepdims, nan_policy, &
            values, out_shape, rank_out, status)
        !! Reduce a rank-1 through rank-15 sample stored in column-major flat order.
        !! @dimension n = size(flat)
        !! @require n >= 0
        !! @dimension r = size(dims)
        !! @require r >= 0
        !! @dimension k = size(values)
        !! @require k >= 0
        !! Require 1<=r<=15, nonnegative dims and product(dims)=n without integer overflow.
        !! Output capacity k must equal the retained product (one for a scalar result).
        !! out_shape has shape (r); entries after rank_out are zero on success.
        real(dp), intent(in) :: flat(:) !! shape (n); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (r); original array extents, each nonnegative
        real(dp), intent(in) :: lmbda !! transform power; native numerical conventions apply
        integer, intent(in) :: axis !! 0 reduces all elements; otherwise one-based dimension in [1,r]
        integer, intent(in) :: keepdims !! 0 drops reduced dimensions; 1 retains singleton dimensions
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); reduced values in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (r); leading rank_out result extents, then zeros
        integer, intent(out) :: rank_out !! result rank in [0,r]; zero denotes one scalar value
        integer, intent(out) :: status !! 0 success; 1 invalid shape/capacity; 2 invalid option or NaNs

        call reduce_flat(flat, dims, lmbda, axis, keepdims, nan_policy, values, &
            out_shape, rank_out, status, .false.)
    end subroutine power_boxcox_llf_reduce

    subroutine power_yeojohnson_llf_reduce(flat, dims, lmbda, axis, keepdims, nan_policy, &
            values, out_shape, rank_out, status)
        !! Reduce a rank-1 through rank-15 sample stored in column-major flat order.
        !! @dimension n = size(flat)
        !! @require n >= 0
        !! @dimension r = size(dims)
        !! @require r >= 0
        !! @dimension k = size(values)
        !! @require k >= 0
        !! Require 1<=r<=15, nonnegative dims and product(dims)=n without integer overflow.
        !! Output capacity k must equal the retained product (one for a scalar result).
        !! out_shape has shape (r); entries after rank_out are zero on success.
        real(dp), intent(in) :: flat(:) !! shape (n); observations in Fortran element order
        integer, intent(in) :: dims(:) !! shape (r); original array extents, each nonnegative
        real(dp), intent(in) :: lmbda !! transform power; native numerical conventions apply
        integer, intent(in) :: axis !! 0 reduces all elements; otherwise one-based dimension in [1,r]
        integer, intent(in) :: keepdims !! 0 drops reduced dimensions; 1 retains singleton dimensions
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); reduced values in Fortran element order
        integer, intent(out) :: out_shape(:) !! shape (r); leading rank_out result extents, then zeros
        integer, intent(out) :: rank_out !! result rank in [0,r]; zero denotes one scalar value
        integer, intent(out) :: status !! 0 success; 1 invalid shape/capacity; 2 invalid option or NaNs

        call reduce_flat(flat, dims, lmbda, axis, keepdims, nan_policy, values, &
            out_shape, rank_out, status, .true.)
    end subroutine power_yeojohnson_llf_reduce

    subroutine reduce_flat(flat, dims, lmbda, axis, keepdims, nan_policy, &
            values, out_shape, rank_out, status, is_yj)
        !! Select native likelihood slices using the original column-major index convention.
        !! n=size(flat)>=0, r=size(dims) in [1,15], k=size(values)>=0.
        !! out_shape needs r entries; k is the exact retained product or one for all elements.
        !! Empty reduction slices yield NaN; empty retained extents yield no values.
        real(dp), intent(in) :: flat(:) !! shape (n); packed observations; product(dims)=n
        integer, intent(in) :: dims(:) !! shape (r); nonnegative input extents
        real(dp), intent(in) :: lmbda !! shared transform power
        integer, intent(in) :: axis !! 0 for all elements, otherwise in [1,r]
        integer, intent(in) :: keepdims !! 0 drops dimensions, 1 keeps them with extent one
        integer, intent(in) :: nan_policy !! 0 propagate, 1 omit, 2 reject NaNs
        real(dp), intent(out) :: values(:) !! shape (k); exact-sized output buffer
        integer, intent(out) :: out_shape(:) !! shape (r); result extents followed by zeros
        integer, intent(out) :: rank_out !! number of meaningful output extents
        integer, intent(out) :: status !! 0 success; 1 invalid shape/capacity; 2 invalid option or NaNs
        logical, intent(in) :: is_yj !! select Yeo-Johnson; otherwise use Box-Cox
        integer :: n_total, n_out, r_out, rank_in, n_reduce
        integer :: shape_work(15), strides(15), retained(15)
        integer :: d, i, j, linear, base_index, coordinate, retained_rank
        logical :: ok
        real(dp), allocatable :: slice(:)
        real(dp) :: value

        status = 1
        rank_in = size(dims)
        if (rank_in < 1 .or. rank_in > 15) return
        if (size(out_shape) /= rank_in) return
        call extent_product(dims, n_total, ok)
        if (.not. ok) return
        if (n_total /= size(flat)) return
        status = 2
        if (axis < 0 .or. axis > rank_in) return
        if (keepdims /= 0 .and. keepdims /= 1) return
        if (nan_policy < 0 .or. nan_policy > 2) return

        ! Construct only validated extents; do not form overflowing products or strides.
        shape_work = 0
        retained_rank = 0
        if (axis == 0) then
            r_out = 0
            if (keepdims == 1) then
                r_out = rank_in
                shape_work(:r_out) = 1
            end if
            n_out = 1
        else
            do d = 1, rank_in
                if (d == axis) cycle
                retained_rank = retained_rank + 1
                retained(retained_rank) = dims(d)
            end do
            call extent_product(retained(:retained_rank), n_out, ok)
            status = 1
            if (.not. ok) return
            if (keepdims == 1) then
                r_out = rank_in
                shape_work(:r_out) = dims
                shape_work(axis) = 1
            else
                r_out = retained_rank
                shape_work(:r_out) = retained(:r_out)
            end if
        end if
        status = 1
        if (size(values) /= n_out) return
        status = 2
        if (nan_policy == 2 .and. any(ieee_is_nan(flat))) return

        out_shape = shape_work(:rank_in)
        rank_out = r_out
        status = 0
        if (n_out == 0) return
        if (axis == 0 .or. n_total == 0) then
            ! All-elements and zero-length slices can call one native scalar kernel.
            call likelihood_slice(flat, lmbda, nan_policy, value, status, is_yj)
            values = value
            return
        end if
        strides(1) = 1
        do d = 2, rank_in
            strides(d) = strides(d-1) * dims(d-1)
        end do
        n_reduce = dims(axis)
        allocate(slice(n_reduce))
        do i = 0, n_out-1
            linear = i
            base_index = 1
            do d = 1, rank_in
                if (d == axis) cycle
                coordinate = mod(linear, dims(d))
                linear = linear / dims(d)
                base_index = base_index + coordinate * strides(d)
            end do
            do j = 0, n_reduce-1
                slice(j+1) = flat(base_index + j * strides(axis))
            end do
            call likelihood_slice(slice, lmbda, nan_policy, values(i+1), status, is_yj)
            if (status /= 0) return
        end do
    end subroutine reduce_flat

    subroutine likelihood_slice(x, lmbda, nan_policy, value, status, is_yj)
        !! Forward one arbitrary-length sample to the existing status-safe scalar adapter.
        !! n=size(x)>=0; empty samples yield NaN. Callers have validated the NaN policy.
        real(dp), intent(in) :: x(:) !! shape (n); observations in one slice
        real(dp), intent(in) :: lmbda !! transform power
        integer, intent(in) :: nan_policy !! validated ID in [0,2]
        real(dp), intent(out) :: value !! native scalar likelihood, including NaN/infinity
        integer, intent(out) :: status !! scalar adapter status
        logical, intent(in) :: is_yj !! select Yeo-Johnson instead of Box-Cox

        if (is_yj) then
            call power_yeojohnson_llf(x, lmbda, nan_policy, value, status)
        else
            call power_boxcox_llf(x, lmbda, nan_policy, value, status)
        end if
    end subroutine likelihood_slice

    pure subroutine extent_product(extents, count, ok)
        !! Multiply d=size(extents) in [0,15] nonnegative extents with overflow checks.
        !! An empty extent vector denotes a scalar (count=1); any zero gives count=0.
        integer, intent(in) :: extents(:) !! shape (d); nonnegative dimension candidates
        integer, intent(out) :: count !! product when ok is true; undefined otherwise
        logical, intent(out) :: ok !! false for negative extents or integer overflow
        integer :: j

        ok = .false.
        if (any(extents < 0)) return
        count = 0
        if (any(extents == 0)) then
            ok = .true.
            return
        end if
        count = 1
        do j = 1, size(extents)
            if (extents(j) > huge(count) / count) return
            count = count * extents(j)
        end do
        ok = .true.
    end subroutine extent_product
end module scifort_power_transform_nd_bridge
