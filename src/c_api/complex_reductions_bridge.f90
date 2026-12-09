! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_reductions_bridge
    use scifort_kinds, only : dp
    use scifort_special_reductions_low, only : native_lse=>logsumexp, &
        native_signed=>logsumexp_signed, &
        native_keep=>logsumexp_keepdims, native_signed_keep=>logsumexp_signed_keepdims, &
        native_softmax=>softmax, native_log_softmax=>log_softmax
    use scifort_special_reductions_high_rank, only : high_keep=>logsumexp_keepdims, &
        high_signed_keep=>logsumexp_signed_keepdims, high_softmax=>softmax, &
        high_log_softmax=>log_softmax
    use scifort_special_reductions_high_rank_weighted_6_10, only : &
        weighted_keep=>logsumexp_keepdims, weighted_signed_keep=>logsumexp_signed_keepdims
    use scifort_special_reductions_high_rank_weighted_11_15, only : &
        weighted_upper_keep=>logsumexp_keepdims, &
        weighted_upper_signed_keep=>logsumexp_signed_keepdims
    implicit none
    private
    public :: values_logsumexp_1d
    public :: values_logsumexp_2d_all
    public :: values_logsumexp_2d_columns
    public :: values_logsumexp_2d_rows
    public :: values_logsumexp_signed_1d
    public :: values_logsumexp_signed_2d_all
    public :: values_logsumexp_signed_2d_columns
    public :: values_logsumexp_signed_2d_rows
    public :: values_softmax_1d
    public :: values_softmax_2d
    public :: values_log_softmax_1d
    public :: values_log_softmax_2d
    public :: values_logsumexp_keepdims_2d
    public :: values_logsumexp_signed_keepdims_2d
    public :: values_softmax_axes_2d
    public :: values_log_softmax_axes_2d
    public :: values_logsumexp_keepdims_3d
    public :: values_logsumexp_signed_keepdims_3d
    public :: values_softmax_axes_3d
    public :: values_log_softmax_axes_3d
    public :: values_logsumexp_keepdims_4d
    public :: values_logsumexp_signed_keepdims_4d
    public :: values_softmax_axes_4d
    public :: values_log_softmax_axes_4d
    public :: values_logsumexp_keepdims_5d
    public :: values_logsumexp_signed_keepdims_5d
    public :: values_softmax_axes_5d
    public :: values_log_softmax_axes_5d
    public :: values_logsumexp_keepdims_6d
    public :: values_logsumexp_signed_keepdims_6d
    public :: values_softmax_axes_6d
    public :: values_log_softmax_axes_6d
    public :: values_logsumexp_keepdims_7d
    public :: values_logsumexp_signed_keepdims_7d
    public :: values_softmax_axes_7d
    public :: values_log_softmax_axes_7d
    public :: values_logsumexp_keepdims_8d
    public :: values_logsumexp_signed_keepdims_8d
    public :: values_softmax_axes_8d
    public :: values_log_softmax_axes_8d
    public :: values_logsumexp_keepdims_9d
    public :: values_logsumexp_signed_keepdims_9d
    public :: values_softmax_axes_9d
    public :: values_log_softmax_axes_9d
    public :: values_logsumexp_keepdims_10d
    public :: values_logsumexp_signed_keepdims_10d
    public :: values_softmax_axes_10d
    public :: values_log_softmax_axes_10d
    public :: values_logsumexp_keepdims_11d
    public :: values_logsumexp_signed_keepdims_11d
    public :: values_softmax_axes_11d
    public :: values_log_softmax_axes_11d
    public :: values_logsumexp_keepdims_12d
    public :: values_logsumexp_signed_keepdims_12d
    public :: values_softmax_axes_12d
    public :: values_log_softmax_axes_12d
    public :: values_logsumexp_keepdims_13d
    public :: values_logsumexp_signed_keepdims_13d
    public :: values_softmax_axes_13d
    public :: values_log_softmax_axes_13d
    public :: values_logsumexp_keepdims_14d
    public :: values_logsumexp_signed_keepdims_14d
    public :: values_softmax_axes_14d
    public :: values_log_softmax_axes_14d
    public :: values_logsumexp_keepdims_15d
    public :: values_logsumexp_signed_keepdims_15d
    public :: values_softmax_axes_15d
    public :: values_log_softmax_axes_15d
contains

    pure subroutine values_logsumexp_1d(x, b, has_b, value, status)
        !! Evaluate native logsumexp_1d; empty extents are permitted.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension one = size(value)
        !! @require one >= 1
        !! Success allocates exactly one result entry.
        complex(dp), intent(in) :: x(:) !! shape (n); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:) !! shape (n); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        complex(dp), allocatable, intent(out) :: value(:) !! shape (one); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        allocate(value(1))
        if (has_b == 1) then
            value(1) = native_lse(x, b=b)
        else
            value(1) = native_lse(x)
        end if
        status = 0
    end subroutine values_logsumexp_1d

    pure subroutine values_logsumexp_2d_all(x, b, has_b, value, status)
        !! Evaluate native logsumexp_2d_all; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        !! @dimension one = size(value)
        !! @require one >= 1
        !! Success allocates exactly one result entry.
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        complex(dp), allocatable, intent(out) :: value(:) !! shape (one); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        allocate(value(1))
        if (has_b == 1) then
            value(1) = native_lse(x, b=b)
        else
            value(1) = native_lse(x)
        end if
        status = 0
    end subroutine values_logsumexp_2d_all

    pure subroutine values_logsumexp_2d_columns(x, b, has_b, value, status)
        !! Evaluate native logsumexp_2d_columns; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        complex(dp), allocatable, intent(out) :: value(:) !! shape (n_cols); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = native_lse(x, dim=1, b=b)
        else
            value = native_lse(x, dim=1)
        end if
        status = 0
    end subroutine values_logsumexp_2d_columns

    pure subroutine values_logsumexp_2d_rows(x, b, has_b, value, status)
        !! Evaluate native logsumexp_2d_rows; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        complex(dp), allocatable, intent(out) :: value(:) !! shape (n_rows); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = native_lse(x, dim=2, b=b)
        else
            value = native_lse(x, dim=2)
        end if
        status = 0
    end subroutine values_logsumexp_2d_rows

    pure subroutine values_logsumexp_signed_1d(x, b, has_b, logabs, sign_value, status)
        !! Evaluate native logsumexp_signed_1d; empty extents are permitted.
        !! @dimension n = size(x)
        !! @require n >= 0
        !! @dimension one = size(logabs)
        !! @require one >= 1
        !! Success allocates exactly one result entry.
        complex(dp), intent(in) :: x(:) !! shape (n); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:) !! shape (n); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        real(dp), allocatable, intent(out) :: logabs(:) !! shape (one); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:) !! shape (one); real sign or complex unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        allocate(logabs(1), sign_value(1))
        if (has_b == 1) then
            call native_signed(x, logabs(1), sign_value(1), b=b)
        else
            call native_signed(x, logabs(1), sign_value(1))
        end if
        status = 0
    end subroutine values_logsumexp_signed_1d

    pure subroutine values_logsumexp_signed_2d_all(x, b, has_b, logabs, sign_value, status)
        !! Evaluate native logsumexp_signed_2d_all; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        !! @dimension one = size(logabs)
        !! @require one >= 1
        !! Success allocates exactly one result entry.
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        real(dp), allocatable, intent(out) :: logabs(:) !! shape (one); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:) !! shape (one); real sign or complex unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        allocate(logabs(1), sign_value(1))
        if (has_b == 1) then
            call native_signed(x, logabs(1), sign_value(1), b=b)
        else
            call native_signed(x, logabs(1), sign_value(1))
        end if
        status = 0
    end subroutine values_logsumexp_signed_2d_all

    pure subroutine values_logsumexp_signed_2d_columns(x, b, has_b, logabs, sign_value, status)
        !! Evaluate native logsumexp_signed_2d_columns; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        real(dp), allocatable, intent(out) :: logabs(:) !! shape (n_cols); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:) !! shape (n_cols); real sign or complex unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call native_signed(x, 1, logabs, sign_value, b=b)
        else
            call native_signed(x, 1, logabs, sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_2d_columns

    pure subroutine values_logsumexp_signed_2d_rows(x, b, has_b, logabs, sign_value, status)
        !! Evaluate native logsumexp_signed_2d_rows; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights with exactly the input shape; ignored when has_b is zero
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        real(dp), allocatable, intent(out) :: logabs(:) !! shape (n_rows); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:) !! shape (n_rows); real sign or complex unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call native_signed(x, 2, logabs, sign_value, b=b)
        else
            call native_signed(x, 2, logabs, sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_2d_rows

    pure subroutine values_softmax_1d(x, value, status)
        !! Evaluate native softmax_1d; empty extents are permitted.
        !! @dimension n = size(x)
        !! @require n >= 0
        complex(dp), intent(in) :: x(:) !! shape (n); logarithmic inputs or values to normalize
        complex(dp), allocatable, intent(out) :: value(:) !! shape (n); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        value = native_softmax(x)
        status = 0
    end subroutine values_softmax_1d

    pure subroutine values_softmax_2d(x, axis, value, status)
        !! Evaluate native softmax_2d; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        integer, intent(in) :: axis !! zero normalizes all entries; one reduces rows; two reduces columns
        complex(dp), allocatable, intent(out) :: value(:,:) !! shape (n_rows,n_cols); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (axis < 0 .or. axis > 2) return
        if (axis == 0) then
            value = native_softmax(x)
        else
            value = native_softmax(x,axis)
        end if
        status = 0
    end subroutine values_softmax_2d

    pure subroutine values_log_softmax_1d(x, value, status)
        !! Evaluate native log_softmax_1d; empty extents are permitted.
        !! @dimension n = size(x)
        !! @require n >= 0
        complex(dp), intent(in) :: x(:) !! shape (n); logarithmic inputs or values to normalize
        complex(dp), allocatable, intent(out) :: value(:) !! shape (n); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        value = native_log_softmax(x)
        status = 0
    end subroutine values_log_softmax_1d

    pure subroutine values_log_softmax_2d(x, axis, value, status)
        !! Evaluate native log_softmax_2d; empty extents are permitted.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs or values to normalize
        integer, intent(in) :: axis !! zero normalizes all entries; one reduces rows; two reduces columns
        complex(dp), allocatable, intent(out) :: value(:,:) !! shape (n_rows,n_cols); native reduction or normalization result
        integer, intent(out) :: status !! 0 valid call; 1 invalid shape/option; 3 unexpected native result shape

        status = 1
        if (axis < 0 .or. axis > 2) return
        if (axis == 0) then
            value = native_log_softmax(x)
        else
            value = native_log_softmax(x,axis)
        end if
        status = 0
    end subroutine values_log_softmax_2d

    pure subroutine values_logsumexp_keepdims_2d(x, b, has_b, dims, value, status)
        !! Retain native reduction behavior; empty input extents are permitted.
        !! Reduced axes have extent one; other extents equal the corresponding x extent.
        !! Invalid calls leave results unallocated; adapters preserve caller buffers.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @dimension n_dims = size(dims)
        !! n_dims <= 2; axes must be unique; these options are checked by the bridge.
        !! @dimension out_rows = size(value,1)
        !! @dimension out_cols = size(value,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        !! @require n_dims >= 0
        !! @require out_rows >= 0
        !! @require out_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from {1,2}; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:) !! shape (out_rows,out_cols); native reduction or normalization result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch

        status = 1
        if (size(dims) > 2) return
        if (any(dims < 1) .or. any(dims > 2)) return
        if (size(dims) == 2) then
            if (dims(1) == dims(2)) return
        end if
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = native_keep(x,dims,b=b)
        else
            value = native_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_2d

    pure subroutine values_logsumexp_signed_keepdims_2d(x, b, has_b, dims, logabs, sign_value, status)
        !! Retain native reduction behavior; empty input extents are permitted.
        !! Reduced axes have extent one; other extents equal the corresponding x extent.
        !! Invalid calls leave results unallocated; adapters preserve caller buffers.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @dimension n_dims = size(dims)
        !! n_dims <= 2; axes must be unique; these options are checked by the bridge.
        !! @dimension out_rows = size(logabs,1)
        !! @dimension out_cols = size(logabs,2)
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        !! @require n_dims >= 0
        !! @require out_rows >= 0
        !! @require out_cols >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs
        complex(dp), intent(in) :: b(:,:) !! shape (n_rows,n_cols); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from {1,2}; empty permitted
        real(dp), allocatable, intent(out) :: logabs(:,:) !! shape (out_rows,out_cols); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:) !! shape (out_rows,out_cols); sign or unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch

        status = 1
        if (size(dims) > 2) return
        if (any(dims < 1) .or. any(dims > 2)) return
        if (size(dims) == 2) then
            if (dims(1) == dims(2)) return
        end if
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call native_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call native_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_2d

    pure subroutine values_softmax_axes_2d(x, dims, value, status)
        !! Normalize selected axes; empty input extents are permitted.
        !! The result retains the input shape, including normalized axes.
        !! Invalid calls leave results unallocated; adapters preserve caller buffers.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @dimension n_dims = size(dims)
        !! n_dims <= 2; axes must be unique; these options are checked by the bridge.
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from {1,2}; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:) !! shape (n_rows,n_cols); native reduction or normalization result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch

        status = 1
        if (size(dims) > 2) return
        if (any(dims < 1) .or. any(dims > 2)) return
        if (size(dims) == 2) then
            if (dims(1) == dims(2)) return
        end if
        value = native_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_2d

    pure subroutine values_log_softmax_axes_2d(x, dims, value, status)
        !! Normalize selected axes in the log domain; empty extents are permitted.
        !! The result retains the input shape, including normalized axes.
        !! Invalid calls leave results unallocated; adapters preserve caller buffers.
        !! @dimension n_rows = size(x,1)
        !! @dimension n_cols = size(x,2)
        !! @dimension n_dims = size(dims)
        !! n_dims <= 2; axes must be unique; these options are checked by the bridge.
        !! @require n_rows >= 0
        !! @require n_cols >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:) !! shape (n_rows,n_cols); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from {1,2}; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:) !! shape (n_rows,n_cols); native reduction or normalization result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch

        status = 1
        if (size(dims) > 2) return
        if (any(dims < 1) .or. any(dims > 2)) return
        if (size(dims) == 2) then
            if (dims(1) == dims(2)) return
        end if
        value = native_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_2d

    pure subroutine values_logsumexp_keepdims_3d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 3; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        complex(dp), intent(in) :: x(:,:,:) !! shape (n1,n2,n3); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:) !! shape (n1,n2,n3); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 3; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:) !! shape (o1,o2,o3); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 3) return
        if (any(dims < 1) .or. any(dims > 3)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = native_keep(x,dims,b=b)
        else
            value = native_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_3d

    pure subroutine values_logsumexp_signed_keepdims_3d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 3; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        complex(dp), intent(in) :: x(:,:,:) !! shape (n1,n2,n3); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:) !! shape (n1,n2,n3); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 3; empty permitted
        real(dp), allocatable, intent(out) :: logabs(:,:,:) !! shape (o1,o2,o3); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:) !! shape (o1,o2,o3); sign or unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 3) return
        if (any(dims < 1) .or. any(dims > 3)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call native_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call native_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_3d

    pure subroutine values_softmax_axes_3d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 3; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:) !! shape (n1,n2,n3); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 3; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:) !! shape (n1,n2,n3); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 3) return
        if (any(dims < 1) .or. any(dims > 3)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_3d

    pure subroutine values_log_softmax_axes_3d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 3; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:) !! shape (n1,n2,n3); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 3; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:) !! shape (n1,n2,n3); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 3) return
        if (any(dims < 1) .or. any(dims > 3)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_3d

    pure subroutine values_logsumexp_keepdims_4d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 4; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        complex(dp), intent(in) :: x(:,:,:,:) !! shape (n1,n2,n3,n4); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:) !! shape (n1,n2,n3,n4); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 4; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:) !! shape (o1,o2,o3,o4); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 4) return
        if (any(dims < 1) .or. any(dims > 4)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = native_keep(x,dims,b=b)
        else
            value = native_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_4d

    pure subroutine values_logsumexp_signed_keepdims_4d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 4; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        complex(dp), intent(in) :: x(:,:,:,:) !! shape (n1,n2,n3,n4); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:) !! shape (n1,n2,n3,n4); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 4; empty permitted
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:) !! shape (o1,o2,o3,o4); log absolute exponential sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:) !! shape (o1,o2,o3,o4); sign or unit phase; zero for zero sum
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 4) return
        if (any(dims < 1) .or. any(dims > 4)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call native_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call native_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_4d

    pure subroutine values_softmax_axes_4d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 4; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:) !! shape (n1,n2,n3,n4); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 4; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:) !! shape (n1,n2,n3,n4); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 4) return
        if (any(dims < 1) .or. any(dims > 4)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_4d

    pure subroutine values_log_softmax_axes_4d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 4; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:) !! shape (n1,n2,n3,n4); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 4; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:) !! shape (n1,n2,n3,n4); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 4) return
        if (any(dims < 1) .or. any(dims > 4)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_4d

    pure subroutine values_logsumexp_keepdims_5d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 5; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 5; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:) !! shape (o1,o2,o3,o4,o5); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 5) return
        if (any(dims < 1) .or. any(dims > 5)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = native_keep(x,dims,b=b)
        else
            value = native_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_5d

    pure subroutine values_logsumexp_signed_keepdims_5d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 5; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 5; empty permitted
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:) !! shape (o1,o2,o3,o4,o5); log absolute exponential sum
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:,:) !! shape (o1,o2,o3,o4,o5); sign or phase
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 5) return
        if (any(dims < 1) .or. any(dims > 5)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call native_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call native_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_5d

    pure subroutine values_softmax_axes_5d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 5; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 5; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 5) return
        if (any(dims < 1) .or. any(dims > 5)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_5d

    pure subroutine values_log_softmax_axes_5d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 5; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 5; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:) !! shape (n1,n2,n3,n4,n5); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 5) return
        if (any(dims < 1) .or. any(dims > 5)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_5d

    pure subroutine values_logsumexp_keepdims_6d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 6; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 6; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        complex(dp), allocatable :: packed_x(:,:), packed_b(:,:), reduced(:)
        integer :: kept_shape(6)

        status = 1
        if (size(dims) > 6) return
        if (any(dims < 1) .or. any(dims > 6)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call pack_weighted_6d(x,b,dims,packed_x,packed_b,kept_shape)
            reduced = native_lse(packed_x,dim=1,b=packed_b)
            value = reshape(reduced,kept_shape)
        else
            value = native_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_6d

    pure subroutine values_logsumexp_signed_keepdims_6d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 6; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 6; empty permitted
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6); log absolute exponential sum
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6); sign or phase
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        complex(dp), allocatable :: packed_x(:,:), packed_b(:,:), reduced(:)
        integer :: kept_shape(6)
        real(dp), allocatable :: log_reduced(:)

        status = 1
        if (size(dims) > 6) return
        if (any(dims < 1) .or. any(dims > 6)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call pack_weighted_6d(x,b,dims,packed_x,packed_b,kept_shape)
            call native_signed(packed_x,1,log_reduced,reduced,b=packed_b)
            logabs = reshape(log_reduced,kept_shape)
            sign_value = reshape(reduced,kept_shape)
        else
            call native_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_6d

    pure subroutine values_softmax_axes_6d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 6; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 6; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 6) return
        if (any(dims < 1) .or. any(dims > 6)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_6d

    pure subroutine values_log_softmax_axes_6d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 6; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 6; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 6) return
        if (any(dims < 1) .or. any(dims > 6)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = native_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_6d

    pure subroutine pack_weighted_6d(x, b, dims, packed_x, packed_b, kept_shape)
        !! Pack selected axes into rows and unselected axes into columns, in Fortran order.
        !! n_i=size(x,i), i=1..6, n_i>=0; shape(b)=shape(x). Empty extents are permitted.
        !! nd=size(dims), 0<=nd<=6; entries are unique axes from 1 through 6.
        !! p is the product of selected input extents; the empty product is one.
        !! q is the product of unselected input extents; the empty product is one.
        !! kept_shape(i)=1 for a selected axis and n_i otherwise; product(kept_shape)=q.
        !! Callers validate axes and weight shapes before entering this private helper.
        complex(dp), intent(in) :: x(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6); weights multiplying exp(x)
        integer, intent(in) :: dims(:) !! shape (nd); axes to pack into matrix rows
        complex(dp), allocatable, intent(out) :: packed_x(:,:) !! shape (p,q); packed logarithmic inputs
        complex(dp), allocatable, intent(out) :: packed_b(:,:) !! shape (p,q); corresponding packed weights
        integer, intent(out) :: kept_shape(6) !! result extents retaining selected axes at one
        complex(dp), allocatable :: flat_x(:), flat_b(:)
        integer :: extents(6), reduced_shape(6)
        integer :: k, axis, quotient, coordinate, row, column, row_stride, column_stride

        extents = shape(x)
        kept_shape = extents
        kept_shape(dims) = 1
        reduced_shape = 1
        reduced_shape(dims) = extents(dims)
        allocate(packed_x(product(reduced_shape),product(kept_shape)))
        allocate(packed_b(product(reduced_shape),product(kept_shape)))
        flat_x = reshape(x,[size(x)])
        flat_b = reshape(b,[size(b)])
        ! The loop is skipped for empty inputs, avoiding division by a zero extent.
        do k=0,size(x)-1
            quotient = k
            row = 1
            column = 1
            row_stride = 1
            column_stride = 1
            do axis=1,6
                coordinate = mod(quotient,extents(axis))
                quotient = quotient/extents(axis)
                if (any(dims == axis)) then
                    row = row+coordinate*row_stride
                    row_stride = row_stride*extents(axis)
                else
                    column = column+coordinate*column_stride
                    column_stride = column_stride*extents(axis)
                end if
            end do
            packed_x(row,column) = flat_x(k+1)
            packed_b(row,column) = flat_b(k+1)
        end do
    end subroutine pack_weighted_6d

    pure subroutine values_logsumexp_keepdims_7d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 7; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 7; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 7) return
        if (any(dims < 1) .or. any(dims > 7)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_7d

    pure subroutine values_logsumexp_signed_keepdims_7d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 7; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 7; empty permitted
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7); log absolute exponential sum
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 7) return
        if (any(dims < 1) .or. any(dims > 7)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_7d

    pure subroutine values_softmax_axes_7d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 7; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 7; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 7) return
        if (any(dims < 1) .or. any(dims > 7)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_7d

    pure subroutine values_log_softmax_axes_7d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 7; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 7; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 7) return
        if (any(dims < 1) .or. any(dims > 7)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_7d

    pure subroutine values_logsumexp_keepdims_8d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 8; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 8; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 8) return
        if (any(dims < 1) .or. any(dims > 8)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_8d

    pure subroutine values_logsumexp_signed_keepdims_8d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 8; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 8; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 8) return
        if (any(dims < 1) .or. any(dims > 8)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_8d

    pure subroutine values_softmax_axes_8d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 8; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 8; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 8) return
        if (any(dims < 1) .or. any(dims > 8)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_8d

    pure subroutine values_log_softmax_axes_8d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 8; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 8; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 8) return
        if (any(dims < 1) .or. any(dims > 8)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_8d

    pure subroutine values_logsumexp_keepdims_9d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 9; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 9; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 9) return
        if (any(dims < 1) .or. any(dims > 9)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_9d

    pure subroutine values_logsumexp_signed_keepdims_9d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 9; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 9; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 9) return
        if (any(dims < 1) .or. any(dims > 9)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_9d

    pure subroutine values_softmax_axes_9d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 9; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 9; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 9) return
        if (any(dims < 1) .or. any(dims > 9)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_9d

    pure subroutine values_log_softmax_axes_9d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 9; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 9; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 9) return
        if (any(dims < 1) .or. any(dims > 9)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_9d

    pure subroutine values_logsumexp_keepdims_10d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 10; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @dimension o10 = size(value,10)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 10; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 10) return
        if (any(dims < 1) .or. any(dims > 10)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_10d

    pure subroutine values_logsumexp_signed_keepdims_10d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 10; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @dimension o10 = size(logabs,10)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); logarithmic inputs
        complex(dp), intent(in) :: b(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 10; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: sign_value(:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 10) return
        if (any(dims < 1) .or. any(dims > 10)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_10d

    pure subroutine values_softmax_axes_10d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 10; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 10; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 10) return
        if (any(dims < 1) .or. any(dims > 10)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_10d

    pure subroutine values_log_softmax_axes_10d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 10; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 10; empty permitted
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10); native result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 10) return
        if (any(dims < 1) .or. any(dims > 10)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_10d

    pure subroutine values_logsumexp_keepdims_11d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 11; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @dimension o10 = size(value,10)
        !! @dimension o11 = size(value,11)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 11; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 11) return
        if (any(dims < 1) .or. any(dims > 11)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_upper_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_11d

    pure subroutine values_logsumexp_signed_keepdims_11d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 11; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @dimension o10 = size(logabs,10)
        !! @dimension o11 = size(logabs,11)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 11; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: logabs(:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: &
            sign_value(:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 11) return
        if (any(dims < 1) .or. any(dims > 11)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_upper_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_11d

    pure subroutine values_softmax_axes_11d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 11; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 11; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 11) return
        if (any(dims < 1) .or. any(dims > 11)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_11d

    pure subroutine values_log_softmax_axes_11d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 11; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 11; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: value(:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 11) return
        if (any(dims < 1) .or. any(dims > 11)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_11d

    pure subroutine values_logsumexp_keepdims_12d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 12; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @dimension o10 = size(value,10)
        !! @dimension o11 = size(value,11)
        !! @dimension o12 = size(value,12)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 12; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 12) return
        if (any(dims < 1) .or. any(dims > 12)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_upper_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_12d

    pure subroutine values_logsumexp_signed_keepdims_12d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 12; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @dimension o10 = size(logabs,10)
        !! @dimension o11 = size(logabs,11)
        !! @dimension o12 = size(logabs,12)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 12; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: &
            logabs(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: &
            sign_value(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 12) return
        if (any(dims < 1) .or. any(dims > 12)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_upper_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_12d

    pure subroutine values_softmax_axes_12d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 12; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 12; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 12) return
        if (any(dims < 1) .or. any(dims > 12)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_12d

    pure subroutine values_log_softmax_axes_12d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 12; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: x(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 12; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 12) return
        if (any(dims < 1) .or. any(dims > 12)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_12d

    pure subroutine values_logsumexp_keepdims_13d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 13; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @dimension o10 = size(value,10)
        !! @dimension o11 = size(value,11)
        !! @dimension o12 = size(value,12)
        !! @dimension o13 = size(value,13)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        !! @require o13 >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 13; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 13) return
        if (any(dims < 1) .or. any(dims > 13)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_upper_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_13d

    pure subroutine values_logsumexp_signed_keepdims_13d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 13; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @dimension o10 = size(logabs,10)
        !! @dimension o11 = size(logabs,11)
        !! @dimension o12 = size(logabs,12)
        !! @dimension o13 = size(logabs,13)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        !! @require o13 >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 13; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: &
            logabs(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: &
            sign_value(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 13) return
        if (any(dims < 1) .or. any(dims > 13)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_upper_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_13d

    pure subroutine values_softmax_axes_13d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 13; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 13; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 13) return
        if (any(dims < 1) .or. any(dims > 13)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_13d

    pure subroutine values_log_softmax_axes_13d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 13; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 13; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 13) return
        if (any(dims < 1) .or. any(dims > 13)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_13d

    pure subroutine values_logsumexp_keepdims_14d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 14; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @dimension o10 = size(value,10)
        !! @dimension o11 = size(value,11)
        !! @dimension o12 = size(value,12)
        !! @dimension o13 = size(value,13)
        !! @dimension o14 = size(value,14)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        !! @require o13 >= 0
        !! @require o14 >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 14; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13,o14); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 14) return
        if (any(dims < 1) .or. any(dims > 14)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_upper_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_14d

    pure subroutine values_logsumexp_signed_keepdims_14d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 14; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @dimension o10 = size(logabs,10)
        !! @dimension o11 = size(logabs,11)
        !! @dimension o12 = size(logabs,12)
        !! @dimension o13 = size(logabs,13)
        !! @dimension o14 = size(logabs,14)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        !! @require o13 >= 0
        !! @require o14 >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); weights; ignored if has_b=0
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 14; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: &
            logabs(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13,o14); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: &
            sign_value(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13,o14); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 14) return
        if (any(dims < 1) .or. any(dims > 14)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_upper_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_14d

    pure subroutine values_softmax_axes_14d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 14; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 14; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 14) return
        if (any(dims < 1) .or. any(dims > 14)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_14d

    pure subroutine values_log_softmax_axes_14d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 14; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 14; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 14) return
        if (any(dims < 1) .or. any(dims > 14)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_14d

    pure subroutine values_logsumexp_keepdims_15d(x, b, has_b, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 15; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n15 = size(x,15)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(value,1)
        !! @dimension o2 = size(value,2)
        !! @dimension o3 = size(value,3)
        !! @dimension o4 = size(value,4)
        !! @dimension o5 = size(value,5)
        !! @dimension o6 = size(value,6)
        !! @dimension o7 = size(value,7)
        !! @dimension o8 = size(value,8)
        !! @dimension o9 = size(value,9)
        !! @dimension o10 = size(value,10)
        !! @dimension o11 = size(value,11)
        !! @dimension o12 = size(value,12)
        !! @dimension o13 = size(value,13)
        !! @dimension o14 = size(value,14)
        !! @dimension o15 = size(value,15)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n15 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        !! @require o13 >= 0
        !! @require o14 >= 0
        !! @require o15 >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); weights; see has_b
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 15; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13,o14,o15); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 15) return
        if (any(dims < 1) .or. any(dims > 15)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            value = weighted_upper_keep(x,dims,b=b)
        else
            value = high_keep(x,dims)
        end if
        status = 0
    end subroutine values_logsumexp_keepdims_15d

    pure subroutine values_logsumexp_signed_keepdims_15d( &
        x, b, has_b, dims, logabs, sign_value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Reduced axes have extent one; unreduced axes retain their input extents.
        !! n_dims <= 15; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n15 = size(x,15)
        !! @dimension n_dims = size(dims)
        !! @dimension o1 = size(logabs,1)
        !! @dimension o2 = size(logabs,2)
        !! @dimension o3 = size(logabs,3)
        !! @dimension o4 = size(logabs,4)
        !! @dimension o5 = size(logabs,5)
        !! @dimension o6 = size(logabs,6)
        !! @dimension o7 = size(logabs,7)
        !! @dimension o8 = size(logabs,8)
        !! @dimension o9 = size(logabs,9)
        !! @dimension o10 = size(logabs,10)
        !! @dimension o11 = size(logabs,11)
        !! @dimension o12 = size(logabs,12)
        !! @dimension o13 = size(logabs,13)
        !! @dimension o14 = size(logabs,14)
        !! @dimension o15 = size(logabs,15)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n15 >= 0
        !! @require n_dims >= 0
        !! @require o1 >= 0
        !! @require o2 >= 0
        !! @require o3 >= 0
        !! @require o4 >= 0
        !! @require o5 >= 0
        !! @require o6 >= 0
        !! @require o7 >= 0
        !! @require o8 >= 0
        !! @require o9 >= 0
        !! @require o10 >= 0
        !! @require o11 >= 0
        !! @require o12 >= 0
        !! @require o13 >= 0
        !! @require o14 >= 0
        !! @require o15 >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); logarithmic inputs
        complex(dp), intent(in) :: &
            b(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); weights; see has_b
        integer, intent(in) :: has_b !! zero omits weights; one applies b
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 15; empty permitted
        !! log absolute exponential sum
        real(dp), allocatable, intent(out) :: &
            logabs(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13,o14,o15); result
        !! sign or unit phase; zero for zero sum
        complex(dp), allocatable, intent(out) :: &
            sign_value(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (o1,o2,o3,o4,o5,o6,o7,o8,o9,o10,o11,o12,o13,o14,o15); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 15) return
        if (any(dims < 1) .or. any(dims > 15)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        if (any(shape(b) /= shape(x))) return
        if (has_b /= 0 .and. has_b /= 1) return
        if (has_b == 1) then
            call weighted_upper_signed_keep(x,dims,logabs,sign_value,b=b)
        else
            call high_signed_keep(x,dims,logabs,sign_value)
        end if
        status = 0
    end subroutine values_logsumexp_signed_keepdims_15d

    pure subroutine values_softmax_axes_15d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 15; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n15 = size(x,15)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n15 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 15; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 15) return
        if (any(dims < 1) .or. any(dims > 15)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_softmax(x,dims)
        status = 0
    end subroutine values_softmax_axes_15d

    pure subroutine values_log_softmax_axes_15d(x, dims, value, status)
        !! Empty input extents are permitted; invalid calls leave outputs unallocated.
        !! Normalized axes retain their input extents.
        !! n_dims <= 15; axes must be unique; these options are checked by the bridge.
        !! @dimension n1 = size(x,1)
        !! @dimension n2 = size(x,2)
        !! @dimension n3 = size(x,3)
        !! @dimension n4 = size(x,4)
        !! @dimension n5 = size(x,5)
        !! @dimension n6 = size(x,6)
        !! @dimension n7 = size(x,7)
        !! @dimension n8 = size(x,8)
        !! @dimension n9 = size(x,9)
        !! @dimension n10 = size(x,10)
        !! @dimension n11 = size(x,11)
        !! @dimension n12 = size(x,12)
        !! @dimension n13 = size(x,13)
        !! @dimension n14 = size(x,14)
        !! @dimension n15 = size(x,15)
        !! @dimension n_dims = size(dims)
        !! @require n1 >= 0
        !! @require n2 >= 0
        !! @require n3 >= 0
        !! @require n4 >= 0
        !! @require n5 >= 0
        !! @require n6 >= 0
        !! @require n7 >= 0
        !! @require n8 >= 0
        !! @require n9 >= 0
        !! @require n10 >= 0
        !! @require n11 >= 0
        !! @require n12 >= 0
        !! @require n13 >= 0
        !! @require n14 >= 0
        !! @require n15 >= 0
        !! @require n_dims >= 0
        complex(dp), intent(in) :: &
            x(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); logarithmic inputs
        integer, intent(in) :: dims(:) !! shape (n_dims); unique axes from 1 through 15; empty permitted
        !! native result
        complex(dp), allocatable, intent(out) :: &
            value(:,:,:,:,:,:,:,:,:,:,:,:,:,:,:) !! shape (n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15); result
        integer, intent(out) :: status !! 0 success; 1 invalid shape/axes; adapter uses 3 for result mismatch
        integer :: i !! position in the reduced-axis list

        status = 1
        if (size(dims) > 15) return
        if (any(dims < 1) .or. any(dims > 15)) return
        do i=1,size(dims)
            if (any(dims(:i-1) == dims(i))) return
        end do
        value = high_log_softmax(x,dims)
        status = 0
    end subroutine values_log_softmax_axes_15d

end module scifort_complex_reductions_bridge
