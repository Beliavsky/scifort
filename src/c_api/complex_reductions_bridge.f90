! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_reductions_bridge
    use scifort_kinds, only : dp
    use scifort_special_reductions_low, only : native_lse=>logsumexp, &
        native_signed=>logsumexp_signed, &
        native_keep=>logsumexp_keepdims, native_signed_keep=>logsumexp_signed_keepdims, &
        native_softmax=>softmax, native_log_softmax=>log_softmax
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

end module scifort_complex_reductions_bridge
