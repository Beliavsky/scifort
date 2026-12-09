! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_reductions_bridge
    use scifort_kinds, only : dp
    use scifort_special_reductions_low, only : native_lse=>logsumexp, &
        native_signed=>logsumexp_signed, native_softmax=>softmax, native_log_softmax=>log_softmax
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

end module scifort_complex_reductions_bridge
