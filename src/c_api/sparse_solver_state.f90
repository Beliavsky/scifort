! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_sparse_solver_state
    !! Caller-owned persistent bases for the native sparse recycling solvers.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    implicit none
    private
    public :: sparse_recycle_state, valid_recycle_state
    public :: recycle_state_allocated, clear_recycle_state

    type :: sparse_recycle_state
        !! An unallocated basis selects the native solver's initial empty state.
        !! Allocated matrices may have any extents here. Each solver validates
        !! its required row count and clips retained columns on use.
        real(dp), allocatable :: vectors(:, :) !! owned correction/search directions
    end type sparse_recycle_state

contains

    recursive pure logical function valid_recycle_state(state) result(valid)
        !! Check finite stored values while permitting unallocated and empty bases.
        type(sparse_recycle_state), intent(in) :: state !! candidate persistent basis

        valid = .true.
        if (allocated(state%vectors)) valid = all(ieee_is_finite(state%vectors))
    end function valid_recycle_state

    recursive pure logical function recycle_state_allocated(state) result(is_allocated)
        !! Distinguish an unallocated initial basis from an allocated empty matrix.
        type(sparse_recycle_state), intent(in) :: state !! persistent basis to inspect

        is_allocated = allocated(state%vectors)
    end function recycle_state_allocated

    recursive pure subroutine clear_recycle_state(state)
        !! Restore the unallocated initial state without retaining solver directions.
        type(sparse_recycle_state), intent(inout) :: state !! persistent basis to clear

        if (allocated(state%vectors)) deallocate(state%vectors)
    end subroutine clear_recycle_state
end module scifort_sparse_solver_state
