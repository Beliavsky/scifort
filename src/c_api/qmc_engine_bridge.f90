! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_qmc_engine_bridge
    use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_f_pointer, c_associated, c_null_ptr
    use, intrinsic :: iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_math, only: quiet_nan
    use scifort_random, only: rng_state
    use scifort_qmc, only: qmc_sobol, qmc_halton, qmc_latin_hypercube, &
        qmc_sobol_init, qmc_halton_init, qmc_latin_hypercube_init
    implicit none
    private
    public :: engine_create, engine_destroy, engine_random, engine_reset, engine_fast_forward
    public :: engine_count
    type :: engine_owner
        integer :: method = 0
        integer :: d = 0
        type(qmc_sobol) :: sobol
        type(qmc_halton) :: halton
        type(qmc_latin_hypercube) :: lhs
    end type
contains
    subroutine engine_count(handle, count, status)
        !! Query consumed sequence positions or returned LHS points without advancing state.
        type(c_ptr), intent(in) :: handle !! live engine; null returns status 5
        integer(int64), intent(out) :: count !! nonnegative generated/skipped count; zero on failure
        integer, intent(out) :: status !! 0 success; 5 null
        type(engine_owner), pointer :: object
        count = 0_int64
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,object)
        select case (object%method)
        case (1)
            count = object%sobol%num_generated
        case (2)
            count = int(object%halton%num_generated,int64)
        case (3)
            count = int(object%lhs%num_generated,int64)
        end select
        status = 0
    end subroutine engine_count

    subroutine engine_create(method, d, scramble, bits, strength, state, handle, status)
        !! Allocate an independent engine; RNG storage remains caller-owned.
        integer, intent(in) :: method !! 1 Sobol; 2 Halton; 3 Latin hypercube
        integer, intent(in) :: d !! dimension, >= 1; Sobol maximum 21201
        logical, intent(in) :: scramble !! randomize direction shifts, digits or strata
        integer, intent(in) :: bits !! Sobol bit depth 1..64; ignored for other engines
        integer, intent(in) :: strength !! LHS strength 1 or 2; ignored for other engines
        type(rng_state), intent(inout) :: state !! explicit stream used for scrambling
        type(c_ptr), intent(out) :: handle !! owning result; null on failure
        integer, intent(out) :: status !! 0 success; 2 options; 6 owner allocation failure
        type(engine_owner), pointer :: object
        integer :: info

        handle = c_null_ptr
        status = 2
        if (method < 1 .or. method > 3 .or. d < 1) return
        if (method == 1) then
            if (d > 21201 .or. bits < 1 .or. bits > 64) return
        end if
        if (method == 3 .and. strength /= 1 .and. strength /= 2) return
        allocate(object, stat=info)
        if (info /= 0) then
            status = 6
            return
        end if
        object%method = method
        object%d = d
        select case (method)
        case (1)
            call qmc_sobol_init(object%sobol, d, status, scramble, bits, state)
        case (2)
            call qmc_halton_init(object%halton, d, status, scramble, state)
        case (3)
            call qmc_latin_hypercube_init(object%lhs, d, status, scramble, strength)
        end select
        if (status /= 0) then
            deallocate(object)
            return
        end if
        handle = c_loc(object)
    end subroutine engine_create

    subroutine engine_destroy(handle, status)
        !! Release ownership and null the slot; null destruction succeeds.
        type(c_ptr), intent(inout) :: handle !! owning slot; all aliases expire on release
        integer, intent(out) :: status !! zero on success
        type(engine_owner), pointer :: object
        if (c_associated(handle)) then
            call c_f_pointer(handle, object)
            deallocate(object)
            handle = c_null_ptr
        end if
        status = 0
    end subroutine engine_destroy

    subroutine engine_random(handle, state, m, sample, status)
        !! Generate points; m >= 0 selects Sobol random_base2 and requires n = 2**m.
        !! @dimension n = size(sample,1)
        !! @dimension d = size(sample,2)
        !! @require n >= 0
        !! @require d >= 1
        !! d must equal the engine dimension; n*d must fit the native integer.
        !! LHS requires n >= 1. Empty Sobol/Halton requests consume no RNG.
        type(c_ptr), intent(in) :: handle !! live engine; null returns status 5
        type(rng_state), intent(inout) :: state !! caller-owned stream, used by LHS sampling
        integer, intent(in) :: m !! -1 ordinary sampling; 0..30 Sobol base-two exponent
        real(dp), intent(out) :: sample(:,:) !! shape (n,d); points; NaNs on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 options/range; 5 null
        type(engine_owner), pointer :: object
        integer :: n
        sample = quiet_nan(0.0_dp)
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle, object)
        status = 1
        if (size(sample,2) /= object%d) return
        if (size(sample,kind=int64) > int(huge(0),int64)) return
        status = 2
        if (m < -1 .or. m > 30) return
        if (m >= 0 .and. object%method /= 1) return
        n = size(sample,1)
        if (m >= 0) then
            if (n /= ishft(1,m)) return
            call object%sobol%random_base2(m, sample, status, state)
        else
            select case (object%method)
            case (1)
                call object%sobol%random(n, sample, status, state)
            case (2)
                call object%halton%random(n, sample, status, state)
            case (3)
                call object%lhs%random(state, n, sample, status)
            end select
        end if
        if (status /= 0) sample = quiet_nan(0.0_dp)
    end subroutine engine_random

    subroutine engine_reset(handle, status)
        !! Reset the sequence counter; preserve scramble and external RNG position.
        type(c_ptr), intent(in) :: handle !! live engine; null returns status 5
        integer, intent(out) :: status !! 0 success; 5 null
        type(engine_owner), pointer :: object
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle, object)
        call object%sobol%reset()
        call object%halton%reset()
        call object%lhs%reset()
        status = 0
    end subroutine engine_reset

    subroutine engine_fast_forward(handle, n, status)
        !! Skip sequence points; Latin hypercubes do not define a sequence skip.
        type(c_ptr), intent(in) :: handle !! live engine; null returns status 5
        integer, intent(in) :: n !! nonnegative number of positions to skip
        integer, intent(out) :: status !! 0 success; 2 count/range/LHS; 5 null
        type(engine_owner), pointer :: object
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle, object)
        status = 2
        select case (object%method)
        case (1)
            call object%sobol%fast_forward(n, status)
        case (2)
            call object%halton%fast_forward(n, status)
        end select
    end subroutine engine_fast_forward
end module scifort_qmc_engine_bridge
