! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_qmc_sampler_bridge
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_loc, c_f_pointer, c_associated
    use, intrinsic :: iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_math, only: quiet_nan
    use scifort_random, only: rng_state
    use scifort_qmc, only: qmc_multinomial, qmc_multinomial_init, &
        qmc_multivariate_normal, qmc_multivariate_normal_init, &
        qmc_poisson_disk, qmc_poisson_disk_init, qmc_to_integers
    implicit none
    private
    public :: sampler_multinomial_create, sampler_normal_create, sampler_disk_create
    public :: sampler_destroy, sampler_reset, sampler_counts, sampler_points, sampler_integers
    public :: sampler_integers64
    type :: sampler_owner
        integer :: method = 0
        integer :: d = 0
        type(qmc_multinomial) :: multinomial
        type(qmc_multivariate_normal) :: normal
        type(qmc_poisson_disk) :: disk
    end type
contains
    subroutine sampler_integers64(sample, lower, upper, endpoint, values, status)
        !! Map unit points to signed int64 intervals without narrowing bounds or outputs.
        !! @dimension n = size(sample,1)
        !! @dimension d = size(sample,2)
        !! @require n >= 1
        !! @require d >= 1
        !! n*d must fit the native default integer; positive interval widths must fit int64.
        real(dp), intent(in) :: sample(:,:) !! shape (n,d); finite points in [0,1]
        integer(int64), intent(in) :: lower(:) !! shape (d); inclusive signed bounds
        integer(int64), intent(in) :: upper(:) !! shape (d); exclusive bounds, or inclusive with endpoint
        logical, intent(in) :: endpoint !! include upper bound when true
        integer(int64), intent(out) :: values(:,:) !! shape (n,d); mapped integers; zero on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 interval range; 3 invalid unit points
        values = 0_int64
        status = 1
        if (size(lower) /= size(sample,2) .or. size(upper) /= size(lower)) return
        if (any(shape(values) /= shape(sample))) return
        if (size(sample,kind=int64) > int(huge(0),int64)) return
        call qmc_to_integers(sample,lower,upper,values,status,endpoint)
        if (status /= 0) values = 0_int64
    end subroutine sampler_integers64

    subroutine sampler_multinomial_create(pvals, n_trials, scramble, bits, state, handle, status)
        !! Create a Sobol multinomial sampler, copying category probabilities.
        !! @dimension d = size(pvals)
        !! @require d >= 1
        real(dp), intent(in) :: pvals(:) !! shape (d); nonnegative finite probabilities summing to one
        integer, intent(in) :: n_trials !! categorical trials per draw, >= 0
        logical, intent(in) :: scramble !! randomize the internal Sobol engine
        integer, intent(in) :: bits !! internal Sobol bit depth, 1..64
        type(rng_state), intent(inout) :: state !! external stream used at initialization
        type(c_ptr), intent(out) :: handle !! independent owning sampler; null on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 parameters; 6 owner allocation
        type(sampler_owner), pointer :: object
        integer :: info
        handle = c_null_ptr
        allocate(object,stat=info)
        status = 6
        if (info /= 0) return
        object%method = 1
        object%d = size(pvals)
        call qmc_multinomial_init(object%multinomial,pvals,n_trials,state,status,scramble,bits)
        if (status /= 0) then
            deallocate(object)
            return
        end if
        handle = c_loc(object)
    end subroutine sampler_multinomial_create

    subroutine sampler_normal_create(mean, matrix, mode, inv_transform, scramble, bits, state, handle, status)
        !! Create a Sobol normal sampler; covariance root R follows R**T R = cov.
        !! @dimension d = size(mean)
        !! @require d >= 1
        !! The internal Sobol dimension is d, rounded up to even for Box-Muller; maximum 21201.
        real(dp), intent(in) :: mean(:) !! shape (d); finite location vector
        real(dp), intent(in) :: matrix(:,:) !! shape (d,d); ignored, covariance or right root per mode
        integer, intent(in) :: mode !! 0 identity; 1 covariance; 2 right-multiplication root
        logical, intent(in) :: inv_transform !! inverse-normal transform; false selects Box-Muller
        logical, intent(in) :: scramble !! randomize the internal Sobol engine
        integer, intent(in) :: bits !! internal Sobol bit depth, 1..64
        type(rng_state), intent(inout) :: state !! external stream used at initialization
        type(c_ptr), intent(out) :: handle !! independent owning sampler; null on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 parameters; 6 owner allocation
        type(sampler_owner), pointer :: object
        integer :: info, d
        handle = c_null_ptr
        status = 1
        d = size(mean)
        if (size(matrix,1) /= d .or. size(matrix,2) /= d) return
        status = 2
        if (d < 1 .or. d > 21201 .or. mode < 0 .or. mode > 2) return
        if (.not. inv_transform .and. d == 21201) return
        allocate(object,stat=info)
        status = 6
        if (info /= 0) return
        object%method = 2
        object%d = d
        select case (mode)
        case (0)
            call qmc_multivariate_normal_init(object%normal,mean,status,state, &
                inv_transform=inv_transform,scramble=scramble,bits=bits)
        case (1)
            call qmc_multivariate_normal_init(object%normal,mean,status,state,cov=matrix, &
                inv_transform=inv_transform,scramble=scramble,bits=bits)
        case (2)
            call qmc_multivariate_normal_init(object%normal,mean,status,state,cov_root=matrix, &
                inv_transform=inv_transform,scramble=scramble,bits=bits)
        end select
        if (status /= 0) then
            deallocate(object)
            return
        end if
        handle = c_loc(object)
    end subroutine sampler_normal_create

    subroutine sampler_disk_create(lower, upper, radius, surface, ncandidates, handle, status)
        !! Create a persistent bounded Poisson-disk sampler, without post-processing.
        !! @dimension d = size(lower)
        !! @require d >= 1
        real(dp), intent(in) :: lower(:) !! shape (d); finite lower bounds
        real(dp), intent(in) :: upper(:) !! shape (d); finite upper bounds greater than lower
        real(dp), intent(in) :: radius !! finite positive minimum Euclidean separation
        logical, intent(in) :: surface !! shell proposals when true; ball proposals otherwise
        integer, intent(in) :: ncandidates !! proposals per active center, >= 1
        type(c_ptr), intent(out) :: handle !! independent owning sampler; null on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 parameters; 6 owner allocation
        type(sampler_owner), pointer :: object
        integer :: info
        character(len=7) :: hypersphere
        handle = c_null_ptr
        status = 1
        if (size(upper) /= size(lower)) return
        allocate(object,stat=info)
        status = 6
        if (info /= 0) return
        object%method = 3
        object%d = size(lower)
        hypersphere = 'volume'
        if (surface) hypersphere = 'surface'
        call qmc_poisson_disk_init(object%disk,object%d,status,radius,hypersphere,ncandidates,lower,upper)
        if (status /= 0) then
            deallocate(object)
            return
        end if
        handle = c_loc(object)
    end subroutine sampler_disk_create

    subroutine sampler_destroy(handle, status)
        !! Release ownership and null the slot; null destruction succeeds.
        type(c_ptr), intent(inout) :: handle !! owning slot; aliases expire after release
        integer, intent(out) :: status !! zero on success
        type(sampler_owner), pointer :: object
        if (c_associated(handle)) then
            call c_f_pointer(handle,object)
            deallocate(object)
            handle = c_null_ptr
        end if
        status = 0
    end subroutine sampler_destroy

    subroutine sampler_reset(handle, status)
        !! Reset the internal engine or disk history; external RNG position is unchanged.
        type(c_ptr), intent(in) :: handle !! live sampler; null returns status 5
        integer, intent(out) :: status !! 0 success; 5 null
        type(sampler_owner), pointer :: object
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,object)
        select case (object%method)
        case (1)
            call object%multinomial%reset()
        case (2)
            call object%normal%reset()
        case (3)
            call object%disk%reset()
        end select
        status = 0
    end subroutine sampler_reset

    subroutine sampler_counts(handle, counts, status)
        !! Generate multinomial counts; reject wrong sampler types before advancing.
        !! @dimension n = size(counts,1)
        !! @dimension d = size(counts,2)
        !! @require n >= 0
        !! @require d >= 1
        !! d equals the owner's category count; n*d must fit the native integer.
        type(c_ptr), intent(in) :: handle !! live multinomial sampler; null returns status 5
        integer, intent(out) :: counts(:,:) !! shape (n,d); category counts; zero on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 type/range; 5 null
        type(sampler_owner), pointer :: object
        counts = 0
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,object)
        status = 2
        if (object%method /= 1) return
        status = 1
        if (size(counts,2) /= object%d .or. size(counts,kind=int64) > int(huge(0),int64)) return
        call object%multinomial%random(size(counts,1),counts,status)
        if (status /= 0) counts = 0
    end subroutine sampler_counts

    subroutine sampler_points(handle, state, sample, n_drawn, status)
        !! Generate normal or disk points; disk exhaustion is success with a short count.
        !! @dimension n = size(sample,1)
        !! @dimension d = size(sample,2)
        !! @require n >= 0
        !! @require d >= 1
        !! d equals the owner's dimension; n*d must fit the native integer.
        type(c_ptr), intent(in) :: handle !! live normal or disk sampler; null returns status 5
        type(rng_state), intent(inout) :: state !! external stream; only disk sampling consumes it
        real(dp), intent(out) :: sample(:,:) !! shape (n,d); accepted leading rows; unused rows NaN
        integer, intent(out) :: n_drawn !! returned row count, 0..n; zero on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 type/range; 5 null
        type(sampler_owner), pointer :: object
        sample = quiet_nan(0.0_dp)
        n_drawn = 0
        status = 5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,object)
        status = 2
        if (object%method /= 2 .and. object%method /= 3) return
        status = 1
        if (size(sample,2) /= object%d .or. size(sample,kind=int64) > int(huge(0),int64)) return
        if (object%method == 2) then
            call object%normal%random(size(sample,1),sample,status)
            if (status == 0) n_drawn = size(sample,1)
        else
            call object%disk%random(state,size(sample,1),sample,status,n_drawn)
        end if
        if (status /= 0) then
            sample = quiet_nan(0.0_dp)
            n_drawn = 0
        end if
    end subroutine sampler_points

    subroutine sampler_integers(sample, lower, upper, endpoint, values, status)
        !! Map unit points to C-int bounds using the native int64 implementation.
        !! @dimension n = size(sample,1)
        !! @dimension d = size(sample,2)
        !! @require n >= 1
        !! @require d >= 1
        !! n*d must fit the native default integer; both bounds must fit C int.
        real(dp), intent(in) :: sample(:,:) !! shape (n,d); finite points in [0,1]; one maps to the last integer
        integer, intent(in) :: lower(:) !! shape (d); inclusive bounds representable as C int
        integer, intent(in) :: upper(:) !! shape (d); exclusive bounds, or inclusive with endpoint
        logical, intent(in) :: endpoint !! include upper bound when true
        integer, intent(out) :: values(:,:) !! shape (n,d); mapped C integers; zero on failure
        integer, intent(out) :: status !! 0 success; 1 shape; 2 bounds; 3 nonunit points
        integer(int64), allocatable :: wide(:,:)
        values = 0
        status = 1
        if (size(lower) /= size(sample,2) .or. size(upper) /= size(lower)) return
        if (any(shape(values) /= shape(sample))) return
        if (size(sample,kind=int64) > int(huge(0),int64)) return
        allocate(wide(size(sample,1),size(sample,2)))
        call qmc_to_integers(sample,int(lower,int64),int(upper,int64),wide,status,endpoint)
        if (status == 0) values = int(wide)
    end subroutine sampler_integers
end module scifort_qmc_sampler_bridge
