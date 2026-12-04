! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_multivariate_probability_batch_bridge
    !! SciFort extension: sequential probability evaluations with caller-owned RNG state.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state
    use scifort_multivariate_normal, only : multivariate_normal_cdf, multivariate_normal_logcdf
    use scifort_multivariate_t, only : multivariate_t_cdf
    use scifort_multivariate_integration, only : qmvn_box, qmvt_box
    implicit none
    private
    public :: normal_cdf, normal_logcdf, t_cdf, normal_box, t_box
contains

    subroutine normal_cdf( &
        state, cov, x, mean, low, maxpts, abseps, &
        allow_singular, releps, value, point_status, status)
        !! SciFort extension: evaluate native multivariate_normal_cdf in column order.
        !! @dimension n = size(cov,1)
        !! @require n >= 1
        !! @dimension nbatch = size(cov,3)
        !! @require nbatch >= 0
        !! Matching event extents and final batch axes are required; empty batches are valid.
        !! Event/full capacities must fit default integer even for an empty batch.
        !! Shape guards precede evaluation; on failure state and output storage are untouched.
        !! Numerical failures are recorded per slice and do not skip later slices.
        type(rng_state), intent(inout) :: state !! caller-owned RNG state, advanced in slice order
        real(dp), intent(in) :: cov(:, :, :) !! shape (n,n,nbatch); covariance/shape; lower triangle authoritative
        real(dp), intent(in) :: x(:, :) !! shape (n,nbatch); upper integration limits; infinities allowed, NaNs invalid
        real(dp), intent(in) :: mean(:, :) !! shape (n,nbatch); finite mean or location vectors
        real(dp), intent(in) :: low(:, :) !! shape (n,nbatch); lower limits in the same coordinates as x
        integer, intent(in) :: maxpts !! approximate point limit; <=0 selects native default
        real(dp), intent(in) :: abseps !! requested absolute integration error, finite and positive
        logical, intent(in) :: allow_singular !! permit singular positive-semidefinite covariance or shape
        real(dp), intent(in) :: releps !! native relative tolerance option; currently informational, > 0
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability per slice
        integer, intent(out) :: point_status(:) !! shape (nbatch); CDF: 0 defined, 1 NaN; box: native status
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, nbatch, j

        status = 1
        n = size(cov,1)
        nbatch = size(cov,3)
        if (n < 1) return
        if (.not. valid_capacity(n,nbatch)) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (size(x,1) /= n) return
        if (size(x,2) /= nbatch) return
        if (size(mean,1) /= n) return
        if (size(mean,2) /= nbatch) return
        if (size(low,1) /= n) return
        if (size(low,2) /= nbatch) return
        if (size(value,1) /= nbatch) return
        if (size(point_status,1) /= nbatch) return
        do j = 1, nbatch
            value(j) = multivariate_normal_cdf( &
                x(:,j), mean(:,j), cov(:,:,j), allow_singular=allow_singular, &
                maxpts=maxpts, lower_limit=low(:,j), state=state, &
                abseps=abseps, releps=releps)
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine normal_cdf

    subroutine normal_logcdf( &
        state, cov, x, mean, low, maxpts, abseps, &
        allow_singular, releps, value, point_status, status)
        !! SciFort extension: evaluate native multivariate_normal_logcdf in column order.
        !! @dimension n = size(cov,1)
        !! @require n >= 1
        !! @dimension nbatch = size(cov,3)
        !! @require nbatch >= 0
        !! Matching event extents and final batch axes are required; empty batches are valid.
        !! Event/full capacities must fit default integer even for an empty batch.
        !! Shape guards precede evaluation; on failure state and output storage are untouched.
        !! Numerical failures are recorded per slice and do not skip later slices.
        type(rng_state), intent(inout) :: state !! caller-owned RNG state, advanced in slice order
        real(dp), intent(in) :: cov(:, :, :) !! shape (n,n,nbatch); covariance/shape; lower triangle authoritative
        real(dp), intent(in) :: x(:, :) !! shape (n,nbatch); upper integration limits; infinities allowed, NaNs invalid
        real(dp), intent(in) :: mean(:, :) !! shape (n,nbatch); finite mean or location vectors
        real(dp), intent(in) :: low(:, :) !! shape (n,nbatch); lower limits in the same coordinates as x
        integer, intent(in) :: maxpts !! approximate point limit; <=0 selects native default
        real(dp), intent(in) :: abseps !! requested absolute integration error, finite and positive
        logical, intent(in) :: allow_singular !! permit singular positive-semidefinite covariance or shape
        real(dp), intent(in) :: releps !! native relative tolerance option; currently informational, > 0
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability per slice
        integer, intent(out) :: point_status(:) !! shape (nbatch); CDF: 0 defined, 1 NaN; box: native status
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, nbatch, j

        status = 1
        n = size(cov,1)
        nbatch = size(cov,3)
        if (n < 1) return
        if (.not. valid_capacity(n,nbatch)) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (size(x,1) /= n) return
        if (size(x,2) /= nbatch) return
        if (size(mean,1) /= n) return
        if (size(mean,2) /= nbatch) return
        if (size(low,1) /= n) return
        if (size(low,2) /= nbatch) return
        if (size(value,1) /= nbatch) return
        if (size(point_status,1) /= nbatch) return
        do j = 1, nbatch
            value(j) = multivariate_normal_logcdf( &
                x(:,j), mean(:,j), cov(:,:,j), allow_singular=allow_singular, &
                maxpts=maxpts, lower_limit=low(:,j), state=state, &
                abseps=abseps, releps=releps)
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine normal_logcdf

    subroutine t_cdf( &
        state, cov, x, mean, low, df, maxpts, &
        allow_singular, value, point_status, status)
        !! SciFort extension: evaluate native multivariate_t_cdf in column order.
        !! @dimension n = size(cov,1)
        !! @require n >= 1
        !! @dimension nbatch = size(cov,3)
        !! @require nbatch >= 0
        !! Matching event extents and final batch axes are required; empty batches are valid.
        !! Event/full capacities must fit default integer even for an empty batch.
        !! Shape guards precede evaluation; on failure state and output storage are untouched.
        !! Numerical failures are recorded per slice and do not skip later slices.
        type(rng_state), intent(inout) :: state !! caller-owned RNG state, advanced in slice order
        real(dp), intent(in) :: cov(:, :, :) !! shape (n,n,nbatch); covariance/shape; lower triangle authoritative
        real(dp), intent(in) :: x(:, :) !! shape (n,nbatch); upper integration limits; infinities allowed, NaNs invalid
        real(dp), intent(in) :: mean(:, :) !! shape (n,nbatch); finite mean or location vectors
        real(dp), intent(in) :: low(:, :) !! shape (n,nbatch); lower limits in the same coordinates as x
        real(dp), intent(in) :: df(:) !! shape (nbatch); degrees of freedom, > 0; positive infinity selects normal
        integer, intent(in) :: maxpts !! approximate point limit; <=0 selects native default
        logical, intent(in) :: allow_singular !! permit singular positive-semidefinite covariance or shape
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability per slice
        integer, intent(out) :: point_status(:) !! shape (nbatch); CDF: 0 defined, 1 NaN; box: native status
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, nbatch, j

        status = 1
        n = size(cov,1)
        nbatch = size(cov,3)
        if (n < 1) return
        if (.not. valid_capacity(n,nbatch)) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (size(x,1) /= n) return
        if (size(x,2) /= nbatch) return
        if (size(mean,1) /= n) return
        if (size(mean,2) /= nbatch) return
        if (size(low,1) /= n) return
        if (size(low,2) /= nbatch) return
        if (size(df,1) /= nbatch) return
        if (size(value,1) /= nbatch) return
        if (size(point_status,1) /= nbatch) return
        do j = 1, nbatch
            value(j) = multivariate_t_cdf( &
                x(:,j), mean(:,j), cov(:,:,j), df(j), &
                allow_singular=allow_singular, maxpts=maxpts, lower_limit=low(:,j), &
                state=state)
            point_status(j) = merge(1,0,ieee_is_nan(value(j)))
        end do
        status = 0
    end subroutine t_cdf

    subroutine normal_box( &
        state, cov, low, high, maxpts, abseps, value, &
        estimated_error, n_samples, point_status, status)
        !! SciFort extension: evaluate native qmvn_box in column order.
        !! @dimension n = size(cov,1)
        !! @require n >= 1
        !! @dimension nbatch = size(cov,3)
        !! @require nbatch >= 0
        !! Matching event extents and final batch axes are required; empty batches are valid.
        !! Event/full capacities must fit default integer even for an empty batch.
        !! Shape guards precede evaluation; on failure state and output storage are untouched.
        !! Numerical failures are recorded per slice and do not skip later slices.
        type(rng_state), intent(inout) :: state !! caller-owned RNG state, advanced in slice order
        real(dp), intent(in) :: cov(:, :, :) !! shape (n,n,nbatch); covariance/shape; lower triangle authoritative
        real(dp), intent(in) :: low(:, :) !! shape (n,nbatch); lower integration limits for centered boxes
        real(dp), intent(in) :: high(:, :) !! shape (n,nbatch); upper integration limits for centered boxes
        integer, intent(in) :: maxpts !! approximate point limit; <=0 selects native default
        real(dp), intent(in) :: abseps !! requested absolute integration error, finite and positive
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability per slice
        real(dp), intent(out) :: estimated_error(:) !! shape (nbatch); native three-standard-error estimate per slice
        integer, intent(out) :: n_samples(:) !! shape (nbatch); native number of integration points evaluated per slice
        integer, intent(out) :: point_status(:) !! shape (nbatch); CDF: 0 defined, 1 NaN; box: native status
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, nbatch, j

        status = 1
        n = size(cov,1)
        nbatch = size(cov,3)
        if (n < 1) return
        if (.not. valid_capacity(n,nbatch)) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (size(low,1) /= n) return
        if (size(low,2) /= nbatch) return
        if (size(high,1) /= n) return
        if (size(high,2) /= nbatch) return
        if (size(value,1) /= nbatch) return
        if (size(estimated_error,1) /= nbatch) return
        if (size(n_samples,1) /= nbatch) return
        if (size(point_status,1) /= nbatch) return
        do j = 1, nbatch
            call qmvn_box( &
                cov(:,:,j), low(:,j), high(:,j), value(j), estimated_error(j), &
                n_samples(j), point_status(j), state=state, maxpts=maxpts, abseps=abseps)
        end do
        status = 0
    end subroutine normal_box

    subroutine t_box( &
        state, cov, low, high, df, maxpts, abseps, &
        value, estimated_error, n_samples, point_status, status)
        !! SciFort extension: evaluate native qmvt_box in column order.
        !! @dimension n = size(cov,1)
        !! @require n >= 1
        !! @dimension nbatch = size(cov,3)
        !! @require nbatch >= 0
        !! Matching event extents and final batch axes are required; empty batches are valid.
        !! Event/full capacities must fit default integer even for an empty batch.
        !! Shape guards precede evaluation; on failure state and output storage are untouched.
        !! Numerical failures are recorded per slice and do not skip later slices.
        type(rng_state), intent(inout) :: state !! caller-owned RNG state, advanced in slice order
        real(dp), intent(in) :: cov(:, :, :) !! shape (n,n,nbatch); covariance/shape; lower triangle authoritative
        real(dp), intent(in) :: low(:, :) !! shape (n,nbatch); lower integration limits for centered boxes
        real(dp), intent(in) :: high(:, :) !! shape (n,nbatch); upper integration limits for centered boxes
        real(dp), intent(in) :: df(:) !! shape (nbatch); degrees of freedom, > 0; positive infinity selects normal
        integer, intent(in) :: maxpts !! approximate point limit; <=0 selects native default
        real(dp), intent(in) :: abseps !! requested absolute integration error, finite and positive
        real(dp), intent(out) :: value(:) !! shape (nbatch); native probability or log probability per slice
        real(dp), intent(out) :: estimated_error(:) !! shape (nbatch); native three-standard-error estimate per slice
        integer, intent(out) :: n_samples(:) !! shape (nbatch); native number of integration points evaluated per slice
        integer, intent(out) :: point_status(:) !! shape (nbatch); CDF: 0 defined, 1 NaN; box: native status
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, nbatch, j

        status = 1
        n = size(cov,1)
        nbatch = size(cov,3)
        if (n < 1) return
        if (.not. valid_capacity(n,nbatch)) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (size(low,1) /= n) return
        if (size(low,2) /= nbatch) return
        if (size(high,1) /= n) return
        if (size(high,2) /= nbatch) return
        if (size(df,1) /= nbatch) return
        if (size(value,1) /= nbatch) return
        if (size(estimated_error,1) /= nbatch) return
        if (size(n_samples,1) /= nbatch) return
        if (size(point_status,1) /= nbatch) return
        do j = 1, nbatch
            call qmvt_box( &
                cov(:,:,j), low(:,j), high(:,j), df(j), value(j), &
                estimated_error(j), n_samples(j), point_status(j), state=state, maxpts=maxpts, abseps=abseps)
        end do
        status = 0
    end subroutine t_box

    pure function valid_capacity(n, nbatch) result(valid)
        !! Reject unsafe event and full capacities before any native work.
        integer, intent(in) :: n !! positive event dimension
        integer, intent(in) :: nbatch !! nonnegative slice count
        logical :: valid
        integer(int64) :: square
        square = int(n,int64)*int(n,int64)
        valid = square <= int(huge(1),int64)
        if (.not. valid) return
        if (nbatch > 0) valid = square <= int(huge(1),int64)/int(nbatch,int64)
    end function valid_capacity
end module scifort_multivariate_probability_batch_bridge
