! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_multivariate_parameters_batch_bridge
    !! SciFort extension: batched native multivariate fitting and parameter selection.
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_multivariate_normal, only : multivariate_normal_fit, multivariate_normal_marginal
    use scifort_multivariate_t, only : multivariate_t_marginal
    implicit none
    private
    public :: normal_fit, normal_marginal, t_marginal
contains

    subroutine normal_fit( &
        data, mean, cov, point_status, status, fixed_mean, fixed_cov)
        !! SciFort extension: evaluate existing native parameter operations in slice order.
        !! @dimension n = size(data,1)
        !! @require n >= 1
        !! @dimension k = size(data,2)
        !! @require k >= 1
        !! @dimension nbatch = size(data,3)
        !! @require nbatch >= 0
        !! Event axes lead and all final batch extents agree; empty batches are valid.
        !! Event and full capacities must fit default integer, even for an empty batch.
        !! Structural rejection leaves output storage untouched; no native slice is called.
        !! Optional fixed arrays apply to every slice when present and must match its extents.
        !! Each fit retains native partial results/status; covariance uses divisor k.
        real(dp), intent(in) :: data(:, :, :) !! shape (n,k,nbatch); observations by column in each fit
        real(dp), intent(out) :: mean(:, :) !! shape (n,nbatch); original or fitted mean vectors
        real(dp), intent(out) :: cov(:, :, :) !! shape (n,n,nbatch); original or fitted covariance matrices
        integer, intent(out) :: point_status(:) !! shape (nbatch); native status for each parameter set
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        real(dp), intent(in), optional :: fixed_mean(:, :) !! shape (n,nbatch); fixed means when present; otherwise estimate means
        real(dp), intent(in), optional :: fixed_cov(:, :, :) !! shape (n,n,nbatch); fixed PSD covariances, if present
        integer :: n, k, nbatch, j

        status = 1
        n = size(data,1)
        k = size(data,2)
        nbatch = size(data,3)
        if (n < 1) return
        if (k < 1) return
        if (.not. valid_capacity([n, k])) return
        if (.not. valid_capacity([n, n])) return
        if (size(data,1) /= n) return
        if (size(data,2) /= k) return
        if (size(data,3) /= nbatch) return
        if (.not. valid_capacity([n, k, nbatch])) return
        if (size(mean,1) /= n) return
        if (size(mean,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (present(fixed_mean)) then
            if (size(fixed_mean,1) /= n) return
            if (size(fixed_mean,2) /= nbatch) return
            if (.not. valid_capacity([n, nbatch])) return
        end if
        if (present(fixed_cov)) then
            if (size(fixed_cov,1) /= n) return
            if (size(fixed_cov,2) /= n) return
            if (size(fixed_cov,3) /= nbatch) return
            if (.not. valid_capacity([n, n, nbatch])) return
        end if
        do j = 1, nbatch
            if (present(fixed_mean)) then
                if (present(fixed_cov)) then
                    call multivariate_normal_fit(data(:,:,j),mean(:,j),cov(:,:,j), &
                        point_status(j),fixed_mean(:,j),fixed_cov(:,:,j))
                else
                    call multivariate_normal_fit(data(:,:,j),mean(:,j),cov(:,:,j), &
                        point_status(j),fixed_mean=fixed_mean(:,j))
                end if
            else
                if (present(fixed_cov)) then
                    call multivariate_normal_fit(data(:,:,j),mean(:,j),cov(:,:,j), &
                        point_status(j),fixed_cov=fixed_cov(:,:,j))
                else
                    call multivariate_normal_fit(data(:,:,j),mean(:,j),cov(:,:,j),point_status(j))
                end if
            end if
        end do
        status = 0
    end subroutine normal_fit

    subroutine normal_marginal( &
        dimensions, mean, cov, marginal_mean, marginal_cov, point_status, status)
        !! SciFort extension: evaluate existing native parameter operations in slice order.
        !! @dimension n = size(mean,1)
        !! @require n >= 1
        !! @dimension m = size(dimensions,1)
        !! @require m >= 1
        !! @dimension nbatch = size(mean,2)
        !! @require nbatch >= 0
        !! Event axes lead and all final batch extents agree; empty batches are valid.
        !! Event and full capacities must fit default integer, even for an empty batch.
        !! Structural rejection leaves output storage untouched; no native slice is called.
        !! Require 1 <= m <= n; each column contains unique one-based indices in 1:n.
        !! Index/value errors are native per-slice failures; failed outputs are initialized to NaN.
        integer, intent(in) :: dimensions(:, :) !! shape (m,nbatch); one-based unique retained indices in requested order
        real(dp), intent(in) :: mean(:, :) !! shape (n,nbatch); original or fitted mean vectors
        real(dp), intent(in) :: cov(:, :, :) !! shape (n,n,nbatch); original or fitted covariance matrices
        real(dp), intent(out) :: marginal_mean(:, :) !! shape (m,nbatch); selected mean vectors; NaN for failed slices
        real(dp), intent(out) :: marginal_cov(:, :, :) !! shape (m,m,nbatch); selected covariance matrices; NaN for failed slices
        integer, intent(out) :: point_status(:) !! shape (nbatch); native status for each parameter set
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, m, nbatch, j

        status = 1
        n = size(mean,1)
        m = size(dimensions,1)
        nbatch = size(mean,2)
        if (n < 1) return
        if (m < 1 .or. m > n) return
        if (.not. valid_capacity([n, n])) return
        if (.not. valid_capacity([m, m])) return
        if (size(dimensions,1) /= m) return
        if (size(dimensions,2) /= nbatch) return
        if (.not. valid_capacity([m, nbatch])) return
        if (size(mean,1) /= n) return
        if (size(mean,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(cov,1) /= n) return
        if (size(cov,2) /= n) return
        if (size(cov,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (size(marginal_mean,1) /= m) return
        if (size(marginal_mean,2) /= nbatch) return
        if (.not. valid_capacity([m, nbatch])) return
        if (size(marginal_cov,1) /= m) return
        if (size(marginal_cov,2) /= m) return
        if (size(marginal_cov,3) /= nbatch) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        marginal_mean = quiet_nan(0.0_dp)
        marginal_cov = quiet_nan(0.0_dp)
        do j = 1, nbatch
            call multivariate_normal_marginal(dimensions(:,j),mean(:,j),cov(:,:,j), &
                marginal_mean(:,j),marginal_cov(:,:,j),point_status(j))
        end do
        status = 0
    end subroutine normal_marginal

    subroutine t_marginal( &
        dimensions, loc, shape, marginal_loc, marginal_shape, point_status, status)
        !! SciFort extension: evaluate existing native parameter operations in slice order.
        !! @dimension n = size(loc,1)
        !! @require n >= 1
        !! @dimension m = size(dimensions,1)
        !! @require m >= 1
        !! @dimension nbatch = size(loc,2)
        !! @require nbatch >= 0
        !! Event axes lead and all final batch extents agree; empty batches are valid.
        !! Event and full capacities must fit default integer, even for an empty batch.
        !! Structural rejection leaves output storage untouched; no native slice is called.
        !! Require 1 <= m <= n; each column contains unique one-based indices in 1:n.
        !! Index/value errors are native per-slice failures; failed outputs are initialized to NaN.
        integer, intent(in) :: dimensions(:, :) !! shape (m,nbatch); one-based unique retained indices in requested order
        real(dp), intent(in) :: loc(:, :) !! shape (n,nbatch); original location vectors
        real(dp), intent(in) :: shape(:, :, :) !! shape (n,n,nbatch); original shape matrices; lower triangle authoritative
        real(dp), intent(out) :: marginal_loc(:, :) !! shape (m,nbatch); selected location vectors; NaN for failed slices
        real(dp), intent(out) :: marginal_shape(:, :, :) !! shape (m,m,nbatch); selected shape matrices; NaN for failed slices
        integer, intent(out) :: point_status(:) !! shape (nbatch); native status for each parameter set
        integer, intent(out) :: status !! 0 processed; 1 invalid shape or capacity
        integer :: n, m, nbatch, j

        status = 1
        n = size(loc,1)
        m = size(dimensions,1)
        nbatch = size(loc,2)
        if (n < 1) return
        if (m < 1 .or. m > n) return
        if (.not. valid_capacity([n, n])) return
        if (.not. valid_capacity([m, m])) return
        if (size(dimensions,1) /= m) return
        if (size(dimensions,2) /= nbatch) return
        if (.not. valid_capacity([m, nbatch])) return
        if (size(loc,1) /= n) return
        if (size(loc,2) /= nbatch) return
        if (.not. valid_capacity([n, nbatch])) return
        if (size(shape,1) /= n) return
        if (size(shape,2) /= n) return
        if (size(shape,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (size(marginal_loc,1) /= m) return
        if (size(marginal_loc,2) /= nbatch) return
        if (.not. valid_capacity([m, nbatch])) return
        if (size(marginal_shape,1) /= m) return
        if (size(marginal_shape,2) /= m) return
        if (size(marginal_shape,3) /= nbatch) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (size(point_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        marginal_loc = quiet_nan(0.0_dp)
        marginal_shape = quiet_nan(0.0_dp)
        do j = 1, nbatch
            call multivariate_t_marginal(dimensions(:,j),loc(:,j),shape(:,:,j), &
                marginal_loc(:,j),marginal_shape(:,:,j),point_status(j))
        end do
        status = 0
    end subroutine t_marginal

    pure function valid_capacity(extents) result(valid)
        !! q=size(extents), q>=0; reject negative extents and products above huge(0).
        integer, intent(in) :: extents(:) !! shape (q); candidate extents, including zero
        logical :: valid
        integer(int64) :: count, extent, maximum
        integer :: j
        valid = .false.
        count = 1_int64
        maximum = int(huge(0),int64)
        do j = 1, size(extents)
            extent = int(extents(j),int64)
            if (extent < 0_int64) return
            if (extent > 0_int64) then
                if (count > maximum/extent) return
            end if
            count = count*extent
        end do
        valid = .true.
    end function valid_capacity
end module scifort_multivariate_parameters_batch_bridge
