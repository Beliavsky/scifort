! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_matrix_summary_batch_bridge
    !! SciFort extension: independent matrix-family summaries over existing native methods.
    use scifort_kinds, only : dp
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_wishart, only : &
        wishart_mean, wishart_mode, wishart_var, wishart_entropy
    use scifort_invwishart, only : &
        invwishart_mean, invwishart_mode, invwishart_var, invwishart_entropy
    use scifort_matrix_normal, only : &
        matrix_normal_entropy
    use scifort_multivariate_normal, only : &
        multivariate_normal_entropy
    use scifort_multivariate_t, only : &
        multivariate_t_entropy
    implicit none
    private
    public :: summary_wishart_mean
    public :: summary_wishart_mode
    public :: summary_wishart_var
    public :: summary_wishart_entropy
    public :: summary_invwishart_mean
    public :: summary_invwishart_mode
    public :: summary_invwishart_var
    public :: summary_invwishart_entropy
    public :: summary_matrix_normal_entropy
    public :: summary_multivariate_normal_entropy
    public :: summary_multivariate_t_entropy
contains

    subroutine summary_wishart_mean(df, scale, value, status)
        !! SciFort extension: evaluate wishart_mean independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:, :, :) !! shape (p,p,nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        do j = 1, nbatch
            value(:,:,j) = wishart_mean(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_wishart_mean

    subroutine summary_wishart_mode(df, scale, value, status)
        !! SciFort extension: evaluate wishart_mode independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        !! The mode is NaN for df < p+1 and zero at df = p+1.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:, :, :) !! shape (p,p,nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        do j = 1, nbatch
            value(:,:,j) = wishart_mode(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_wishart_mode

    subroutine summary_wishart_var(df, scale, value, status)
        !! SciFort extension: evaluate wishart_var independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:, :, :) !! shape (p,p,nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        do j = 1, nbatch
            value(:,:,j) = wishart_var(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_wishart_var

    subroutine summary_wishart_entropy(df, scale, value, status)
        !! SciFort extension: evaluate wishart_entropy independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = wishart_entropy(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_wishart_entropy

    subroutine summary_invwishart_mean(df, scale, value, status)
        !! SciFort extension: evaluate invwishart_mean independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        !! The mean is NaN unless df > p+1.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:, :, :) !! shape (p,p,nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        do j = 1, nbatch
            value(:,:,j) = invwishart_mean(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_invwishart_mean

    subroutine summary_invwishart_mode(df, scale, value, status)
        !! SciFort extension: evaluate invwishart_mode independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:, :, :) !! shape (p,p,nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        do j = 1, nbatch
            value(:,:,j) = invwishart_mode(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_invwishart_mode

    subroutine summary_invwishart_var(df, scale, value, status)
        !! SciFort extension: evaluate invwishart_var independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        !! The entrywise variance is NaN unless df > p+3.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:, :, :) !! shape (p,p,nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        do j = 1, nbatch
            value(:,:,j) = invwishart_var(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_invwishart_var

    subroutine summary_invwishart_entropy(df, scale, value, status)
        !! SciFort extension: evaluate invwishart_entropy independently by slice.
        !! @dimension p = size(scale,1)
        !! @require p >= 1
        !! @dimension nbatch = size(df)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: p, nbatch, j

        status = 1
        p = size(scale,1)
        if (p < 1) return
        nbatch = size(df)
        if (any(shape(scale) /= [p, p, nbatch])) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = invwishart_entropy(df=df(j), scale=scale(:,:,j))
        end do
        status = 0
    end subroutine summary_invwishart_entropy

    subroutine summary_matrix_normal_entropy(rowcov, colcov, value, status)
        !! SciFort extension: evaluate matrix_normal_entropy independently by slice.
        !! @dimension m = size(rowcov,1)
        !! @require m >= 1
        !! @dimension n = size(colcov,1)
        !! @require n >= 1
        !! @dimension nbatch = size(rowcov,3)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: rowcov(:, :, :) !! shape (m,m,nbatch); finite symmetric positive-definite row covariance matrices
        real(dp), intent(in) :: colcov(:, :, :) !! shape (n,n,nbatch); finite symmetric positive-definite column covariance matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: m, n, nbatch, j

        status = 1
        m = size(rowcov,1)
        if (m < 1) return
        n = size(colcov,1)
        if (n < 1) return
        nbatch = size(rowcov,3)
        if (any(shape(rowcov) /= [m, m, nbatch])) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (.not. valid_capacity([m, m])) return
        if (any(shape(colcov) /= [n, n, nbatch])) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (.not. valid_capacity([n, n])) return
        if (size(value) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (.not. valid_capacity([m, n])) return
        do j = 1, nbatch
            value(j) = matrix_normal_entropy(rowcov(:,:,j), colcov(:,:,j))
        end do
        status = 0
    end subroutine summary_matrix_normal_entropy

    subroutine summary_multivariate_normal_entropy(mean, cov, value, status)
        !! SciFort extension: evaluate multivariate_normal_entropy independently by slice.
        !! @dimension d = size(mean,1)
        !! @require d >= 1
        !! @dimension nbatch = size(mean,2)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: mean(:, :) !! shape (d,nbatch); finite means used to infer dimension
        real(dp), intent(in) :: cov(:, :, :) !! shape (d,d,nbatch); finite PSD covariance; lower triangle defines symmetry
        real(dp), intent(out) :: value(:) !! shape (nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: d, nbatch, j

        status = 1
        d = size(mean,1)
        if (d < 1) return
        nbatch = size(mean,2)
        if (any(shape(mean) /= [d, nbatch])) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (any(shape(cov) /= [d, d, nbatch])) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(value) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = multivariate_normal_entropy(mean(:,j), cov(:,:,j))
        end do
        status = 0
    end subroutine summary_multivariate_normal_entropy

    subroutine summary_multivariate_t_entropy(loc, shape, df, value, status)
        !! SciFort extension: evaluate multivariate_t_entropy independently by slice.
        !! @dimension d = size(loc,1)
        !! @require d >= 1
        !! @dimension nbatch = size(loc,2)
        !! @require nbatch >= 0
        !! Leading axes describe each event; the final axis indexes independent summaries.
        !! Empty batches are permitted. Event and full array counts must fit default integer.
        !! Validate shapes and products before writing outputs; preserve native numerical NaNs.
        real(dp), intent(in) :: loc(:, :) !! shape (d,nbatch); finite locations used to infer dimension
        real(dp), intent(in) :: shape(:, :, :) !! shape (d,d,nbatch); finite PSD shape; lower triangle defines symmetry
        real(dp), intent(in) :: df(:) !! shape (nbatch); > 0; +infinity gives normal; Python default 1
        real(dp), intent(out) :: value(:) !! shape (nbatch); native summary values; undefined values retain NaNs
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes or element counts
        integer :: d, nbatch, j

        status = 1
        d = size(loc,1)
        if (d < 1) return
        nbatch = size(loc,2)
        if (size(loc,1) /= d .or. size(loc,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(shape,1) /= d .or. size(shape,2) /= d .or. size(shape,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(df) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = multivariate_t_entropy(loc(:,j), shape(:,:,j), df(j))
        end do
        status = 0
    end subroutine summary_multivariate_t_entropy

    pure function valid_capacity(extents) result(ok)
        !! q=size(extents) in [1,3]; products must fit default integer without overflowing.
        integer, intent(in) :: extents(:) !! shape (q); nonnegative event or full array extents
        logical :: ok
        integer(int64) :: total, limit
        integer :: j

        ok = .false.
        if (any(extents < 0)) return
        if (any(extents == 0)) then
            ok = .true.
            return
        end if
        total = 1_int64
        limit = int(huge(0),int64)
        do j = 1, size(extents)
            if (total > limit/int(extents(j),int64)) return
            total = total*int(extents(j),int64)
        end do
        ok = .true.
    end function valid_capacity
end module scifort_matrix_summary_batch_bridge
