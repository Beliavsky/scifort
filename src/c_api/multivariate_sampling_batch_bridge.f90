! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_multivariate_sampling_batch_bridge
    !! SciFort extension: one native draw per parameter slice, with explicit shared RNG state.
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_dirichlet, only : dirichlet_rvs
    use scifort_multinomial, only : multinomial_rvs
    use scifort_multivariate_hypergeom, only : multivariate_hypergeom_rvs
    use scifort_random_table, only : random_table_rvs
    use scifort_vonmises_fisher, only : vonmises_fisher_rvs
    use scifort_multivariate_normal, only : multivariate_normal_rvs
    use scifort_multivariate_t, only : multivariate_t_rvs
    use scifort_wishart, only : wishart_rvs
    use scifort_invwishart, only : invwishart_rvs
    use scifort_matrix_normal, only : matrix_normal_rvs
    use scifort_matrix_t, only : matrix_t_rvs
    implicit none
    private
    public :: sample_dirichlet
    public :: sample_multinomial
    public :: sample_multivariate_hypergeom
    public :: sample_random_table
    public :: sample_vonmises_fisher
    public :: sample_multivariate_normal
    public :: sample_multivariate_t
    public :: sample_wishart
    public :: sample_invwishart
    public :: sample_matrix_normal
    public :: sample_matrix_t
contains

    subroutine sample_dirichlet( &
        state, alpha, samples, draw_status, status)
        !! SciFort extension: draw dirichlet independently along the final parameter axis.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: samples(:, :) !! shape (k,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (size(alpha,1) /= k) return
        if (size(alpha,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(samples,1) /= k) return
        if (size(samples,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call dirichlet_rvs( &
                state=state, &
                alpha=alpha(:,j), &
                sample=samples(:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_dirichlet

    subroutine sample_multinomial( &
        state, p, n, samples, draw_status, status)
        !! SciFort extension: draw multinomial independently along the final parameter axis.
        !! @dimension k = size(p,1)
        !! @require k >= 1
        !! @dimension nbatch = size(p,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: p(:, :) !! shape (k,nbatch); category probabilities; native final-entry adjustment applies
        integer, intent(in) :: n(:) !! shape (nbatch); trial/draw counts; nonnegative for a valid law
        integer, intent(out) :: samples(:, :) !! shape (k,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(p,1)
        if (k < 1) return
        nbatch = size(p,2)
        if (size(p,1) /= k) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= k) return
        if (size(samples,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            call multinomial_rvs( &
                state=state, &
                p=p(:,j), &
                n=n(j), &
                sample=samples(:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_multinomial

    subroutine sample_multivariate_hypergeom( &
        state, m, n, samples, draw_status, status)
        !! SciFort extension: draw multivariate_hypergeom independently along the final parameter axis.
        !! @dimension k = size(m,1)
        !! @require k >= 1
        !! @dimension nbatch = size(m,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        integer, intent(in) :: m(:, :) !! shape (k,nbatch); nonnegative category populations
        integer, intent(in) :: n(:) !! shape (nbatch); trial/draw counts; nonnegative for a valid law
        integer, intent(out) :: samples(:, :) !! shape (k,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(m,1)
        if (k < 1) return
        nbatch = size(m,2)
        if (size(m,1) /= k) return
        if (size(m,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= k) return
        if (size(samples,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            if (.not. safe_counts(m(:,j))) return
        end do
        do j = 1, nbatch
            call multivariate_hypergeom_rvs( &
                state=state, &
                m=m(:,j), &
                n=n(j), &
                sample=samples(:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_multivariate_hypergeom

    subroutine sample_random_table( &
        state, row, col, samples, draw_status, status)
        !! SciFort extension: draw random_table independently along the final parameter axis.
        !! @dimension n_rows = size(row,1)
        !! @require n_rows >= 1
        !! @dimension n_cols = size(col,1)
        !! @require n_cols >= 1
        !! @dimension nbatch = size(row,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        integer, intent(in) :: row(:, :) !! shape (n_rows,nbatch); nonnegative prescribed row sums
        integer, intent(in) :: col(:, :) !! shape (n_cols,nbatch); nonnegative prescribed column sums
        integer, intent(out) :: samples(:, :, :) !! shape (n_rows,n_cols,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: n_rows, n_cols, nbatch, j

        status = 1
        n_rows = size(row,1)
        if (n_rows < 1) return
        n_cols = size(col,1)
        if (n_cols < 1) return
        nbatch = size(row,2)
        if (size(row,1) /= n_rows) return
        if (size(row,2) /= nbatch) return
        if (.not. valid_capacity([n_rows, nbatch])) return
        if (.not. valid_capacity([n_rows])) return
        if (size(col,1) /= n_cols) return
        if (size(col,2) /= nbatch) return
        if (.not. valid_capacity([n_cols, nbatch])) return
        if (.not. valid_capacity([n_cols])) return
        if (size(samples,1) /= n_rows) return
        if (size(samples,2) /= n_cols) return
        if (size(samples,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call random_table_rvs( &
                state=state, &
                row=row(:,j), &
                col=col(:,j), &
                sample=samples(:,:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_random_table

    subroutine sample_vonmises_fisher( &
        state, mu, kappa, samples, draw_status, status)
        !! SciFort extension: draw vonmises_fisher independently along the final parameter axis.
        !! @dimension d = size(mu,1)
        !! @require d >= 2
        !! @dimension nbatch = size(mu,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: mu(:, :) !! shape (d,nbatch); finite unit mean directions
        real(dp), intent(in) :: kappa(:) !! shape (nbatch); finite strictly positive concentrations
        real(dp), intent(out) :: samples(:, :) !! shape (d,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(mu,1)
        if (d < 2) return
        nbatch = size(mu,2)
        if (size(mu,1) /= d) return
        if (size(mu,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(kappa,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= d) return
        if (size(samples,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call vonmises_fisher_rvs( &
                state=state, &
                mu=mu(:,j), &
                kappa=kappa(j), &
                sample=samples(:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_vonmises_fisher

    subroutine sample_multivariate_normal( &
        state, mean, cov, samples, draw_status, status)
        !! SciFort extension: draw multivariate_normal independently along the final parameter axis.
        !! @dimension d = size(mean,1)
        !! @require d >= 1
        !! @dimension nbatch = size(mean,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: mean(:, :) !! shape (d,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: cov(:, :, :) !! shape (d,d,nbatch); positive-semidefinite covariance matrices
        real(dp), intent(out) :: samples(:, :) !! shape (d,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(mean,1)
        if (d < 1) return
        nbatch = size(mean,2)
        if (size(mean,1) /= d) return
        if (size(mean,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(cov,1) /= d) return
        if (size(cov,2) /= d) return
        if (size(cov,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(samples,1) /= d) return
        if (size(samples,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call multivariate_normal_rvs( &
                state=state, &
                mean=mean(:,j), &
                cov=cov(:,:,j), &
                sample=samples(:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_multivariate_normal

    subroutine sample_multivariate_t( &
        state, loc, shape, df, samples, draw_status, status)
        !! SciFort extension: draw multivariate_t independently along the final parameter axis.
        !! @dimension d = size(loc,1)
        !! @require d >= 1
        !! @dimension nbatch = size(loc,2)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: loc(:, :) !! shape (d,nbatch); finite location vectors
        real(dp), intent(in) :: shape(:, :, :) !! shape (d,d,nbatch); positive-semidefinite shape matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); native degrees of freedom; see the family contract
        real(dp), intent(out) :: samples(:, :) !! shape (d,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(loc,1)
        if (d < 1) return
        nbatch = size(loc,2)
        if (size(loc,1) /= d) return
        if (size(loc,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(shape,1) /= d) return
        if (size(shape,2) /= d) return
        if (size(shape,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= d) return
        if (size(samples,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call multivariate_t_rvs( &
                state=state, &
                loc=loc(:,j), &
                shape=shape(:,:,j), &
                df=df(j), &
                sample=samples(:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_multivariate_t

    subroutine sample_wishart( &
        state, scale, df, samples, draw_status, status)
        !! SciFort extension: draw wishart independently along the final parameter axis.
        !! @dimension d = size(scale,1)
        !! @require d >= 1
        !! @dimension nbatch = size(scale,3)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: scale(:, :, :) !! shape (d,d,nbatch); finite positive-definite scale matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); native degrees of freedom; see the family contract
        real(dp), intent(out) :: samples(:, :, :) !! shape (d,d,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(scale,1)
        if (d < 1) return
        nbatch = size(scale,3)
        if (size(scale,1) /= d) return
        if (size(scale,2) /= d) return
        if (size(scale,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= d) return
        if (size(samples,2) /= d) return
        if (size(samples,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call wishart_rvs( &
                state=state, &
                scale=scale(:,:,j), &
                df=df(j), &
                sample=samples(:,:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_wishart

    subroutine sample_invwishart( &
        state, scale, df, samples, draw_status, status)
        !! SciFort extension: draw invwishart independently along the final parameter axis.
        !! @dimension d = size(scale,1)
        !! @require d >= 1
        !! @dimension nbatch = size(scale,3)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: scale(:, :, :) !! shape (d,d,nbatch); finite positive-definite scale matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); native degrees of freedom; see the family contract
        real(dp), intent(out) :: samples(:, :, :) !! shape (d,d,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(scale,1)
        if (d < 1) return
        nbatch = size(scale,3)
        if (size(scale,1) /= d) return
        if (size(scale,2) /= d) return
        if (size(scale,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= d) return
        if (size(samples,2) /= d) return
        if (size(samples,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call invwishart_rvs( &
                state=state, &
                scale=scale(:,:,j), &
                df=df(j), &
                sample=samples(:,:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_invwishart

    subroutine sample_matrix_normal( &
        state, mean, rowcov, colcov, samples, draw_status, status)
        !! SciFort extension: draw matrix_normal independently along the final parameter axis.
        !! @dimension n_rows = size(mean,1)
        !! @require n_rows >= 1
        !! @dimension n_cols = size(mean,2)
        !! @require n_cols >= 1
        !! @dimension nbatch = size(mean,3)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: mean(:, :, :) !! shape (n_rows,n_cols,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: rowcov(:, :, :) !! shape (n_rows,n_rows,nbatch); finite positive-definite row covariance matrices
        real(dp), intent(in) :: colcov(:, :, :) !! shape (n_cols,n_cols,nbatch); finite positive-definite column covariance matrices
        real(dp), intent(out) :: samples(:, :, :) !! shape (n_rows,n_cols,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: n_rows, n_cols, nbatch, j

        status = 1
        n_rows = size(mean,1)
        if (n_rows < 1) return
        n_cols = size(mean,2)
        if (n_cols < 1) return
        nbatch = size(mean,3)
        if (size(mean,1) /= n_rows) return
        if (size(mean,2) /= n_cols) return
        if (size(mean,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(rowcov,1) /= n_rows) return
        if (size(rowcov,2) /= n_rows) return
        if (size(rowcov,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_rows, nbatch])) return
        if (.not. valid_capacity([n_rows, n_rows])) return
        if (size(colcov,1) /= n_cols) return
        if (size(colcov,2) /= n_cols) return
        if (size(colcov,3) /= nbatch) return
        if (.not. valid_capacity([n_cols, n_cols, nbatch])) return
        if (.not. valid_capacity([n_cols, n_cols])) return
        if (size(samples,1) /= n_rows) return
        if (size(samples,2) /= n_cols) return
        if (size(samples,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call matrix_normal_rvs( &
                state=state, &
                mean=mean(:,:,j), &
                rowcov=rowcov(:,:,j), &
                colcov=colcov(:,:,j), &
                sample=samples(:,:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_matrix_normal

    subroutine sample_matrix_t( &
        state, mean, row_spread, col_spread, df, samples, draw_status, status)
        !! SciFort extension: draw matrix_t independently along the final parameter axis.
        !! @dimension n_rows = size(mean,1)
        !! @require n_rows >= 1
        !! @dimension n_cols = size(mean,2)
        !! @require n_cols >= 1
        !! @dimension nbatch = size(mean,3)
        !! @require nbatch >= 0
        !! Event axes lead; all final batch extents agree. Empty batches skip numerical checks.
        !! Event and full array counts must fit default integer, including empty batches.
        !! Shape/arithmetic guards precede draws; failures leave state and outputs untouched.
        !! Draws run in column order; native per-draw failures do not skip later parameter slices.
        !! Per-draw state consumption and output values follow the native single-draw routine.
        type(rng_state), intent(inout) :: state !! caller-owned state advanced in slice order
        real(dp), intent(in) :: mean(:, :, :) !! shape (n_rows,n_cols,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: row_spread(:, :, :) !! shape (n_rows,n_rows,nbatch); finite positive-definite row spread matrices
        real(dp), intent(in) :: col_spread(:, :, :) !! shape (n_cols,n_cols,nbatch); finite positive-definite column spread matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); native degrees of freedom; see the family contract
        real(dp), intent(out) :: samples(:, :, :) !! shape (n_rows,n_cols,nbatch); one native draw per slice
        integer, intent(out) :: draw_status(:) !! shape (nbatch); native single-draw status for each slice
        integer, intent(out) :: status !! 0 processed; 1 invalid shape/product; 2 unsafe integer arithmetic
        integer :: n_rows, n_cols, nbatch, j

        status = 1
        n_rows = size(mean,1)
        if (n_rows < 1) return
        n_cols = size(mean,2)
        if (n_cols < 1) return
        nbatch = size(mean,3)
        if (size(mean,1) /= n_rows) return
        if (size(mean,2) /= n_cols) return
        if (size(mean,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(row_spread,1) /= n_rows) return
        if (size(row_spread,2) /= n_rows) return
        if (size(row_spread,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_rows, nbatch])) return
        if (.not. valid_capacity([n_rows, n_rows])) return
        if (size(col_spread,1) /= n_cols) return
        if (size(col_spread,2) /= n_cols) return
        if (size(col_spread,3) /= nbatch) return
        if (.not. valid_capacity([n_cols, n_cols, nbatch])) return
        if (.not. valid_capacity([n_cols, n_cols])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(samples,1) /= n_rows) return
        if (size(samples,2) /= n_cols) return
        if (size(samples,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(draw_status,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call matrix_t_rvs( &
                state=state, &
                mean=mean(:,:,j), &
                row_spread=row_spread(:,:,j), &
                col_spread=col_spread(:,:,j), &
                df=df(j), &
                sample=samples(:,:,j), &
                status=draw_status(j))
        end do
        status = 0
    end subroutine sample_matrix_t

    pure logical function valid_capacity(extents) result(valid)
        !! q=size(extents), q>=0; each extent and their product must fit default integer.
        integer, intent(in) :: extents(:) !! shape (q); nonnegative array extents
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

    pure logical function safe_counts(counts) result(valid)
        !! q=size(counts), q>=0; sum of absolute magnitudes must be <= huge(0)-1.
        integer, intent(in) :: counts(:) !! shape (q); populations checked before native integer sums
        integer(int64) :: remaining, magnitude
        integer :: j
        valid = .false.
        remaining = int(huge(0)-1,int64)
        do j = 1, size(counts)
            magnitude = abs(int(counts(j),int64))
            if (magnitude > remaining) return
            remaining = remaining-magnitude
        end do
        valid = .true.
    end function safe_counts
end module scifort_multivariate_sampling_batch_bridge
