! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_summary_batch_bridge
    !! SciFort extension: independent summary columns over existing numerical procedures.
    use scifort_kinds, only : dp
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_dirichlet, only : dirichlet_mean
    use scifort_dirichlet, only : dirichlet_var
    use scifort_dirichlet, only : dirichlet_cov
    use scifort_dirichlet, only : dirichlet_entropy
    use scifort_multinomial, only : multinomial_mean
    use scifort_multinomial, only : multinomial_cov
    use scifort_multinomial, only : multinomial_entropy
    use scifort_dirichlet_multinomial, only : dirichlet_multinomial_mean
    use scifort_dirichlet_multinomial, only : dirichlet_multinomial_var
    use scifort_dirichlet_multinomial, only : dirichlet_multinomial_cov
    use scifort_multivariate_hypergeom, only : multivariate_hypergeom_mean
    use scifort_multivariate_hypergeom, only : multivariate_hypergeom_var
    use scifort_multivariate_hypergeom, only : multivariate_hypergeom_cov
    use scifort_random_table, only : random_table_mean
    use scifort_vonmises_fisher, only : vonmises_fisher_entropy
    use scifort_normal_inverse_gamma, only : normal_inverse_gamma_mean
    use scifort_normal_inverse_gamma, only : normal_inverse_gamma_var
    implicit none
    private
    public :: summary_dirichlet_mean
    public :: summary_dirichlet_var
    public :: summary_dirichlet_cov
    public :: summary_dirichlet_entropy
    public :: summary_multinomial_mean
    public :: summary_multinomial_cov
    public :: summary_multinomial_entropy
    public :: summary_dirichlet_multinomial_mean
    public :: summary_dirichlet_multinomial_var
    public :: summary_dirichlet_multinomial_cov
    public :: summary_multivariate_hypergeom_mean
    public :: summary_multivariate_hypergeom_var
    public :: summary_multivariate_hypergeom_cov
    public :: summary_random_table_mean
    public :: summary_vonmises_fisher_entropy
    public :: summary_normal_inverse_gamma_mean
    public :: summary_normal_inverse_gamma_var
contains

    subroutine summary_dirichlet_mean(alpha, value, status)
        !! SciFort extension: evaluate dirichlet_mean independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native dirichlet_mean result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        do j = 1, nbatch
            value(:,j) = dirichlet_mean(alpha(:,j))
        end do
        status = 0
    end subroutine summary_dirichlet_mean

    subroutine summary_dirichlet_var(alpha, value, status)
        !! SciFort extension: evaluate dirichlet_var independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native dirichlet_var result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        do j = 1, nbatch
            value(:,j) = dirichlet_var(alpha(:,j))
        end do
        status = 0
    end subroutine summary_dirichlet_var

    subroutine summary_dirichlet_cov(alpha, value, status)
        !! SciFort extension: evaluate dirichlet_cov independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: value(:, :, :) !! shape (k,k,nbatch); native dirichlet_cov result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [k, k, nbatch])) return
        if (.not. valid_capacity([k, k, nbatch])) return
        if (.not. valid_capacity([k, k])) return
        do j = 1, nbatch
            value(:,:,j) = dirichlet_cov(alpha(:,j))
        end do
        status = 0
    end subroutine summary_dirichlet_cov

    subroutine summary_dirichlet_entropy(alpha, value, status)
        !! SciFort extension: evaluate dirichlet_entropy independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: value(:) !! shape (nbatch); native dirichlet_entropy result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = dirichlet_entropy(alpha(:,j))
        end do
        status = 0
    end subroutine summary_dirichlet_entropy

    subroutine summary_multinomial_mean(n, p, value, status)
        !! SciFort extension: evaluate multinomial_mean independently by column.
        !! @dimension k = size(p,1)
        !! @require k >= 1
        !! @dimension nbatch = size(n)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: n(:) !! shape (nbatch); total number of trials, >= 0
        real(dp), intent(in) :: p(:, :) !! shape (k,nbatch); category probabilities; final-entry adjustment applies
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native multinomial_mean result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(p,1)
        if (k < 1) return
        nbatch = size(n)
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(p) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(:,j) = multinomial_mean(n(j), p(:,j))
        end do
        status = 0
    end subroutine summary_multinomial_mean

    subroutine summary_multinomial_cov(n, p, value, status)
        !! SciFort extension: evaluate multinomial_cov independently by column.
        !! @dimension k = size(p,1)
        !! @require k >= 1
        !! @dimension nbatch = size(n)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: n(:) !! shape (nbatch); total number of trials, >= 0
        real(dp), intent(in) :: p(:, :) !! shape (k,nbatch); category probabilities; final-entry adjustment applies
        real(dp), intent(out) :: value(:, :, :) !! shape (k,k,nbatch); native multinomial_cov result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(p,1)
        if (k < 1) return
        nbatch = size(n)
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(p) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [k, k, nbatch])) return
        if (.not. valid_capacity([k, k, nbatch])) return
        if (.not. valid_capacity([k, k])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(:,:,j) = multinomial_cov(n(j), p(:,j))
        end do
        status = 0
    end subroutine summary_multinomial_cov

    subroutine summary_multinomial_entropy(n, p, value, status)
        !! SciFort extension: evaluate multinomial_entropy independently by column.
        !! @dimension k = size(p,1)
        !! @require k >= 1
        !! @dimension nbatch = size(n)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: n(:) !! shape (nbatch); total number of trials, >= 0
        real(dp), intent(in) :: p(:, :) !! shape (k,nbatch); category probabilities; final-entry adjustment applies
        real(dp), intent(out) :: value(:) !! shape (nbatch); native multinomial_entropy result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(p,1)
        if (k < 1) return
        nbatch = size(n)
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(p) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(value) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(j) = multinomial_entropy(n(j), p(:,j))
        end do
        status = 0
    end subroutine summary_multinomial_entropy

    subroutine summary_dirichlet_multinomial_mean(alpha, n, value, status)
        !! SciFort extension: evaluate dirichlet_multinomial_mean independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        integer, intent(in) :: n(:) !! shape (nbatch); total number of trials, >= 0
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native dirichlet_multinomial_mean result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        do j = 1, nbatch
            value(:,j) = dirichlet_multinomial_mean(alpha(:,j), n(j))
        end do
        status = 0
    end subroutine summary_dirichlet_multinomial_mean

    subroutine summary_dirichlet_multinomial_var(alpha, n, value, status)
        !! SciFort extension: evaluate dirichlet_multinomial_var independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        integer, intent(in) :: n(:) !! shape (nbatch); total number of trials, >= 0
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native dirichlet_multinomial_var result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        do j = 1, nbatch
            value(:,j) = dirichlet_multinomial_var(alpha(:,j), n(j))
        end do
        status = 0
    end subroutine summary_dirichlet_multinomial_var

    subroutine summary_dirichlet_multinomial_cov(alpha, n, value, status)
        !! SciFort extension: evaluate dirichlet_multinomial_cov independently by column.
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(alpha,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        integer, intent(in) :: n(:) !! shape (nbatch); total number of trials, >= 0
        real(dp), intent(out) :: value(:, :, :) !! shape (k,k,nbatch); native dirichlet_multinomial_cov result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(alpha,2)
        if (any(shape(alpha) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [k, k, nbatch])) return
        if (.not. valid_capacity([k, k, nbatch])) return
        if (.not. valid_capacity([k, k])) return
        do j = 1, nbatch
            value(:,:,j) = dirichlet_multinomial_cov(alpha(:,j), n(j))
        end do
        status = 0
    end subroutine summary_dirichlet_multinomial_cov

    subroutine summary_multivariate_hypergeom_mean(m, n, value, status)
        !! SciFort extension: evaluate multivariate_hypergeom_mean independently by column.
        !! @dimension k = size(m,1)
        !! @require k >= 1
        !! @dimension nbatch = size(m,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: m(:, :) !! shape (k,nbatch); nonnegative population counts by category
        integer, intent(in) :: n(:) !! shape (nbatch); number of objects sampled without replacement
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native multivariate_hypergeom_mean result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(m,1)
        if (k < 1) return
        nbatch = size(m,2)
        if (any(shape(m) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            if (sum(abs(int(m(:,j),int64))) > int(huge(0)-1,int64)) return
        end do
        do j = 1, nbatch
            value(:,j) = multivariate_hypergeom_mean(m(:,j), n(j))
        end do
        status = 0
    end subroutine summary_multivariate_hypergeom_mean

    subroutine summary_multivariate_hypergeom_var(m, n, value, status)
        !! SciFort extension: evaluate multivariate_hypergeom_var independently by column.
        !! @dimension k = size(m,1)
        !! @require k >= 1
        !! @dimension nbatch = size(m,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: m(:, :) !! shape (k,nbatch); nonnegative population counts by category
        integer, intent(in) :: n(:) !! shape (nbatch); number of objects sampled without replacement
        real(dp), intent(out) :: value(:, :) !! shape (k,nbatch); native multivariate_hypergeom_var result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(m,1)
        if (k < 1) return
        nbatch = size(m,2)
        if (any(shape(m) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            if (sum(abs(int(m(:,j),int64))) > int(huge(0)-1,int64)) return
        end do
        do j = 1, nbatch
            value(:,j) = multivariate_hypergeom_var(m(:,j), n(j))
        end do
        status = 0
    end subroutine summary_multivariate_hypergeom_var

    subroutine summary_multivariate_hypergeom_cov(m, n, value, status)
        !! SciFort extension: evaluate multivariate_hypergeom_cov independently by column.
        !! @dimension k = size(m,1)
        !! @require k >= 1
        !! @dimension nbatch = size(m,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: m(:, :) !! shape (k,nbatch); nonnegative population counts by category
        integer, intent(in) :: n(:) !! shape (nbatch); number of objects sampled without replacement
        real(dp), intent(out) :: value(:, :, :) !! shape (k,k,nbatch); native multivariate_hypergeom_cov result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, k

        status = 1
        k = size(m,1)
        if (k < 1) return
        nbatch = size(m,2)
        if (any(shape(m) /= [k, nbatch])) return
        if (.not. valid_capacity([k, nbatch])) return
        if (any(shape(n) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [k, k, nbatch])) return
        if (.not. valid_capacity([k, k, nbatch])) return
        if (.not. valid_capacity([k, k])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            if (sum(abs(int(m(:,j),int64))) > int(huge(0)-1,int64)) return
        end do
        do j = 1, nbatch
            value(:,:,j) = multivariate_hypergeom_cov(m(:,j), n(j))
        end do
        status = 0
    end subroutine summary_multivariate_hypergeom_cov

    subroutine summary_random_table_mean(row, col, value, status)
        !! SciFort extension: evaluate random_table_mean independently by column.
        !! @dimension n_rows = size(row,1)
        !! @require n_rows >= 1
        !! @dimension n_cols = size(col,1)
        !! @require n_cols >= 1
        !! @dimension nbatch = size(row,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        integer, intent(in) :: row(:, :) !! shape (n_rows,nbatch); nonnegative prescribed row sums
        integer, intent(in) :: col(:, :) !! shape (n_cols,nbatch); nonnegative prescribed column sums
        real(dp), intent(out) :: value(:, :, :) !! shape (n_rows,n_cols,nbatch); native random_table_mean result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, n_rows, n_cols

        status = 1
        n_rows = size(row,1)
        if (n_rows < 1) return
        n_cols = size(col,1)
        if (n_cols < 1) return
        nbatch = size(row,2)
        if (any(shape(row) /= [n_rows, nbatch])) return
        if (.not. valid_capacity([n_rows, nbatch])) return
        if (any(shape(col) /= [n_cols, nbatch])) return
        if (.not. valid_capacity([n_cols, nbatch])) return
        if (any(shape(value) /= [n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        do j = 1, nbatch
            value(:,:,j) = random_table_mean(row(:,j), col(:,j))
        end do
        status = 0
    end subroutine summary_random_table_mean

    subroutine summary_vonmises_fisher_entropy(mu, kappa, value, status)
        !! SciFort extension: evaluate vonmises_fisher_entropy independently by column.
        !! @dimension d = size(mu,1)
        !! @require d >= 2
        !! @dimension nbatch = size(mu,2)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: mu(:, :) !! shape (d,nbatch); finite unit mean direction
        real(dp), intent(in) :: kappa(:) !! shape (nbatch); finite positive concentration parameter
        real(dp), intent(out) :: value(:) !! shape (nbatch); native vonmises_fisher_entropy result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j, d

        status = 1
        d = size(mu,1)
        if (d < 2) return
        nbatch = size(mu,2)
        if (any(shape(mu) /= [d, nbatch])) return
        if (.not. valid_capacity([d, nbatch])) return
        if (any(shape(kappa) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(value) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = vonmises_fisher_entropy(mu(:,j), kappa(j))
        end do
        status = 0
    end subroutine summary_vonmises_fisher_entropy

    subroutine summary_normal_inverse_gamma_mean(mu, lmbda, a, b, mean_x, mean_s2, status)
        !! SciFort extension: evaluate normal_inverse_gamma_mean independently by column.
        !! @dimension nbatch = size(mu)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: mu(:) !! shape (nbatch); location parameter; default 0
        real(dp), intent(in) :: lmbda(:) !! shape (nbatch); positive normal precision multiplier; default 1
        real(dp), intent(in) :: a(:) !! shape (nbatch); inverse-gamma shape; mean requires a > 1
        real(dp), intent(in) :: b(:) !! shape (nbatch); positive inverse-gamma scale; default 1
        real(dp), intent(out) :: mean_x(:) !! shape (nbatch); native normal_inverse_gamma_mean result
        real(dp), intent(out) :: mean_s2(:) !! shape (nbatch); native normal_inverse_gamma_mean result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j

        status = 1
        nbatch = size(mu)
        if (any(shape(mu) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(lmbda) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(a) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(b) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(mean_x) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(mean_s2) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call normal_inverse_gamma_mean(mu(j), lmbda(j), a(j), b(j), mean_x(j), mean_s2(j))
        end do
        status = 0
    end subroutine summary_normal_inverse_gamma_mean

    subroutine summary_normal_inverse_gamma_var(mu, lmbda, a, b, var_x, var_s2, status)
        !! SciFort extension: evaluate normal_inverse_gamma_var independently by column.
        !! @dimension nbatch = size(mu)
        !! @require nbatch >= 0
        !! Inputs share nbatch columns; event dimensions are leading axes, batch is last.
        !! Empty batches are permitted; event and complete output counts must fit default integer.
        !! Shape and arithmetic guards complete before any output is assigned. Native NaNs are retained.
        real(dp), intent(in) :: mu(:) !! shape (nbatch); location parameter; default 0
        real(dp), intent(in) :: lmbda(:) !! shape (nbatch); positive normal precision multiplier; default 1
        real(dp), intent(in) :: a(:) !! shape (nbatch); inverse-gamma shape
        real(dp), intent(in) :: b(:) !! shape (nbatch); positive inverse-gamma scale; default 1
        real(dp), intent(out) :: var_x(:) !! shape (nbatch); native normal_inverse_gamma_var result
        real(dp), intent(out) :: var_s2(:) !! shape (nbatch); native normal_inverse_gamma_var result
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: nbatch, j

        status = 1
        nbatch = size(mu)
        if (any(shape(mu) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(lmbda) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(a) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(b) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(var_x) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        if (any(shape(var_s2) /= [nbatch])) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            call normal_inverse_gamma_var(mu(j), lmbda(j), a(j), b(j), var_x(j), var_s2(j))
        end do
        status = 0
    end subroutine summary_normal_inverse_gamma_var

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
end module scifort_summary_batch_bridge
