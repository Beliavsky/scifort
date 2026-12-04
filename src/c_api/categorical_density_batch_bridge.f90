! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_categorical_density_batch_bridge
    !! SciFort extension: independent simplex, count, table and directional density batches.
    use scifort_kinds, only : dp
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_dirichlet, only : &
        dirichlet_pdf, dirichlet_logpdf
    use scifort_multinomial, only : &
        multinomial_pmf, multinomial_logpmf
    use scifort_dirichlet_multinomial, only : &
        dirichlet_multinomial_pmf, dirichlet_multinomial_logpmf
    use scifort_multivariate_hypergeom, only : &
        multivariate_hypergeom_pmf, multivariate_hypergeom_logpmf
    use scifort_random_table, only : &
        random_table_pmf, random_table_logpmf
    use scifort_vonmises_fisher, only : &
        vonmises_fisher_pdf, vonmises_fisher_logpdf
    implicit none
    private
    public :: density_dirichlet_pdf
    public :: density_dirichlet_logpdf
    public :: density_multinomial_pmf
    public :: density_multinomial_logpmf
    public :: density_dirichlet_multinomial_pmf
    public :: density_dirichlet_multinomial_logpmf
    public :: density_multivariate_hypergeom_pmf
    public :: density_multivariate_hypergeom_logpmf
    public :: density_random_table_pmf
    public :: density_random_table_logpmf
    public :: density_vonmises_fisher_pdf
    public :: density_vonmises_fisher_logpdf
contains

    subroutine density_dirichlet_pdf( &
        x, alpha, value, status)
        !! SciFort extension: evaluate dirichlet pdf independently along the final axis.
        !! @dimension m = size(x,1)
        !! @require m >= 1
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! m=k or m=k-1; shortened points infer the last component as 1-sum(x).
        real(dp), intent(in) :: x(:, :) !! shape (m,nbatch); full or shortened simplex points
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: value(:) !! shape (nbatch); density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: m, k, nbatch, j

        status = 1
        m = size(x,1)
        if (m < 1) return
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= m) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([m, nbatch])) return
        if (.not. valid_capacity([m])) return
        if (size(alpha,1) /= k) return
        if (size(alpha,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (m /= k .and. m /= k-1) return
        do j = 1, nbatch
            value(j) = dirichlet_pdf( &
                x=x(:,j), &
                alpha=alpha(:,j))
        end do
        status = 0
    end subroutine density_dirichlet_pdf

    subroutine density_dirichlet_logpdf( &
        x, alpha, value, status)
        !! SciFort extension: evaluate dirichlet logpdf independently along the final axis.
        !! @dimension m = size(x,1)
        !! @require m >= 1
        !! @dimension k = size(alpha,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! m=k or m=k-1; shortened points infer the last component as 1-sum(x).
        real(dp), intent(in) :: x(:, :) !! shape (m,nbatch); full or shortened simplex points
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: m, k, nbatch, j

        status = 1
        m = size(x,1)
        if (m < 1) return
        k = size(alpha,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= m) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([m, nbatch])) return
        if (.not. valid_capacity([m])) return
        if (size(alpha,1) /= k) return
        if (size(alpha,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (m /= k .and. m /= k-1) return
        do j = 1, nbatch
            value(j) = dirichlet_logpdf( &
                x=x(:,j), &
                alpha=alpha(:,j))
        end do
        status = 0
    end subroutine density_dirichlet_logpdf

    subroutine density_multinomial_pmf( &
        x, n, p, value, status)
        !! SciFort extension: evaluate multinomial pmf independently along the final axis.
        !! @dimension k = size(x,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Every n <= huge(0)-1; negative n retains native NaN behavior.
        real(dp), intent(in) :: x(:, :) !! shape (k,nbatch); real category counts; nonnegative integers summing to n
        integer, intent(in) :: n(:) !! shape (nbatch); trial or draw counts; >= 0; ABI maximum huge(0)-1
        real(dp), intent(in) :: p(:, :) !! shape (k,nbatch); category probabilities; native final-entry adjustment applies
        real(dp), intent(out) :: value(:) !! shape (nbatch); density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(x,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= k) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= k) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(j) = multinomial_pmf( &
                x=x(:,j), &
                n=n(j), &
                p=p(:,j))
        end do
        status = 0
    end subroutine density_multinomial_pmf

    subroutine density_multinomial_logpmf( &
        x, n, p, value, status)
        !! SciFort extension: evaluate multinomial logpmf independently along the final axis.
        !! @dimension k = size(x,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Every n <= huge(0)-1; negative n retains native NaN behavior.
        real(dp), intent(in) :: x(:, :) !! shape (k,nbatch); real category counts; nonnegative integers summing to n
        integer, intent(in) :: n(:) !! shape (nbatch); trial or draw counts; >= 0; ABI maximum huge(0)-1
        real(dp), intent(in) :: p(:, :) !! shape (k,nbatch); category probabilities; native final-entry adjustment applies
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(x,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= k) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(p,1) /= k) return
        if (size(p,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(j) = multinomial_logpmf( &
                x=x(:,j), &
                n=n(j), &
                p=p(:,j))
        end do
        status = 0
    end subroutine density_multinomial_logpmf

    subroutine density_dirichlet_multinomial_pmf( &
        x, alpha, n, value, status)
        !! SciFort extension: evaluate dirichlet_multinomial pmf independently along the final axis.
        !! @dimension k = size(x,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Every n <= huge(0)-1; negative n retains native NaN behavior.
        real(dp), intent(in) :: x(:, :) !! shape (k,nbatch); finite nonnegative integer-valued category counts
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        integer, intent(in) :: n(:) !! shape (nbatch); trial or draw counts; >= 0; ABI maximum huge(0)-1
        real(dp), intent(out) :: value(:) !! shape (nbatch); density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(x,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= k) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(alpha,1) /= k) return
        if (size(alpha,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(j) = dirichlet_multinomial_pmf( &
                x=x(:,j), &
                alpha=alpha(:,j), &
                n=n(j))
        end do
        status = 0
    end subroutine density_dirichlet_multinomial_pmf

    subroutine density_dirichlet_multinomial_logpmf( &
        x, alpha, n, value, status)
        !! SciFort extension: evaluate dirichlet_multinomial logpmf independently along the final axis.
        !! @dimension k = size(x,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Every n <= huge(0)-1; negative n retains native NaN behavior.
        real(dp), intent(in) :: x(:, :) !! shape (k,nbatch); finite nonnegative integer-valued category counts
        real(dp), intent(in) :: alpha(:, :) !! shape (k,nbatch); finite positive concentration parameters
        integer, intent(in) :: n(:) !! shape (nbatch); trial or draw counts; >= 0; ABI maximum huge(0)-1
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(x,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= k) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(alpha,1) /= k) return
        if (size(alpha,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            value(j) = dirichlet_multinomial_logpmf( &
                x=x(:,j), &
                alpha=alpha(:,j), &
                n=n(j))
        end do
        status = 0
    end subroutine density_dirichlet_multinomial_logpmf

    subroutine density_multivariate_hypergeom_pmf( &
        x, m, n, value, status)
        !! SciFort extension: evaluate multivariate_hypergeom pmf independently along the final axis.
        !! @dimension k = size(x,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Every n <= huge(0)-1; negative n retains native NaN behavior.
        !! Each x/m column must satisfy sum(abs(int(column,int64))) <= huge(0)-1.
        !! This preflight protects native default-integer sums and increments.
        integer, intent(in) :: x(:, :) !! shape (k,nbatch); nonnegative observed category counts, summing to n
        integer, intent(in) :: m(:, :) !! shape (k,nbatch); nonnegative population counts by category
        integer, intent(in) :: n(:) !! shape (nbatch); trial or draw counts; >= 0; ABI maximum huge(0)-1
        real(dp), intent(out) :: value(:) !! shape (nbatch); density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(x,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= k) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(m,1) /= k) return
        if (size(m,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            if (.not. safe_counts(x(:,j))) return
            if (.not. safe_counts(m(:,j))) return
        end do
        do j = 1, nbatch
            value(j) = multivariate_hypergeom_pmf( &
                x=x(:,j), &
                m=m(:,j), &
                n=n(j))
        end do
        status = 0
    end subroutine density_multivariate_hypergeom_pmf

    subroutine density_multivariate_hypergeom_logpmf( &
        x, m, n, value, status)
        !! SciFort extension: evaluate multivariate_hypergeom logpmf independently along the final axis.
        !! @dimension k = size(x,1)
        !! @require k >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Every n <= huge(0)-1; negative n retains native NaN behavior.
        !! Each x/m column must satisfy sum(abs(int(column,int64))) <= huge(0)-1.
        !! This preflight protects native default-integer sums and increments.
        integer, intent(in) :: x(:, :) !! shape (k,nbatch); nonnegative observed category counts, summing to n
        integer, intent(in) :: m(:, :) !! shape (k,nbatch); nonnegative population counts by category
        integer, intent(in) :: n(:) !! shape (nbatch); trial or draw counts; >= 0; ABI maximum huge(0)-1
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: k, nbatch, j

        status = 1
        k = size(x,1)
        if (k < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= k) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(m,1) /= k) return
        if (size(m,2) /= nbatch) return
        if (.not. valid_capacity([k, nbatch])) return
        if (.not. valid_capacity([k])) return
        if (size(n,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        status = 2
        if (any(n > huge(0)-1)) return
        do j = 1, nbatch
            if (.not. safe_counts(x(:,j))) return
            if (.not. safe_counts(m(:,j))) return
        end do
        do j = 1, nbatch
            value(j) = multivariate_hypergeom_logpmf( &
                x=x(:,j), &
                m=m(:,j), &
                n=n(j))
        end do
        status = 0
    end subroutine density_multivariate_hypergeom_logpmf

    subroutine density_random_table_pmf( &
        x, row, col, value, status)
        !! SciFort extension: evaluate random_table pmf independently along the final axis.
        !! @dimension n_rows = size(x,1)
        !! @require n_rows >= 1
        !! @dimension n_cols = size(x,2)
        !! @require n_cols >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        integer, intent(in) :: x(:, :, :) !! shape (n_rows,n_cols,nbatch); nonnegative contingency tables
        integer, intent(in) :: row(:, :) !! shape (n_rows,nbatch); nonnegative prescribed row totals
        integer, intent(in) :: col(:, :) !! shape (n_cols,nbatch); nonnegative prescribed column totals
        real(dp), intent(out) :: value(:) !! shape (nbatch); density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: n_rows, n_cols, nbatch, j

        status = 1
        n_rows = size(x,1)
        if (n_rows < 1) return
        n_cols = size(x,2)
        if (n_cols < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= n_rows) return
        if (size(x,2) /= n_cols) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(row,1) /= n_rows) return
        if (size(row,2) /= nbatch) return
        if (.not. valid_capacity([n_rows, nbatch])) return
        if (.not. valid_capacity([n_rows])) return
        if (size(col,1) /= n_cols) return
        if (size(col,2) /= nbatch) return
        if (.not. valid_capacity([n_cols, nbatch])) return
        if (.not. valid_capacity([n_cols])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = random_table_pmf( &
                x=x(:,:,j), &
                row=row(:,j), &
                col=col(:,j))
        end do
        status = 0
    end subroutine density_random_table_pmf

    subroutine density_random_table_logpmf( &
        x, row, col, value, status)
        !! SciFort extension: evaluate random_table logpmf independently along the final axis.
        !! @dimension n_rows = size(x,1)
        !! @require n_rows >= 1
        !! @dimension n_cols = size(x,2)
        !! @require n_cols >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        integer, intent(in) :: x(:, :, :) !! shape (n_rows,n_cols,nbatch); nonnegative contingency tables
        integer, intent(in) :: row(:, :) !! shape (n_rows,nbatch); nonnegative prescribed row totals
        integer, intent(in) :: col(:, :) !! shape (n_cols,nbatch); nonnegative prescribed column totals
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: n_rows, n_cols, nbatch, j

        status = 1
        n_rows = size(x,1)
        if (n_rows < 1) return
        n_cols = size(x,2)
        if (n_cols < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= n_rows) return
        if (size(x,2) /= n_cols) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([n_rows, n_cols, nbatch])) return
        if (.not. valid_capacity([n_rows, n_cols])) return
        if (size(row,1) /= n_rows) return
        if (size(row,2) /= nbatch) return
        if (.not. valid_capacity([n_rows, nbatch])) return
        if (.not. valid_capacity([n_rows])) return
        if (size(col,1) /= n_cols) return
        if (size(col,2) /= nbatch) return
        if (.not. valid_capacity([n_cols, nbatch])) return
        if (.not. valid_capacity([n_cols])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = random_table_logpmf( &
                x=x(:,:,j), &
                row=row(:,j), &
                col=col(:,j))
        end do
        status = 0
    end subroutine density_random_table_logpmf

    subroutine density_vonmises_fisher_pdf( &
        x, mu, kappa, value, status)
        !! SciFort extension: evaluate vonmises_fisher pdf independently along the final axis.
        !! @dimension d = size(x,1)
        !! @require d >= 2
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Direction norms must be within 1.1e-5 of one; kappa=0 remains invalid.
        real(dp), intent(in) :: x(:, :) !! shape (d,nbatch); finite unit evaluation directions
        real(dp), intent(in) :: mu(:, :) !! shape (d,nbatch); finite unit mean directions
        real(dp), intent(in) :: kappa(:) !! shape (nbatch); finite strictly positive concentrations
        real(dp), intent(out) :: value(:) !! shape (nbatch); density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(x,1)
        if (d < 2) return
        nbatch = size(x,2)
        if (size(x,1) /= d) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(mu,1) /= d) return
        if (size(mu,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(kappa,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = vonmises_fisher_pdf( &
                x=x(:,j), &
                mu=mu(:,j), &
                kappa=kappa(j))
        end do
        status = 0
    end subroutine density_vonmises_fisher_pdf

    subroutine density_vonmises_fisher_logpdf( &
        x, mu, kappa, value, status)
        !! SciFort extension: evaluate vonmises_fisher logpdf independently along the final axis.
        !! @dimension d = size(x,1)
        !! @require d >= 2
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Event axes lead; nbatch is shared by every argument. Empty batches are permitted.
        !! Event and complete array counts must fit default integer.
        !! All shape and integer-arithmetic guards finish before writing any output.
        !! Numerical NaNs/infinities are retained per slice; later slices still run.
        !! Direction norms must be within 1.1e-5 of one; kappa=0 remains invalid.
        real(dp), intent(in) :: x(:, :) !! shape (d,nbatch); finite unit evaluation directions
        real(dp), intent(in) :: mu(:, :) !! shape (d,nbatch); finite unit mean directions
        real(dp), intent(in) :: kappa(:) !! shape (nbatch); finite strictly positive concentrations
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density/mass values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 unsafe integer arithmetic
        integer :: d, nbatch, j

        status = 1
        d = size(x,1)
        if (d < 2) return
        nbatch = size(x,2)
        if (size(x,1) /= d) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(mu,1) /= d) return
        if (size(mu,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(kappa,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = vonmises_fisher_logpdf( &
                x=x(:,j), &
                mu=mu(:,j), &
                kappa=kappa(j))
        end do
        status = 0
    end subroutine density_vonmises_fisher_logpdf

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

    pure function safe_counts(counts) result(ok)
        !! q=size(counts), q>=0; the absolute sum must fit huge(0)-1.
        !! q and every count fit default/C int; promote before abs to handle the minimum int.
        integer, intent(in) :: counts(:) !! shape (q); candidate category counts; empty is permitted
        logical :: ok
        integer(int64) :: remaining, magnitude
        integer :: j

        remaining = int(huge(0)-1,int64)
        ok = .false.
        do j = 1, size(counts)
            magnitude = abs(int(counts(j),int64))
            if (magnitude > remaining) return
            remaining = remaining-magnitude
        end do
        ok = .true.
    end function safe_counts
end module scifort_categorical_density_batch_bridge
