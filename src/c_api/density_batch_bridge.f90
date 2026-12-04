! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_density_batch_bridge
    !! SciFort extension: independent vector/matrix densities over existing numerical procedures.
    use scifort_kinds, only : dp
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_wishart, only : wishart_pdf, wishart_logpdf
    use scifort_invwishart, only : invwishart_pdf, invwishart_logpdf
    use scifort_matrix_normal, only : matrix_normal_pdf, matrix_normal_logpdf
    use scifort_matrix_t, only : matrix_t_pdf, matrix_t_logpdf
    use scifort_multivariate_normal, only : multivariate_normal_pdf, multivariate_normal_logpdf
    use scifort_multivariate_t, only : multivariate_t_pdf, multivariate_t_logpdf
    implicit none
    private
    public :: density_wishart_pdf
    public :: density_wishart_logpdf
    public :: density_invwishart_pdf
    public :: density_invwishart_logpdf
    public :: density_matrix_normal_pdf
    public :: density_matrix_normal_logpdf
    public :: density_matrix_t_pdf
    public :: density_matrix_t_logpdf
    public :: density_multivariate_normal_pdf
    public :: density_multivariate_normal_logpdf
    public :: density_multivariate_t_pdf
    public :: density_multivariate_t_logpdf
contains

    subroutine density_wishart_pdf( &
        x, df, scale, value, status)
        !! SciFort extension: evaluate wishart pdf independently along the final axis.
        !! @dimension p = size(x,1)
        !! @require p >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite evaluation matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: p, nbatch, j

        status = 1
        p = size(x,1)
        if (p < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= p) return
        if (size(x,2) /= p) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(scale,1) /= p) return
        if (size(scale,2) /= p) return
        if (size(scale,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = wishart_pdf( &
                x=x(:,:,j), &
                df=df(j), &
                scale=scale(:,:,j))
        end do
        status = 0
    end subroutine density_wishart_pdf

    subroutine density_wishart_logpdf( &
        x, df, scale, value, status)
        !! SciFort extension: evaluate wishart logpdf independently along the final axis.
        !! @dimension p = size(x,1)
        !! @require p >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite evaluation matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: p, nbatch, j

        status = 1
        p = size(x,1)
        if (p < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= p) return
        if (size(x,2) /= p) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(scale,1) /= p) return
        if (size(scale,2) /= p) return
        if (size(scale,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = wishart_logpdf( &
                x=x(:,:,j), &
                df=df(j), &
                scale=scale(:,:,j))
        end do
        status = 0
    end subroutine density_wishart_logpdf

    subroutine density_invwishart_pdf( &
        x, df, scale, value, status)
        !! SciFort extension: evaluate invwishart pdf independently along the final axis.
        !! @dimension p = size(x,1)
        !! @require p >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite evaluation matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: p, nbatch, j

        status = 1
        p = size(x,1)
        if (p < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= p) return
        if (size(x,2) /= p) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(scale,1) /= p) return
        if (size(scale,2) /= p) return
        if (size(scale,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = invwishart_pdf( &
                x=x(:,:,j), &
                df=df(j), &
                scale=scale(:,:,j))
        end do
        status = 0
    end subroutine density_invwishart_pdf

    subroutine density_invwishart_logpdf( &
        x, df, scale, value, status)
        !! SciFort extension: evaluate invwishart logpdf independently along the final axis.
        !! @dimension p = size(x,1)
        !! @require p >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite evaluation matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite degrees of freedom, > p-1
        real(dp), intent(in) :: scale(:, :, :) !! shape (p,p,nbatch); finite symmetric positive-definite scale matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: p, nbatch, j

        status = 1
        p = size(x,1)
        if (p < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= p) return
        if (size(x,2) /= p) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(scale,1) /= p) return
        if (size(scale,2) /= p) return
        if (size(scale,3) /= nbatch) return
        if (.not. valid_capacity([p, p, nbatch])) return
        if (.not. valid_capacity([p, p])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = invwishart_logpdf( &
                x=x(:,:,j), &
                df=df(j), &
                scale=scale(:,:,j))
        end do
        status = 0
    end subroutine density_invwishart_logpdf

    subroutine density_matrix_normal_pdf( &
        x, mean, rowcov, colcov, value, status)
        !! SciFort extension: evaluate matrix_normal pdf independently along the final axis.
        !! @dimension m = size(x,1)
        !! @require m >= 1
        !! @dimension n = size(x,2)
        !! @require n >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (m,n,nbatch); finite rectangular evaluation matrices
        real(dp), intent(in) :: mean(:, :, :) !! shape (m,n,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: rowcov(:, :, :) !! shape (m,m,nbatch); finite positive-definite row covariance matrices
        real(dp), intent(in) :: colcov(:, :, :) !! shape (n,n,nbatch); finite positive-definite column covariance matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: m, n, nbatch, j

        status = 1
        m = size(x,1)
        if (m < 1) return
        n = size(x,2)
        if (n < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= m) return
        if (size(x,2) /= n) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(mean,1) /= m) return
        if (size(mean,2) /= n) return
        if (size(mean,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(rowcov,1) /= m) return
        if (size(rowcov,2) /= m) return
        if (size(rowcov,3) /= nbatch) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (.not. valid_capacity([m, m])) return
        if (size(colcov,1) /= n) return
        if (size(colcov,2) /= n) return
        if (size(colcov,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (.not. valid_capacity([n, n])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = matrix_normal_pdf( &
                x=x(:,:,j), &
                mean=mean(:,:,j), &
                rowcov=rowcov(:,:,j), &
                colcov=colcov(:,:,j))
        end do
        status = 0
    end subroutine density_matrix_normal_pdf

    subroutine density_matrix_normal_logpdf( &
        x, mean, rowcov, colcov, value, status)
        !! SciFort extension: evaluate matrix_normal logpdf independently along the final axis.
        !! @dimension m = size(x,1)
        !! @require m >= 1
        !! @dimension n = size(x,2)
        !! @require n >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (m,n,nbatch); finite rectangular evaluation matrices
        real(dp), intent(in) :: mean(:, :, :) !! shape (m,n,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: rowcov(:, :, :) !! shape (m,m,nbatch); finite positive-definite row covariance matrices
        real(dp), intent(in) :: colcov(:, :, :) !! shape (n,n,nbatch); finite positive-definite column covariance matrices
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: m, n, nbatch, j

        status = 1
        m = size(x,1)
        if (m < 1) return
        n = size(x,2)
        if (n < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= m) return
        if (size(x,2) /= n) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(mean,1) /= m) return
        if (size(mean,2) /= n) return
        if (size(mean,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(rowcov,1) /= m) return
        if (size(rowcov,2) /= m) return
        if (size(rowcov,3) /= nbatch) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (.not. valid_capacity([m, m])) return
        if (size(colcov,1) /= n) return
        if (size(colcov,2) /= n) return
        if (size(colcov,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (.not. valid_capacity([n, n])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = matrix_normal_logpdf( &
                x=x(:,:,j), &
                mean=mean(:,:,j), &
                rowcov=rowcov(:,:,j), &
                colcov=colcov(:,:,j))
        end do
        status = 0
    end subroutine density_matrix_normal_logpdf

    subroutine density_matrix_t_pdf( &
        x, mean, row_spread, col_spread, df, value, status)
        !! SciFort extension: evaluate matrix_t pdf independently along the final axis.
        !! @dimension m = size(x,1)
        !! @require m >= 1
        !! @dimension n = size(x,2)
        !! @require n >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (m,n,nbatch); finite rectangular evaluation matrices
        real(dp), intent(in) :: mean(:, :, :) !! shape (m,n,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: row_spread(:, :, :) !! shape (m,m,nbatch); finite positive-definite row spread matrices
        real(dp), intent(in) :: col_spread(:, :, :) !! shape (n,n,nbatch); finite positive-definite column spread matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite positive degrees of freedom
        real(dp), intent(out) :: value(:) !! shape (nbatch); density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: m, n, nbatch, j

        status = 1
        m = size(x,1)
        if (m < 1) return
        n = size(x,2)
        if (n < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= m) return
        if (size(x,2) /= n) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(mean,1) /= m) return
        if (size(mean,2) /= n) return
        if (size(mean,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(row_spread,1) /= m) return
        if (size(row_spread,2) /= m) return
        if (size(row_spread,3) /= nbatch) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (.not. valid_capacity([m, m])) return
        if (size(col_spread,1) /= n) return
        if (size(col_spread,2) /= n) return
        if (size(col_spread,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (.not. valid_capacity([n, n])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = matrix_t_pdf( &
                x=x(:,:,j), &
                mean=mean(:,:,j), &
                row_spread=row_spread(:,:,j), &
                col_spread=col_spread(:,:,j), &
                df=df(j))
        end do
        status = 0
    end subroutine density_matrix_t_pdf

    subroutine density_matrix_t_logpdf( &
        x, mean, row_spread, col_spread, df, value, status)
        !! SciFort extension: evaluate matrix_t logpdf independently along the final axis.
        !! @dimension m = size(x,1)
        !! @require m >= 1
        !! @dimension n = size(x,2)
        !! @require n >= 1
        !! @dimension nbatch = size(x,3)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :, :) !! shape (m,n,nbatch); finite rectangular evaluation matrices
        real(dp), intent(in) :: mean(:, :, :) !! shape (m,n,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: row_spread(:, :, :) !! shape (m,m,nbatch); finite positive-definite row spread matrices
        real(dp), intent(in) :: col_spread(:, :, :) !! shape (n,n,nbatch); finite positive-definite column spread matrices
        real(dp), intent(in) :: df(:) !! shape (nbatch); finite positive degrees of freedom
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: m, n, nbatch, j

        status = 1
        m = size(x,1)
        if (m < 1) return
        n = size(x,2)
        if (n < 1) return
        nbatch = size(x,3)
        if (size(x,1) /= m) return
        if (size(x,2) /= n) return
        if (size(x,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(mean,1) /= m) return
        if (size(mean,2) /= n) return
        if (size(mean,3) /= nbatch) return
        if (.not. valid_capacity([m, n, nbatch])) return
        if (.not. valid_capacity([m, n])) return
        if (size(row_spread,1) /= m) return
        if (size(row_spread,2) /= m) return
        if (size(row_spread,3) /= nbatch) return
        if (.not. valid_capacity([m, m, nbatch])) return
        if (.not. valid_capacity([m, m])) return
        if (size(col_spread,1) /= n) return
        if (size(col_spread,2) /= n) return
        if (size(col_spread,3) /= nbatch) return
        if (.not. valid_capacity([n, n, nbatch])) return
        if (.not. valid_capacity([n, n])) return
        if (size(df,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = matrix_t_logpdf( &
                x=x(:,:,j), &
                mean=mean(:,:,j), &
                row_spread=row_spread(:,:,j), &
                col_spread=col_spread(:,:,j), &
                df=df(j))
        end do
        status = 0
    end subroutine density_matrix_t_logpdf

    subroutine density_multivariate_normal_pdf( &
        x, mean, cov, allow_singular, value, status)
        !! SciFort extension: evaluate multivariate_normal pdf independently along the final axis.
        !! @dimension d = size(x,1)
        !! @require d >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :) !! shape (d,nbatch); evaluation points or matrices; native support and nonfinite rules apply
        real(dp), intent(in) :: mean(:, :) !! shape (d,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: cov(:, :, :) !! shape (d,d,nbatch); finite PSD covariance; lower triangle defines symmetry
        integer, intent(in) :: allow_singular(:) !! shape (nbatch); 0 rejects singular matrices; 1 permits them
        real(dp), intent(out) :: value(:) !! shape (nbatch); density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: d, nbatch, j

        status = 1
        d = size(x,1)
        if (d < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= d) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(mean,1) /= d) return
        if (size(mean,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(cov,1) /= d) return
        if (size(cov,2) /= d) return
        if (size(cov,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(allow_singular,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(allow_singular /= 0 .and. allow_singular /= 1)) then
            status = 2
            return
        end if
        do j = 1, nbatch
            value(j) = multivariate_normal_pdf( &
                x=x(:,j), &
                mean=mean(:,j), &
                cov=cov(:,:,j), &
                allow_singular=allow_singular(j) == 1)
        end do
        status = 0
    end subroutine density_multivariate_normal_pdf

    subroutine density_multivariate_normal_logpdf( &
        x, mean, cov, allow_singular, value, status)
        !! SciFort extension: evaluate multivariate_normal logpdf independently along the final axis.
        !! @dimension d = size(x,1)
        !! @require d >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :) !! shape (d,nbatch); evaluation points or matrices; native support and nonfinite rules apply
        real(dp), intent(in) :: mean(:, :) !! shape (d,nbatch); finite mean vectors or matrices
        real(dp), intent(in) :: cov(:, :, :) !! shape (d,d,nbatch); finite PSD covariance; lower triangle defines symmetry
        integer, intent(in) :: allow_singular(:) !! shape (nbatch); 0 rejects singular matrices; 1 permits them
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: d, nbatch, j

        status = 1
        d = size(x,1)
        if (d < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= d) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(mean,1) /= d) return
        if (size(mean,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
        if (size(cov,1) /= d) return
        if (size(cov,2) /= d) return
        if (size(cov,3) /= nbatch) return
        if (.not. valid_capacity([d, d, nbatch])) return
        if (.not. valid_capacity([d, d])) return
        if (size(allow_singular,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(allow_singular /= 0 .and. allow_singular /= 1)) then
            status = 2
            return
        end if
        do j = 1, nbatch
            value(j) = multivariate_normal_logpdf( &
                x=x(:,j), &
                mean=mean(:,j), &
                cov=cov(:,:,j), &
                allow_singular=allow_singular(j) == 1)
        end do
        status = 0
    end subroutine density_multivariate_normal_logpdf

    subroutine density_multivariate_t_pdf( &
        x, loc, shape, df, allow_singular, value, status)
        !! SciFort extension: evaluate multivariate_t pdf independently along the final axis.
        !! @dimension d = size(x,1)
        !! @require d >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :) !! shape (d,nbatch); evaluation points or matrices; native support and nonfinite rules apply
        real(dp), intent(in) :: loc(:, :) !! shape (d,nbatch); finite location vectors
        real(dp), intent(in) :: shape(:, :, :) !! shape (d,d,nbatch); finite PSD shape; lower triangle defines symmetry
        real(dp), intent(in) :: df(:) !! shape (nbatch); > 0; +infinity gives normal
        integer, intent(in) :: allow_singular(:) !! shape (nbatch); 0 rejects singular matrices; 1 permits them
        real(dp), intent(out) :: value(:) !! shape (nbatch); density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: d, nbatch, j

        status = 1
        d = size(x,1)
        if (d < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= d) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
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
        if (size(allow_singular,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        if (any(allow_singular /= 0 .and. allow_singular /= 1)) then
            status = 2
            return
        end if
        do j = 1, nbatch
            value(j) = multivariate_t_pdf( &
                x=x(:,j), &
                loc=loc(:,j), &
                shape=shape(:,:,j), &
                df=df(j), &
                allow_singular=allow_singular(j) == 1)
        end do
        status = 0
    end subroutine density_multivariate_t_pdf

    subroutine density_multivariate_t_logpdf( &
        x, loc, shape, df, value, status)
        !! SciFort extension: evaluate multivariate_t logpdf independently along the final axis.
        !! @dimension d = size(x,1)
        !! @require d >= 1
        !! @dimension nbatch = size(x,2)
        !! @require nbatch >= 0
        !! Empty batches are permitted; event and full array counts must fit default integer.
        !! All shape/product and flag guards finish before writing any output.
        !! Numerical NaNs and infinities are retained per slice; subsequent slices still run.
        real(dp), intent(in) :: x(:, :) !! shape (d,nbatch); evaluation points or matrices; native support and nonfinite rules apply
        real(dp), intent(in) :: loc(:, :) !! shape (d,nbatch); finite location vectors
        real(dp), intent(in) :: shape(:, :, :) !! shape (d,d,nbatch); finite PSD shape; lower triangle defines symmetry
        real(dp), intent(in) :: df(:) !! shape (nbatch); > 0; +infinity gives normal
        real(dp), intent(out) :: value(:) !! shape (nbatch); natural-log density values
        integer, intent(out) :: status !! 0 processed; 1 invalid shapes/products; 2 invalid singular flags
        integer :: d, nbatch, j

        status = 1
        d = size(x,1)
        if (d < 1) return
        nbatch = size(x,2)
        if (size(x,1) /= d) return
        if (size(x,2) /= nbatch) return
        if (.not. valid_capacity([d, nbatch])) return
        if (.not. valid_capacity([d])) return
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
        if (size(value,1) /= nbatch) return
        if (.not. valid_capacity([nbatch])) return
        do j = 1, nbatch
            value(j) = multivariate_t_logpdf( &
                x=x(:,j), &
                loc=loc(:,j), &
                shape=shape(:,:,j), &
                df=df(j))
        end do
        status = 0
    end subroutine density_multivariate_t_logpdf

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
end module scifort_density_batch_bridge
