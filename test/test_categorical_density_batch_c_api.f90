! SPDX-License-Identifier: MIT
program test_categorical_density_batch_c_api
    use scifort_kinds, only : dp
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_categorical_density_batch_bridge, only : &
        density_dirichlet_pdf, &
        density_dirichlet_logpdf, &
        density_multinomial_pmf, &
        density_multinomial_logpmf, &
        density_dirichlet_multinomial_pmf, &
        density_dirichlet_multinomial_logpmf, &
        density_multivariate_hypergeom_pmf, &
        density_multivariate_hypergeom_logpmf, &
        density_random_table_pmf, &
        density_random_table_logpmf, &
        density_vonmises_fisher_pdf, &
        density_vonmises_fisher_logpdf
    use scifort_dirichlet, only : dirichlet_pdf, dirichlet_logpdf
    use scifort_multinomial, only : multinomial_pmf, multinomial_logpmf
    use scifort_dirichlet_multinomial, only : dirichlet_multinomial_pmf, dirichlet_multinomial_logpmf
    use scifort_multivariate_hypergeom, only : multivariate_hypergeom_pmf, multivariate_hypergeom_logpmf
    use scifort_random_table, only : random_table_pmf, random_table_logpmf
    use scifort_vonmises_fisher, only : vonmises_fisher_pdf, vonmises_fisher_logpdf
    implicit none
    real(dp) :: points(3,3), counts_real(3,3), alpha(3,3), probabilities(3,3)
    real(dp) :: directions(3,3), mu(3,3), kappa(3), values(3), expected
    integer :: counts(3,3), population(3,3), n(3), tables(2,3,3), rows(2,3), cols(3,3)
    integer :: j, status
    do j = 1, 3
        points(:,j) = [0.2_dp,0.3_dp,0.5_dp]
        counts_real(:,j) = [1.0_dp,2.0_dp,2.0_dp]
        counts(:,j) = [1,2,2]
        alpha(:,j) = [1.0_dp,2.0_dp,3.0_dp]
        probabilities(:,j) = [0.2_dp,0.3_dp,0.5_dp]
        population(:,j) = [4,5,6]
        tables(:,:,j) = reshape([1,0,1,1,0,2],[2,3])
        rows(:,j) = [2,3]
        cols(:,j) = [1,2,2]
        directions(:,j) = [0.0_dp,0.0_dp,1.0_dp]
        mu(:,j) = [0.0_dp,0.0_dp,1.0_dp]
    end do
    kappa = 2.0_dp
    n = 5
    points(1,2) = -0.1_dp
    counts_real(1,2) = -1.0_dp
    counts(1,2) = -1
    tables(1,1,2) = -1
    directions(:,2) = [2.0_dp,0.0_dp,0.0_dp]
    call density_dirichlet_pdf( &
        points, alpha, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = dirichlet_pdf( &
            x=points(:,j), &
            alpha=alpha(:,j))
        call compare(values(j),expected)
    end do
    call density_dirichlet_logpdf( &
        points, alpha, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = dirichlet_logpdf( &
            x=points(:,j), &
            alpha=alpha(:,j))
        call compare(values(j),expected)
    end do
    call density_multinomial_pmf( &
        counts_real, n, probabilities, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multinomial_pmf( &
            x=counts_real(:,j), &
            n=n(j), &
            p=probabilities(:,j))
        call compare(values(j),expected)
    end do
    call density_multinomial_logpmf( &
        counts_real, n, probabilities, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multinomial_logpmf( &
            x=counts_real(:,j), &
            n=n(j), &
            p=probabilities(:,j))
        call compare(values(j),expected)
    end do
    call density_dirichlet_multinomial_pmf( &
        counts_real, alpha, n, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = dirichlet_multinomial_pmf( &
            x=counts_real(:,j), &
            alpha=alpha(:,j), &
            n=n(j))
        call compare(values(j),expected)
    end do
    call density_dirichlet_multinomial_logpmf( &
        counts_real, alpha, n, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = dirichlet_multinomial_logpmf( &
            x=counts_real(:,j), &
            alpha=alpha(:,j), &
            n=n(j))
        call compare(values(j),expected)
    end do
    call density_multivariate_hypergeom_pmf( &
        counts, population, n, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multivariate_hypergeom_pmf( &
            x=counts(:,j), &
            m=population(:,j), &
            n=n(j))
        call compare(values(j),expected)
    end do
    call density_multivariate_hypergeom_logpmf( &
        counts, population, n, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multivariate_hypergeom_logpmf( &
            x=counts(:,j), &
            m=population(:,j), &
            n=n(j))
        call compare(values(j),expected)
    end do
    call density_random_table_pmf( &
        tables, rows, cols, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = random_table_pmf( &
            x=tables(:,:,j), &
            row=rows(:,j), &
            col=cols(:,j))
        call compare(values(j),expected)
    end do
    call density_random_table_logpmf( &
        tables, rows, cols, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = random_table_logpmf( &
            x=tables(:,:,j), &
            row=rows(:,j), &
            col=cols(:,j))
        call compare(values(j),expected)
    end do
    call density_vonmises_fisher_pdf( &
        directions, mu, kappa, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = vonmises_fisher_pdf( &
            x=directions(:,j), &
            mu=mu(:,j), &
            kappa=kappa(j))
        call compare(values(j),expected)
    end do
    call density_vonmises_fisher_logpdf( &
        directions, mu, kappa, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = vonmises_fisher_logpdf( &
            x=directions(:,j), &
            mu=mu(:,j), &
            kappa=kappa(j))
        call compare(values(j),expected)
    end do
    call density_dirichlet_pdf(points(:2,:), alpha, values, status)
    if (status /= 0) stop 2
    do j = 1, 3
        call compare(values(j),dirichlet_pdf(points(:2,j),alpha(:,j)))
    end do
    call density_dirichlet_pdf(points(:1,:), alpha, values, status)
    if (status /= 1) stop 3
    call density_multinomial_pmf(counts_real, n(:2), probabilities, values, status)
    if (status /= 1) stop 4
    call density_random_table_pmf(tables, rows, cols(:2,:), values, status)
    if (status /= 1) stop 5
    n(2) = huge(0)
    call density_multinomial_pmf(counts_real, n, probabilities, values, status)
    if (status /= 2) stop 6
    call density_dirichlet_multinomial_logpmf(counts_real, alpha, n, values, status)
    if (status /= 2) stop 7
    n(2) = 5
    population(:,2) = [huge(0),1,0]
    call density_multivariate_hypergeom_pmf(counts, population, n, values, status)
    if (status /= 2) stop 8
    population(:,2) = [-huge(0)-1,0,0]
    call density_multivariate_hypergeom_pmf(counts, population, n, values, status)
    if (status /= 2) stop 9
    call density_random_table_pmf(tables(:,:,:0), rows(:,:0), cols(:,:0), values(:0), status)
    if (status /= 0) stop 10
    call density_multivariate_hypergeom_pmf(counts(:,:0), population(:,:0), n(:0), values(:0), status)
    if (status /= 0) stop 11
    print '(a)', 'test_categorical_density_batch_c_api passed'
contains
    subroutine compare(actual, expected)
        !! Require equality with separately evaluated native values, including NaNs.
        real(dp), intent(in) :: actual !! batched density or probability mass
        real(dp), intent(in) :: expected !! independently evaluated native value
        if (ieee_is_nan(expected)) then
            if (.not. ieee_is_nan(actual)) stop 12
        else
            if (actual /= expected) stop 13
        end if
    end subroutine compare
end program test_categorical_density_batch_c_api
