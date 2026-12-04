! SPDX-License-Identifier: MIT
program test_density_batch_c_api
    use scifort_kinds, only : dp
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_density_batch_bridge, only : &
        density_wishart_pdf, &
        density_wishart_logpdf, &
        density_invwishart_pdf, &
        density_invwishart_logpdf, &
        density_matrix_normal_pdf, &
        density_matrix_normal_logpdf, &
        density_matrix_t_pdf, &
        density_matrix_t_logpdf, &
        density_multivariate_normal_pdf, &
        density_multivariate_normal_logpdf, &
        density_multivariate_t_pdf, &
        density_multivariate_t_logpdf
    use scifort_wishart, only : wishart_pdf, wishart_logpdf
    use scifort_invwishart, only : invwishart_pdf, invwishart_logpdf
    use scifort_matrix_normal, only : matrix_normal_pdf, matrix_normal_logpdf
    use scifort_matrix_t, only : matrix_t_pdf, matrix_t_logpdf
    use scifort_multivariate_normal, only : multivariate_normal_pdf, multivariate_normal_logpdf
    use scifort_multivariate_t, only : multivariate_t_pdf, multivariate_t_logpdf
    implicit none
    real(dp) :: square(2,2,3), rect(2,3,3), vector(2,3), row(2,2,3), col(3,3,3)
    real(dp) :: mean_matrix(2,3,3), mean_vector(2,3), df(3), values(3), expected
    integer :: flags(3), status, j
    row = 0.0_dp
    col = 0.0_dp
    mean_matrix = 0.0_dp
    mean_vector = 0.0_dp
    do j = 1, 3
        row(1,1,j) = 2.0_dp
        row(2,2,j) = 1.0_dp
        col(1,1,j) = 1.0_dp
        col(2,2,j) = 2.0_dp
        col(3,3,j) = 3.0_dp
    end do
    square = row
    rect = 0.2_dp
    vector = 0.3_dp
    df = 5.0_dp
    flags = [0, 1, 0]
    square(1,1,2) = ieee_value(0.0_dp,ieee_quiet_nan)
    rect(1,1,2) = ieee_value(0.0_dp,ieee_quiet_nan)
    vector(1,2) = ieee_value(0.0_dp,ieee_quiet_nan)
    call density_wishart_pdf( &
        square, df, row, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = wishart_pdf( &
            x=square(:,:,j), &
            df=df(j), &
            scale=row(:,:,j))
        call compare(values(j),expected)
    end do
    call density_wishart_logpdf( &
        square, df, row, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = wishart_logpdf( &
            x=square(:,:,j), &
            df=df(j), &
            scale=row(:,:,j))
        call compare(values(j),expected)
    end do
    call density_invwishart_pdf( &
        square, df, row, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = invwishart_pdf( &
            x=square(:,:,j), &
            df=df(j), &
            scale=row(:,:,j))
        call compare(values(j),expected)
    end do
    call density_invwishart_logpdf( &
        square, df, row, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = invwishart_logpdf( &
            x=square(:,:,j), &
            df=df(j), &
            scale=row(:,:,j))
        call compare(values(j),expected)
    end do
    call density_matrix_normal_pdf( &
        rect, mean_matrix, row, col, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = matrix_normal_pdf( &
            x=rect(:,:,j), &
            mean=mean_matrix(:,:,j), &
            rowcov=row(:,:,j), &
            colcov=col(:,:,j))
        call compare(values(j),expected)
    end do
    call density_matrix_normal_logpdf( &
        rect, mean_matrix, row, col, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = matrix_normal_logpdf( &
            x=rect(:,:,j), &
            mean=mean_matrix(:,:,j), &
            rowcov=row(:,:,j), &
            colcov=col(:,:,j))
        call compare(values(j),expected)
    end do
    call density_matrix_t_pdf( &
        rect, mean_matrix, row, col, df, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = matrix_t_pdf( &
            x=rect(:,:,j), &
            mean=mean_matrix(:,:,j), &
            row_spread=row(:,:,j), &
            col_spread=col(:,:,j), &
            df=df(j))
        call compare(values(j),expected)
    end do
    call density_matrix_t_logpdf( &
        rect, mean_matrix, row, col, df, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = matrix_t_logpdf( &
            x=rect(:,:,j), &
            mean=mean_matrix(:,:,j), &
            row_spread=row(:,:,j), &
            col_spread=col(:,:,j), &
            df=df(j))
        call compare(values(j),expected)
    end do
    call density_multivariate_normal_pdf( &
        vector, mean_vector, row, flags, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multivariate_normal_pdf( &
            x=vector(:,j), &
            mean=mean_vector(:,j), &
            cov=row(:,:,j), &
            allow_singular=flags(j) == 1)
        call compare(values(j),expected)
    end do
    call density_multivariate_normal_logpdf( &
        vector, mean_vector, row, flags, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multivariate_normal_logpdf( &
            x=vector(:,j), &
            mean=mean_vector(:,j), &
            cov=row(:,:,j), &
            allow_singular=flags(j) == 1)
        call compare(values(j),expected)
    end do
    call density_multivariate_t_pdf( &
        vector, mean_vector, row, df, flags, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multivariate_t_pdf( &
            x=vector(:,j), &
            loc=mean_vector(:,j), &
            shape=row(:,:,j), &
            df=df(j), &
            allow_singular=flags(j) == 1)
        call compare(values(j),expected)
    end do
    call density_multivariate_t_logpdf( &
        vector, mean_vector, row, df, values, status)
    if (status /= 0) stop 1
    do j = 1, 3
        expected = multivariate_t_logpdf( &
            x=vector(:,j), &
            loc=mean_vector(:,j), &
            shape=row(:,:,j), &
            df=df(j))
        call compare(values(j),expected)
    end do
    call density_wishart_pdf(square(:1,:,:), df, row, values, status)
    if (status /= 1) stop 2
    call density_matrix_normal_pdf(rect, mean_matrix, row, col(:,:,:2), values, status)
    if (status /= 1) stop 3
    call density_multivariate_t_pdf(vector, mean_vector, row, df, flags, values(:2), status)
    if (status /= 1) stop 4
    flags = [0,2,1]
    call density_multivariate_normal_pdf(vector, mean_vector, row, flags, values, status)
    if (status /= 2) stop 5
    call density_wishart_pdf(square(:,:,:0), df(:0), row(:,:,:0), values(:0), status)
    if (status /= 0) stop 6
    call density_multivariate_t_pdf(vector(:,:0), mean_vector(:,:0), row(:,:,:0), &
        df(:0), flags(:0), values(:0), status)
    if (status /= 0) stop 7
    print '(a)', 'test_density_batch_c_api passed'
contains
    subroutine compare(actual, expected)
        !! Require equality with separately evaluated native values, including NaNs.
        real(dp), intent(in) :: actual !! batched density or log density
        real(dp), intent(in) :: expected !! independently evaluated native value
        if (ieee_is_nan(expected)) then
            if (.not. ieee_is_nan(actual)) stop 8
        else
            if (actual /= expected) stop 9
        end if
    end subroutine compare
end program test_density_batch_c_api
