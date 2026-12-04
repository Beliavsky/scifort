! SPDX-License-Identifier: MIT
program test_matrix_summary_batch_c_api
    use scifort_kinds, only : dp
    use scifort_matrix_summary_batch_bridge, only : summary_wishart_mean, &
        summary_wishart_mode, summary_wishart_var, summary_wishart_entropy, &
        summary_invwishart_mean, summary_invwishart_mode, summary_invwishart_var, &
        summary_invwishart_entropy, summary_matrix_normal_entropy, &
        summary_multivariate_normal_entropy, summary_multivariate_t_entropy
    use scifort_wishart, only : wishart_mean, wishart_mode, wishart_var, wishart_entropy
    use scifort_invwishart, only : invwishart_mean, invwishart_mode, invwishart_var, invwishart_entropy
    use scifort_matrix_normal, only : matrix_normal_entropy
    use scifort_multivariate_normal, only : multivariate_normal_entropy
    use scifort_multivariate_t, only : multivariate_t_entropy
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    implicit none
    real(dp) :: scale(2,2,3), df(3), values(2,2,3), entropies(3), vectors(2,3)
    real(dp) :: columns(3,3,3)
    integer :: status, j

    scale(:,:,1) = reshape([2.0_dp,0.3_dp,0.3_dp,1.0_dp],[2,2])
    scale(:,:,2) = scale(:,:,1)
    scale(:,:,3) = reshape([1.0_dp,-0.2_dp,-0.2_dp,3.0_dp],[2,2])
    df = [7.0_dp,1.0_dp,9.0_dp]
    vectors = 0.0_dp
    columns = 0.0_dp
    do j = 1, 3
        columns(j,j,:) = 1.0_dp
    end do
    call summary_wishart_mean(df, scale, values, status)
    call check_matrices(1)
    call summary_wishart_mode(df, scale, values, status)
    call check_matrices(2)
    call summary_wishart_var(df, scale, values, status)
    call check_matrices(3)
    call summary_invwishart_mean(df, scale, values, status)
    call check_matrices(4)
    call summary_invwishart_mode(df, scale, values, status)
    call check_matrices(5)
    call summary_invwishart_var(df, scale, values, status)
    call check_matrices(6)
    call summary_wishart_entropy(df, scale, entropies, status)
    if (status /= 0) stop 1
    do j = 1, 3
        call check_scalar(entropies(j), wishart_entropy(df(j),scale(:,:,j)))
    end do
    call summary_invwishart_entropy(df, scale, entropies, status)
    if (status /= 0) stop 2
    do j = 1, 3
        call check_scalar(entropies(j), invwishart_entropy(df(j),scale(:,:,j)))
    end do
    call summary_matrix_normal_entropy(scale, columns, entropies, status)
    if (status /= 0) stop 3
    do j = 1, 3
        call check_scalar(entropies(j), matrix_normal_entropy(scale(:,:,j),columns(:,:,j)))
    end do
    call summary_multivariate_normal_entropy(vectors, scale, entropies, status)
    if (status /= 0) stop 4
    do j = 1, 3
        call check_scalar(entropies(j), multivariate_normal_entropy(vectors(:,j),scale(:,:,j)))
    end do
    call summary_multivariate_t_entropy(vectors, scale, df, entropies, status)
    if (status /= 0) stop 5
    do j = 1, 3
        call check_scalar(entropies(j), multivariate_t_entropy(vectors(:,j),scale(:,:,j),df(j)))
    end do

    ! Independent native shape guards reject each mismatched array before evaluation.
    call summary_wishart_mean(df, scale(:1,:,:), values, status)
    if (status /= 1) stop 6
    call summary_wishart_mean(df(:2), scale, values, status)
    if (status /= 1) stop 7
    call summary_wishart_mean(df, scale, values(:,:1,:), status)
    if (status /= 1) stop 8
    call summary_matrix_normal_entropy(scale, columns(:,:,:2), entropies, status)
    if (status /= 1) stop 9
    call summary_multivariate_normal_entropy(vectors(:1,:), scale, entropies, status)
    if (status /= 1) stop 10
    call summary_multivariate_t_entropy(vectors, scale, df, entropies(:2), status)
    if (status /= 1) stop 11
    call summary_wishart_mean(df(:0), scale(:,:,:0), values(:,:,:0), status)
    if (status /= 0) stop 12
    call summary_matrix_normal_entropy(scale(:,:,:0), columns(:,:,:0), entropies(:0), status)
    if (status /= 0) stop 13
    call summary_multivariate_t_entropy(vectors(:,:0), scale(:,:,:0), df(:0), entropies(:0), status)
    if (status /= 0) stop 14
    print '(a)', 'test_matrix_summary_batch_c_api passed'
contains
    subroutine check_scalar(actual, expected)
        !! Require native equality, including undefined numerical values.
        real(dp), intent(in) :: actual !! batch summary value
        real(dp), intent(in) :: expected !! independently called native value
        if (ieee_is_nan(expected)) then
            if (.not. ieee_is_nan(actual)) stop 15
        else
            if (actual /= expected) stop 16
        end if
    end subroutine check_scalar

    subroutine check_matrices(which)
        !! Compare matrix summaries at valid, invalid and subsequent valid parameters.
        integer, intent(in) :: which !! selector for six native matrix summaries, in [1,6]
        real(dp) :: expected(2,2)
        integer :: k, row, col
        if (status /= 0) stop 17
        do k = 1, 3
            select case (which)
            case (1)
                expected = wishart_mean(df(k),scale(:,:,k))
            case (2)
                expected = wishart_mode(df(k),scale(:,:,k))
            case (3)
                expected = wishart_var(df(k),scale(:,:,k))
            case (4)
                expected = invwishart_mean(df(k),scale(:,:,k))
            case (5)
                expected = invwishart_mode(df(k),scale(:,:,k))
            case (6)
                expected = invwishart_var(df(k),scale(:,:,k))
            end select
            do col = 1, 2
                do row = 1, 2
                    call check_scalar(values(row,col,k), expected(row,col))
                end do
            end do
        end do
    end subroutine check_matrices
end program test_matrix_summary_batch_c_api
