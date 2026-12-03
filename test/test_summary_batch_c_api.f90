! SPDX-License-Identifier: MIT
program test_summary_batch_c_api
    use scifort_kinds, only : dp
    use scifort_dirichlet, only : dirichlet_cov
    use scifort_summary_batch_bridge, only : summary_dirichlet_cov, &
        summary_multivariate_hypergeom_mean, summary_normal_inverse_gamma_var
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    implicit none
    real(dp) :: alpha(3,3), covariance(3,3,3), expected(3,3), means(3,1)
    real(dp) :: mu(3), lmbda(3), a(3), b(3), vx(3), vs2(3)
    integer :: m(3,1), n(1), status, j

    alpha = reshape([1.0_dp,2.0_dp,3.0_dp, -1.0_dp,2.0_dp,3.0_dp, &
        2.0_dp,4.0_dp,6.0_dp], [3,3])
    call summary_dirichlet_cov(alpha, covariance, status)
    if (status /= 0 .or. .not. all(ieee_is_nan(covariance(:,:,2)))) stop 1
    do j = 1, 3, 2
        expected = dirichlet_cov(alpha(:,j))
        if (any(covariance(:,:,j) /= expected)) stop 2
    end do
    call summary_dirichlet_cov(alpha, covariance(:2,:,:), status)
    if (status /= 1) stop 3
    call summary_dirichlet_cov(alpha(:,:0), covariance(:,:,:0), status)
    if (status /= 0) stop 4
    m(:,1) = [huge(0), 1, 0]
    n = 1
    call summary_multivariate_hypergeom_mean(m, n, means, status)
    if (status /= 2) stop 5
    mu = 0.0_dp
    lmbda = 1.0_dp
    a = [1.5_dp, 2.0_dp, 3.0_dp]
    b = 4.0_dp
    call summary_normal_inverse_gamma_var(mu, lmbda, a, b, vx, vs2, status)
    if (status /= 0 .or. .not. all(ieee_is_nan(vs2(:2)))) stop 6
    if (vs2(3) /= 4.0_dp .or. any(vx /= [8.0_dp, 4.0_dp, 2.0_dp])) stop 7
    print '(a)', 'test_summary_batch_c_api passed'
end program test_summary_batch_c_api
