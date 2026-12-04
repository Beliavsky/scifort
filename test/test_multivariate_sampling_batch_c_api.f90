! SPDX-License-Identifier: MIT
program test_multivariate_sampling_batch_c_api
    !! Check every new C sampler against a sequence of native single draws.
    use scifort_kinds, only : dp
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_random, only : rng_state, rng_seed, rng_get_state
    use scifort_rng_c_bridge, only : rng_store_c_state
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
    use scifort_c_api_generated_multivariate_sampling_batch
    use scifort_multivariate_sampling_batch_bridge, only : sample_dirichlet
    implicit none
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_alpha(3,2)
        real(dp) :: samples(3,2)
        real(dp) :: expected(3)

        a_alpha = reshape([ &
            2.0_dp, 3.0_dp, 4.0_dp, 2.0_dp, &
            3.0_dp, 4.0_dp], &
            shape(a_alpha))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_dirichlet_rvs_batch_f64( &
            3, 2, values, a_alpha, &
            samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call dirichlet_rvs( &
                state=native_state, &
                alpha=a_alpha(:,j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        integer :: a_n(2)
        real(dp) :: a_p(3,2)
        integer :: samples(3,2)
        integer :: expected(3)

        a_n = reshape([ &
            7, 7], &
            shape(a_n))
        a_p = reshape([ &
            0.2_dp, 0.3_dp, 0.5_dp, 0.2_dp, &
            0.3_dp, 0.5_dp], &
            shape(a_p))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_multinomial_rvs_batch_i32( &
            3, 2, values, a_p, &
            a_n, samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call multinomial_rvs( &
                state=native_state, &
                p=a_p(:,j), &
                n=a_n(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        integer :: a_m(3,2)
        integer :: a_n(2)
        integer :: samples(3,2)
        integer :: expected(3)

        a_m = reshape([ &
            4, 5, 6, 4, &
            5, 6], &
            shape(a_m))
        a_n = reshape([ &
            7, 7], &
            shape(a_n))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_multivariate_hypergeom_rvs_batch_i32( &
            3, 2, values, a_m, &
            a_n, samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call multivariate_hypergeom_rvs( &
                state=native_state, &
                m=a_m(:,j), &
                n=a_n(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        integer :: a_row(2,2)
        integer :: a_col(3,2)
        integer :: samples(2,3,2)
        integer :: expected(2,3)

        a_row = reshape([ &
            2, 3, 2, 3], &
            shape(a_row))
        a_col = reshape([ &
            1, 2, 2, 1, &
            2, 2], &
            shape(a_col))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_random_table_rvs_batch_i32( &
            2, 3, 2, values, &
            a_row, a_col, samples, draw_status, &
            status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call random_table_rvs( &
                state=native_state, &
                row=a_row(:,j), &
                col=a_col(:,j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_mu(3,2)
        real(dp) :: a_kappa(2)
        real(dp) :: samples(3,2)
        real(dp) :: expected(3)

        a_mu = reshape([ &
            0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
            0.0_dp, 1.0_dp], &
            shape(a_mu))
        a_kappa = reshape([ &
            2.0_dp, 2.0_dp], &
            shape(a_kappa))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_vonmises_fisher_rvs_batch_f64( &
            3, 2, values, a_mu, &
            a_kappa, samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call vonmises_fisher_rvs( &
                state=native_state, &
                mu=a_mu(:,j), &
                kappa=a_kappa(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_mean(2,2)
        real(dp) :: a_cov(2,2,2)
        real(dp) :: samples(2,2)
        real(dp) :: expected(2)

        a_mean = reshape([ &
            0.2_dp, -0.3_dp, 0.2_dp, -0.3_dp], &
            shape(a_mean))
        a_cov = reshape([ &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp, &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp], &
            shape(a_cov))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_multivariate_normal_rvs_batch_f64( &
            2, 2, values, a_mean, &
            a_cov, samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call multivariate_normal_rvs( &
                state=native_state, &
                mean=a_mean(:,j), &
                cov=a_cov(:,:,j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_loc(2,2)
        real(dp) :: a_shape(2,2,2)
        real(dp) :: a_df(2)
        real(dp) :: samples(2,2)
        real(dp) :: expected(2)

        a_loc = reshape([ &
            0.2_dp, -0.3_dp, 0.2_dp, -0.3_dp], &
            shape(a_loc))
        a_shape = reshape([ &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp, &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp], &
            shape(a_shape))
        a_df = reshape([ &
            5.0_dp, 5.0_dp], &
            shape(a_df))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_multivariate_t_rvs_batch_f64( &
            2, 2, values, a_loc, &
            a_shape, a_df, samples, draw_status, &
            status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call multivariate_t_rvs( &
                state=native_state, &
                loc=a_loc(:,j), &
                shape=a_shape(:,:,j), &
                df=a_df(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_df(2)
        real(dp) :: a_scale(2,2,2)
        real(dp) :: samples(2,2,2)
        real(dp) :: expected(2,2)

        a_df = reshape([ &
            5.0_dp, 5.0_dp], &
            shape(a_df))
        a_scale = reshape([ &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp, &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp], &
            shape(a_scale))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_wishart_rvs_batch_f64( &
            2, 2, values, a_scale, &
            a_df, samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call wishart_rvs( &
                state=native_state, &
                scale=a_scale(:,:,j), &
                df=a_df(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_df(2)
        real(dp) :: a_scale(2,2,2)
        real(dp) :: samples(2,2,2)
        real(dp) :: expected(2,2)

        a_df = reshape([ &
            5.0_dp, 5.0_dp], &
            shape(a_df))
        a_scale = reshape([ &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp, &
            2.0_dp, 0.3_dp, 0.3_dp, 1.0_dp], &
            shape(a_scale))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_invwishart_rvs_batch_f64( &
            2, 2, values, a_scale, &
            a_df, samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call invwishart_rvs( &
                state=native_state, &
                scale=a_scale(:,:,j), &
                df=a_df(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_mean(2,3,2)
        real(dp) :: a_rowcov(2,2,2)
        real(dp) :: a_colcov(3,3,2)
        real(dp) :: samples(2,3,2)
        real(dp) :: expected(2,3)

        a_mean = reshape([ &
            0.0_dp, 0.3_dp, 0.1_dp, 0.4_dp, &
            0.2_dp, 0.5_dp, 0.0_dp, 0.3_dp, &
            0.1_dp, 0.4_dp, 0.2_dp, 0.5_dp], &
            shape(a_mean))
        a_rowcov = reshape([ &
            1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
            shape(a_rowcov))
        a_colcov = reshape([ &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 1.0_dp], &
            shape(a_colcov))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_matrix_normal_rvs_batch_f64( &
            2, 3, 2, values, &
            a_mean, a_rowcov, a_colcov, samples, &
            draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call matrix_normal_rvs( &
                state=native_state, &
                mean=a_mean(:,:,j), &
                rowcov=a_rowcov(:,:,j), &
                colcov=a_colcov(:,:,j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: native_state
        integer(int64) :: values(6), expected_state(6)
        integer :: status, draw_status(2), expected_status, j
        real(dp) :: a_mean(2,3,2)
        real(dp) :: a_row_spread(2,2,2)
        real(dp) :: a_col_spread(3,3,2)
        real(dp) :: a_df(2)
        real(dp) :: samples(2,3,2)
        real(dp) :: expected(2,3)

        a_mean = reshape([ &
            0.0_dp, 0.3_dp, 0.1_dp, 0.4_dp, &
            0.2_dp, 0.5_dp, 0.0_dp, 0.3_dp, &
            0.1_dp, 0.4_dp, 0.2_dp, 0.5_dp], &
            shape(a_mean))
        a_row_spread = reshape([ &
            1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
            shape(a_row_spread))
        a_col_spread = reshape([ &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 1.0_dp], &
            shape(a_col_spread))
        a_df = reshape([ &
            5.0_dp, 5.0_dp], &
            shape(a_df))
        call rng_seed(native_state,12345_int64)
        call rng_store_c_state(native_state,values)
        call scifort_matrix_t_rvs_batch_f64( &
            2, 3, 2, values, &
            a_mean, a_row_spread, a_col_spread, a_df, &
            samples, draw_status, status)
        if (status /= 0) error stop 1
        do j = 1, 2
            call matrix_t_rvs( &
                state=native_state, &
                mean=a_mean(:,:,j), &
                row_spread=a_row_spread(:,:,j), &
                col_spread=a_col_spread(:,:,j), &
                df=a_df(j), &
                sample=expected, &
                status=expected_status)
            if (draw_status(j) /= expected_status) error stop 2
            if (any(samples(:,:,j) /= expected)) error stop 3
        end do
        call rng_get_state(native_state,expected_state)
        if (any(values /= expected_state)) error stop 4
    end block
    block
        type(rng_state) :: state
        integer(int64) :: before(6), after(6)
        real(dp) :: alpha(2,2), samples(3,2)
        integer :: status, draw_status(2)
        call rng_seed(state,12345_int64)
        call rng_get_state(state,before)
        alpha = 1.0_dp
        samples = 77.0_dp
        draw_status = 77
        call sample_dirichlet(state,alpha,samples,draw_status,status)
        if (status /= 1) error stop 5
        if (any(samples /= 77.0_dp) .or. any(draw_status /= 77)) error stop 6
        call rng_get_state(state,after)
        if (any(before /= after)) error stop 7
    end block
    print *, "Parameter-batched multivariate sampling C API tests passed."
end program test_multivariate_sampling_batch_c_api
