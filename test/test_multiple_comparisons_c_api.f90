! SPDX-License-Identifier: MIT
program test_multiple_comparisons_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_hypothesis_extended, only : sample_group
    use scifort_multiple_comparisons
    use scifort_c_api_generated_multiple_comparisons
    implicit none
    type(sample_group) :: groups(2)
    type(alexandergovern_result) :: ag
    type(tukey_hsd_result) :: tukey
    type(dunnett_result) :: dun
    type(poisson_means_test_result) :: pois
    type(matrix_confidence_interval) :: matrix_ci
    type(vector_confidence_interval) :: vector_ci
    real(c_double) :: values(7,1), control(3,1), scalar(1), probability(1)
    real(c_double) :: statistic(2,2,1), pvalue(2,2,1), df(2,2,1), stand_err(2,2,1)
    real(c_double) :: low(2,2,1), high(2,2,1), dstat(2,1), dpval(2,1), rho(2,2,1)
    real(c_double) :: means(2,1), pooled_std(1), control_mean(1), dlow(2,1), dhigh(2,1)
    integer(c_int) :: lengths(2), sizes(2,1), residual_df(1), control_size(1), native_status(1), status

    values(:,1) = [1.0_dp,2.0_dp,4.0_dp,5.0_dp,3.0_dp,4.0_dp,8.0_dp]
    control(:,1) = [2.0_dp,3.0_dp,5.0_dp]
    lengths = [4_c_int,3_c_int]
    groups(1)%values = values(1:4,1)
    groups(2)%values = values(5:7,1)
    ag = alexandergovern(groups)
    call scifort_alexandergovern_slices_f64(7_c_int,2_c_int,1_c_int,values,lengths,0_c_int, &
        scalar,probability,native_status,status)
    call check_status()
    call same(scalar,[ag%statistic])
    call same(probability,[ag%pvalue])

    tukey = tukey_hsd(groups)
    call scifort_tukey_hsd_slices_f64(7_c_int,2_c_int,1_c_int,values,lengths,1_c_int,0_c_int, &
        statistic,pvalue,df,stand_err,native_status,status)
    call check_status()
    call same(reshape(statistic,[4]),reshape(tukey%statistic,[4]))
    call same(reshape(pvalue,[4]),reshape(tukey%pvalue,[4]))
    call same(reshape(df,[4]),reshape(tukey%df,[4]))
    call same(reshape(stand_err,[4]),reshape(tukey%stand_err,[4]))
    matrix_ci = tukey%confidence_interval()
    call scifort_tukey_hsd_confidence_interval_slices_f64(2_c_int,1_c_int,statistic,df,stand_err, &
        0.95_c_double,low,high,native_status,status)
    call check_status()
    call same(reshape(low,[4]),reshape(matrix_ci%low,[4]))
    call same(reshape(high,[4]),reshape(matrix_ci%high,[4]))

    dun = dunnett(groups,control(:,1),maxpts=100)
    call scifort_dunnett_slices_f64(7_c_int,2_c_int,1_c_int,3_c_int,values,lengths,control,0_c_int, &
        100_c_int,0_c_int,dstat,dpval,rho,means,sizes,residual_df,control_size,pooled_std,control_mean, &
        native_status,status)
    call check_status()
    call same(dstat(:,1),dun%statistic)
    call same(dpval(:,1),dun%pvalue)
    call same(reshape(rho,[4]),reshape(dun%rho,[4]))
    call same(means(:,1),dun%mean_samples)
    call same(pooled_std,[dun%std])
    call same(control_mean,[dun%mean_control])
    if (any(sizes(:,1) /= dun%n_samples) .or. residual_df(1) /= dun%df .or. &
            control_size(1) /= dun%n_control) error stop 'integer result mismatch'
    vector_ci = dun%confidence_interval(maxpts=100)
    call scifort_dunnett_confidence_interval_slices_f64(2_c_int,1_c_int,dstat,rho,means,sizes, &
        residual_df,control_size,pooled_std,control_mean,0_c_int,0.95_c_double,100_c_int, &
        dlow,dhigh,native_status,status)
    call check_status()
    call same(dlow(:,1),vector_ci%low)
    call same(dhigh(:,1),vector_ci%high)

    pois = poisson_means_test(2,3.0_dp,1,2.0_dp)
    call scifort_poisson_means_test_slices_f64(1_c_int,[2_c_int],[3.0_c_double],[1_c_int], &
        [2.0_c_double],[0.0_c_double],0_c_int,scalar,probability,native_status,status)
    call check_status()
    call same(scalar,[pois%statistic])
    call same(probability,[pois%pvalue])
    print '(a)', 'multiple native/C agreement: PASS'
contains
    subroutine check_status()
        if (status /= 0 .or. any(native_status /= 0)) error stop 'unexpected status'
    end subroutine check_status

    subroutine same(actual,expected)
        !! n=size(actual)=size(expected)>=0; empty comparisons succeed.
        real(dp), intent(in) :: actual(:) !! shape (n); C adapter results
        real(dp), intent(in) :: expected(:) !! shape (n); native results
        if (size(actual) /= size(expected)) error stop 'shape mismatch'
        if (.not. all(actual == expected .or. (ieee_is_nan(actual) .and. ieee_is_nan(expected)))) &
            error stop 'numerical mismatch'
    end subroutine same
end program test_multiple_comparisons_c_api
