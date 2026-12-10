! SPDX-License-Identifier: MIT
program test_descriptive_c_api
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_descriptive_lowrank, only : sem, variation, iqr, &
        median_abs_deviation, moment, skew, kurtosis, gmean, hmean, pmean
    use scifort_c_api_generated_descriptive_slices
    use scifort_descriptive_standardize_engine, only : zscore_all_assumed_rank, &
        gzscore_all_assumed_rank, zmap_all_assumed_rank, gstd_vector_core
    use scifort_descriptive_trimmed_engine, only : trimmed_stat_vector, &
        trimmed_kind_mean, trimmed_kind_var, trimmed_kind_std, trimmed_kind_sem, &
        trimmed_kind_min, trimmed_kind_max
    use scifort_descriptive_proportion_trim_engine, only : trim_mean_vector
    implicit none
    real(dp) :: x(4,2), value(2), expected(2), nan, weights(4,2)
    integer :: i, status
    real(dp) :: standardized(4,2), comparison(3,2)
    real(dp), allocatable :: column(:)
    integer, allocatable :: dims(:)
    logical :: ok

    x = reshape([1.0_dp,2.0_dp,4.0_dp,8.0_dp,3.0_dp,6.0_dp,7.0_dp,11.0_dp],[4,2])
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    expected = [(sem(x(:,i),ddof=1),i=1,2)]
    call scifort_descriptive_sem_slices_f64(4,2,x,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(variation(x(:,i),ddof=0),i=1,2)]
    call scifort_descriptive_variation_slices_f64(4,2,x,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(iqr(x(:,i),rng=[10.0_dp,90.0_dp],scale=2.0_dp),i=1,2)]
    call scifort_descriptive_iqr_slices_f64(4,2,x,10.0_dp,90.0_dp,2.0_dp,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(median_abs_deviation(x(:,i),scale=2.0_dp),i=1,2)]
    call scifort_descriptive_median_abs_deviation_slices_f64(4,2,x,2.0_dp,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(moment(x(:,i),order=3,center=2.0_dp),i=1,2)]
    call scifort_descriptive_moment_slices_f64(4,2,x,3,1,2.0_dp,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(skew(x(:,i),bias=.false.),i=1,2)]
    call scifort_descriptive_skew_slices_f64(4,2,x,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(kurtosis(x(:,i),fisher=.false.,bias=.false.),i=1,2)]
    call scifort_descriptive_kurtosis_slices_f64(4,2,x,0,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    weights = reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp],[4,2])
    expected = [(gmean(x(:,i),weights=weights(:,i)),i=1,2)]
    call scifort_descriptive_gmean_slices_f64(4,2,x,weights,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(hmean(x(:,i),weights=weights(:,i)),i=1,2)]
    call scifort_descriptive_hmean_slices_f64(4,2,x,weights,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(pmean(x(:,i),2.0_dp,weights=weights(:,i)),i=1,2)]
    call scifort_descriptive_pmean_slices_f64(4,2,x,weights,1,2.0_dp,0,value,status)
    call check(status == 0 .and. all(value == expected))
    call scifort_descriptive_zscore_slices_f64(4,2,x,0,0,standardized,status)
    call check(status == 0)
    do i=1,2
        call zscore_all_assumed_rank(x(:,i),0,'propagate',column,dims,ok)
        call check(ok .and. all(standardized(:,i) == column))
    end do
    call scifort_descriptive_gzscore_slices_f64(4,2,x,1,0,standardized,status)
    call check(status == 0)
    do i=1,2
        call gzscore_all_assumed_rank(x(:,i),1,'propagate',column,dims,ok)
        call check(ok .and. all(standardized(:,i) == column))
    end do
    comparison = x(1:3,:)
    call scifort_descriptive_zmap_slices_f64(4,2,3,x,comparison,0,0,standardized,status)
    call check(status == 0)
    do i=1,2
        call zmap_all_assumed_rank(x(:,i),comparison(:,i),0,'propagate',column,dims,ok)
        call check(ok .and. all(standardized(:,i) == column))
    end do
    expected = [(gstd_vector_core(x(:,i),1,'propagate'),i=1,2)]
    call scifort_descriptive_gstd_slices_f64(4,2,x,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trim_mean_vector(x(:,i),0.25_dp,'propagate'),i=1,2)]
    call scifort_descriptive_trim_mean_slices_f64(4,2,x,0.25_dp,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trimmed_stat_vector(x(:,i),trimmed_kind_mean, &
        2.0_dp,8.0_dp,[.true.,.false.],0,'propagate'),i=1,2)]
    call scifort_descriptive_tmean_slices_f64(4,2,x,1,2.0_dp,1,8.0_dp,1,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trimmed_stat_vector(x(:,i),trimmed_kind_var, &
        2.0_dp,8.0_dp,[.true.,.true.],1,'propagate'),i=1,2)]
    call scifort_descriptive_tvar_slices_f64(4,2,x,1,2.0_dp,1,8.0_dp,1,1,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trimmed_stat_vector(x(:,i),trimmed_kind_std, &
        2.0_dp,8.0_dp,[.true.,.true.],0,'propagate'),i=1,2)]
    call scifort_descriptive_tstd_slices_f64(4,2,x,1,2.0_dp,1,8.0_dp,1,1,0,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trimmed_stat_vector(x(:,i),trimmed_kind_sem, &
        2.0_dp,8.0_dp,[.true.,.true.],1,'propagate'),i=1,2)]
    call scifort_descriptive_tsem_slices_f64(4,2,x,1,2.0_dp,1,8.0_dp,1,1,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trimmed_stat_vector(x(:,i),trimmed_kind_min, &
        lower_limit=2.0_dp,inclusive=[.true.,.true.]),i=1,2)]
    call scifort_descriptive_tmin_slices_f64(4,2,x,1,2.0_dp,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(trimmed_stat_vector(x(:,i),trimmed_kind_max, &
        upper_limit=8.0_dp,inclusive=[.true.,.true.]),i=1,2)]
    call scifort_descriptive_tmax_slices_f64(4,2,x,1,8.0_dp,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    x(1,2) = nan
    value = 91.0_dp
    call scifort_descriptive_sem_slices_f64(4,2,x,1,2,value,status)
    call check(status == 2 .and. all(value == 91.0_dp))
    expected = [(sem(x(:,i),ddof=1,nan_policy='omit'),i=1,2)]
    call scifort_descriptive_sem_slices_f64(4,2,x,1,1,value,status)
    call check(status == 0 .and. all(value == expected))
    value = 92.0_dp
    call scifort_descriptive_skew_slices_f64(4,2,x,2,0,value,status)
    call check(status == 1 .and. all(value == 92.0_dp))
    print '(a)', 'test_descriptive_c_api: PASS'
contains
    subroutine check(ok)
        logical, intent(in) :: ok !! assertion result
        if (.not. ok) error stop 'descriptive native/C agreement'
    end subroutine check
end program test_descriptive_c_api
