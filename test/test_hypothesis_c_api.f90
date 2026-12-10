! SPDX-License-Identifier: MIT
program test_hypothesis_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_hypothesis, only : ttest_1samp, ttest_ind, ttest_ind_from_stats, ttest_rel, &
        pearsonr, spearmanr, mannwhitneyu, ttest_result, correlation_test_result, mannwhitneyu_result
    use scifort_c_api_generated_hypothesis
    implicit none
    real(c_double) :: x(6,2), y(6,2), other(5,2), means(2), stds(2), null_mean(2)
    real(c_double) :: statistic(2), pvalue(2), df(2)
    integer(c_int) :: counts(2), status, code, flag
    integer :: i
    character(len=9) :: alternative
    type(ttest_result) :: t
    type(correlation_test_result) :: c
    type(mannwhitneyu_result) :: u

    x(:,1) = [1,2,2,4,8,16]
    y(:,1) = [3,-1,5,4,9,12]
    x(:,2) = -x(:,1)
    y(:,2) = y(:,1)+1
    other = y(1:5,:)
    null_mean = [3,2]
    means = [1,3]
    stds = [2,-3]
    counts = [5,8]
    do code=0,2
        alternative = 'two-sided'
        if (code == 1) alternative = 'less'
        if (code == 2) alternative = 'greater'
        call scifort_ttest_1samp_slices_f64(n_obs=6_c_int,n_slices=2_c_int,x=x, &
            popmean=null_mean,alternative_code=code,nan_policy=0_c_int, &
            statistic=statistic,pvalue=pvalue,df=df,status=status)
        call check_status()
        do i=1,2
            t = ttest_1samp(x(:,i),null_mean(i),alternative)
            call check_t(t,i)
        end do
        do flag=0,1
            call scifort_ttest_ind_slices_f64(n_x=6_c_int,n_y=5_c_int,n_slices=2_c_int, &
                x=x,y=other,alternative_code=code,equal_var=flag,nan_policy=0_c_int, &
                statistic=statistic,pvalue=pvalue,df=df,status=status)
            call check_status()
            do i=1,2
                t = ttest_ind(x(:,i),other(:,i),flag == 1,alternative)
                call check_t(t,i)
            end do
            call scifort_ttest_ind_from_stats_slices_f64(n_slices=2_c_int,mean1=means, &
                std1=stds,nobs1=counts,mean2=null_mean,std2=stds,nobs2=counts, &
                alternative_code=code,equal_var=flag,statistic=statistic,pvalue=pvalue,df=df,status=status)
            call check_status()
            do i=1,2
                t = ttest_ind_from_stats(means(i),stds(i),counts(i),null_mean(i),stds(i),counts(i), &
                    flag == 1,alternative)
                call check_t(t,i)
            end do
            call scifort_mannwhitneyu_slices_f64(n_x=6_c_int,n_y=5_c_int,n_slices=2_c_int, &
                x=x,y=other,alternative_code=code,use_continuity=flag,nan_policy=0_c_int, &
                statistic=statistic,pvalue=pvalue,status=status)
            call check_status()
            do i=1,2
                u = mannwhitneyu(x(:,i),other(:,i),alternative,flag == 1)
                call check(statistic(i),u%statistic)
                call check(pvalue(i),u%pvalue)
            end do
        end do
        call scifort_ttest_rel_slices_f64(n_obs=6_c_int,n_slices=2_c_int,x=x,y=y, &
            alternative_code=code,nan_policy=0_c_int,statistic=statistic,pvalue=pvalue,df=df,status=status)
        call check_status()
        do i=1,2
            t = ttest_rel(x(:,i),y(:,i),alternative)
            call check_t(t,i)
        end do
        call scifort_pearsonr_slices_f64(n_obs=6_c_int,n_slices=2_c_int,x=x,y=y, &
            alternative_code=code,nan_policy=0_c_int,statistic=statistic,pvalue=pvalue,status=status)
        call check_status()
        do i=1,2
            c = pearsonr(x(:,i),y(:,i),alternative)
            call check(statistic(i),c%statistic)
            call check(pvalue(i),c%pvalue)
        end do
        call scifort_spearmanr_slices_f64(n_obs=6_c_int,n_slices=2_c_int,x=x,y=y, &
            alternative_code=code,nan_policy=0_c_int,statistic=statistic,pvalue=pvalue,status=status)
        call check_status()
        do i=1,2
            c = spearmanr(x(:,i),y(:,i),alternative)
            call check(statistic(i),c%statistic)
            call check(pvalue(i),c%pvalue)
        end do
    end do
    statistic = 91
    pvalue = 92
    df = 93
    call scifort_ttest_ind_slices_f64(n_x=6_c_int,n_y=5_c_int,n_slices=2_c_int, &
        x=x,y=other,alternative_code=0_c_int,equal_var=8_c_int,nan_policy=0_c_int, &
        statistic=statistic,pvalue=pvalue,df=df,status=status)
    if (status /= 1 .or. any(statistic /= 91) .or. any(pvalue /= 92) .or. any(df /= 93)) error stop 1
    print *, 'hypothesis C API: PASS'
contains
    subroutine check_status()
        if (status /= 0) error stop 'unexpected hypothesis status'
    end subroutine check_status

    subroutine check_t(expected,i)
        type(ttest_result), intent(in) :: expected !! native reference result
        integer, intent(in) :: i !! result column, 1 or 2
        call check(statistic(i),expected%statistic)
        call check(pvalue(i),expected%pvalue)
        call check(df(i),expected%df)
    end subroutine check_t

    subroutine check(actual,expected)
        real(dp), intent(in) :: actual !! adapter result
        real(dp), intent(in) :: expected !! native reference result
        if (ieee_is_nan(expected)) then
            if (.not. ieee_is_nan(actual)) error stop 'expected NaN'
        else
            if (actual /= expected) error stop 'native/C mismatch'
        end if
    end subroutine check
end program test_hypothesis_c_api
