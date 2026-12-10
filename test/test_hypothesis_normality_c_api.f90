! SPDX-License-Identifier: MIT
program test_hypothesis_normality_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_goodness_of_fit, only : skewtest, kurtosistest, normaltest, jarque_bera, &
        shapiro, anderson, significance_result, shapiro_result, anderson_result
    use scifort_c_api_generated_hypothesis_normality
    implicit none
    real(c_double) :: x(32,2), statistic(2), pvalue(2)
    real(c_double), allocatable :: sample(:), critical(:, :), levels(:, :), params(:, :)
    integer(c_int) :: native_status(2), status, alternative, policy, family, interpolate, nlevels
    integer :: i, j
    character(len=9) :: alt
    character(len=8) :: dist
    type(significance_result) :: r
    type(shapiro_result) :: sr
    type(anderson_result) :: ar

    do i=1,32
        x(i,1) = 1.0_c_double+sin(real(i,c_double))**2+real(i,c_double)/10
    end do
    x(:,2) = x(:,1)**2
    do policy=0,1
        if (policy == 1) x(3,1) = ieee_value(0.0_c_double,ieee_quiet_nan)
        do alternative=0,2
            alt = 'two-sided'
            if (alternative == 1) alt = 'less'
            if (alternative == 2) alt = 'greater'
            call scifort_skewtest_slices_f64(32_c_int,2_c_int,x,alternative,policy, &
                statistic,pvalue,status)
            call success()
            do j=1,2
                call prepare(j,policy)
                r = skewtest(sample,alt)
                call check(statistic(j),r%statistic)
                call check(pvalue(j),r%pvalue)
            end do
            call scifort_kurtosistest_slices_f64(32_c_int,2_c_int,x,alternative,policy, &
                statistic,pvalue,status)
            call success()
            do j=1,2
                call prepare(j,policy)
                r = kurtosistest(sample,alt)
                call check(statistic(j),r%statistic)
                call check(pvalue(j),r%pvalue)
            end do
        end do
        call scifort_normaltest_slices_f64(32_c_int,2_c_int,x,policy,statistic,pvalue,status)
        call success()
        do j=1,2
            call prepare(j,policy)
            r = normaltest(sample)
            call check(statistic(j),r%statistic)
            call check(pvalue(j),r%pvalue)
        end do
        call scifort_jarque_bera_slices_f64(32_c_int,2_c_int,x,policy,statistic,pvalue,status)
        call success()
        do j=1,2
            call prepare(j,policy)
            r = jarque_bera(sample)
            call check(statistic(j),r%statistic)
            call check(pvalue(j),r%pvalue)
        end do
        call scifort_shapiro_slices_f64(32_c_int,2_c_int,x,policy,statistic,pvalue,native_status,status)
        call success()
        do j=1,2
            call prepare(j,policy)
            sr = shapiro(sample)
            call check(statistic(j),sr%statistic)
            call check(pvalue(j),sr%pvalue)
            if (native_status(j) /= sr%status) error stop 'Shapiro status'
        end do
        do family=0,4
            dist = 'norm'
            if (family == 1) dist = 'expon'
            if (family == 2) dist = 'logistic'
            if (family == 3) dist = 'gumbel_l'
            if (family == 4) dist = 'gumbel_r'
            nlevels = 5
            if (family == 2) nlevels = 6
            allocate(critical(nlevels,2),levels(nlevels,2),params(2,2))
            do interpolate=0,1
                call scifort_anderson_slices_f64(32_c_int,2_c_int,nlevels,2_c_int,x,family, &
                    interpolate,policy,statistic,pvalue,native_status,critical,levels,params,status)
                call success()
                do j=1,2
                    call prepare(j,policy)
                    ar = anderson(sample,trim(dist),interpolate == 1)
                    call check(statistic(j),ar%statistic)
                    call check(pvalue(j),ar%pvalue)
                    if (native_status(j) /= ar%status) error stop 'Anderson status'
                    do i=1,nlevels
                        call check(critical(i,j),ar%critical_values(i))
                        call check(levels(i,j),ar%significance_level(i))
                    end do
                    do i=1,2
                        call check(params(i,j),ar%fit_params(i))
                    end do
                end do
            end do
            deallocate(critical,levels,params)
        end do
    end do
    print '(a)', 'normality native/C: PASS'
contains
    subroutine prepare(column,nan_policy)
        integer, intent(in) :: column !! test batch column, 1 or 2
        integer, intent(in) :: nan_policy !! 0 propagate; 1 omit NaNs
        sample = x(:,column)
        if (nan_policy == 1) sample = pack(x(:,column),.not. ieee_is_nan(x(:,column)))
    end subroutine prepare
    subroutine success()
        if (status /= 0) error stop 'unexpected C call status'
    end subroutine success
    subroutine check(actual,expected)
        real(c_double), intent(in) :: actual !! C adapter result
        real(c_double), intent(in) :: expected !! direct native result
        if (ieee_is_nan(actual) .and. ieee_is_nan(expected)) return
        if (actual /= expected) error stop 'native/C disagreement'
    end subroutine check
end program test_hypothesis_normality_c_api
