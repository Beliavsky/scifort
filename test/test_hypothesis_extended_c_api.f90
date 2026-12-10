! SPDX-License-Identifier: MIT
program test_hypothesis_extended_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_hypothesis_extended, only : ranksums, wilcoxon, chisquare, power_divergence, &
        fisher_exact, chi2_contingency, ranksums_result, wilcoxon_result, power_divergence_result, &
        fisher_exact_result, chi2_contingency_result
    use scifort_c_api_generated_hypothesis_extended
    implicit none
    real(c_double) :: x(5,2), y(5,2), obs(6,2), expf(6,2), tables(2,2,2), expected(2,2,2)
    real(c_double) :: statistic(2), pvalue(2), zstatistic(2)
    integer(c_int) :: counts(2,2,2), dof(2), status, code, zero, method, flag
    integer :: i
    character(len=9) :: alternative
    character(len=6) :: zero_name
    character(len=11) :: method_name
    type(ranksums_result) :: rank_result
    type(wilcoxon_result) :: signed_result
    type(power_divergence_result) :: frequency_result
    type(fisher_exact_result) :: exact_result
    type(chi2_contingency_result) :: table_result

    x(:,1) = [1,3,5,7,9]
    x(:,2) = -x(:,1)
    y = sin(x)
    obs(:,1) = [16,18,16,14,12,12]
    expf(:,1) = [16,16,16,16,16,8]
    obs(:,2) = 2*obs(:,1)
    expf(:,2) = 2*expf(:,1)
    counts(:,:,1) = reshape([6,1,2,4],[2,2])
    counts(:,:,2) = reshape([12,3,5,9],[2,2])
    tables = real(counts,c_double)
    do code=0,2
        alternative = 'two-sided'
        if (code == 1) alternative = 'less'
        if (code == 2) alternative = 'greater'
        call scifort_ranksums_slices_f64(5_c_int,5_c_int,2_c_int,x,y,code,0_c_int, &
            statistic,pvalue,status)
        call success()
        do i=1,2
            rank_result = ranksums(x(:,i),y(:,i),alternative)
            call check(statistic(i),rank_result%statistic)
            call check(pvalue(i),rank_result%pvalue)
        end do
        do zero=0,2
            zero_name = 'wilcox'
            if (zero == 1) zero_name = 'pratt'
            if (zero == 2) zero_name = 'zsplit'
            do method=0,3
                method_name = 'auto'
                if (method == 1) method_name = 'exact'
                if (method == 2) method_name = 'asymptotic'
                if (method == 3) method_name = 'permutation'
                call scifort_wilcoxon_slices_f64(5_c_int,2_c_int,x,y,1_c_int,zero,0_c_int,code, &
                    method,0_c_int,statistic,pvalue,zstatistic,status)
                call success()
                do i=1,2
                    signed_result = wilcoxon(x(:,i),y(:,i),zero_name,.false.,alternative,method_name)
                    call check(statistic(i),signed_result%statistic)
                    call check(pvalue(i),signed_result%pvalue)
                    call check(zstatistic(i),signed_result%zstatistic)
                end do
            end do
        end do
        call scifort_fisher_exact_slices_f64(2_c_int,2_c_int,2_c_int,counts,code,statistic,pvalue,status)
        call success()
        do i=1,2
            exact_result = fisher_exact(counts(:,:,i),alternative)
            call check(statistic(i),exact_result%statistic)
            call check(pvalue(i),exact_result%pvalue)
        end do
    end do
    do flag=0,1
        call scifort_chisquare_slices_f64(6_c_int,2_c_int,obs,expf,flag,0_c_int,0_c_int, &
            statistic,pvalue,status)
        call success()
        do i=1,2
            if (flag == 1) then
                frequency_result = chisquare(obs(:,i),expf(:,i))
            else
                frequency_result = chisquare(obs(:,i))
            end if
            call check(statistic(i),frequency_result%statistic)
            call check(pvalue(i),frequency_result%pvalue)
        end do
        call scifort_power_divergence_slices_f64(6_c_int,2_c_int,obs,expf,flag,-1_c_int,0.0_c_double, &
            0_c_int,statistic,pvalue,status)
        call success()
        do i=1,2
            if (flag == 1) then
                frequency_result = power_divergence(obs(:,i),expf(:,i),ddof=-1,lambda_=0.0_dp)
            else
                frequency_result = power_divergence(obs(:,i),ddof=-1,lambda_=0.0_dp)
            end if
            call check(statistic(i),frequency_result%statistic)
            call check(pvalue(i),frequency_result%pvalue)
        end do
        call scifort_chi2_contingency_slices_f64(2_c_int,2_c_int,2_c_int,tables,flag,1.0_c_double, &
            statistic,pvalue,dof,expected,status)
        call success()
        do i=1,2
            table_result = chi2_contingency(tables(:,:,i),flag == 1)
            call check(statistic(i),table_result%statistic)
            call check(pvalue(i),table_result%pvalue)
            if (dof(i) /= table_result%dof) error stop 'dof mismatch'
            if (any(expected(:,:,i) /= table_result%expected_freq)) error stop 'expected table mismatch'
        end do
    end do
    statistic = 91
    pvalue = 92
    dof = 93
    expected = 94
    call scifort_chi2_contingency_slices_f64(2_c_int,2_c_int,2_c_int,tables,8_c_int,1.0_c_double, &
        statistic,pvalue,dof,expected,status)
    if (status /= 1 .or. any(statistic /= 91) .or. any(pvalue /= 92) .or. &
        any(dof /= 93) .or. any(expected /= 94)) error stop 'error changed outputs'
    print *, 'extended hypothesis native/C: PASS'
contains
    subroutine success()
        if (status /= 0) error stop 'unexpected extended hypothesis status'
    end subroutine success

    subroutine check(actual,reference)
        real(dp), intent(in) :: actual !! C adapter result
        real(dp), intent(in) :: reference !! native reference value
        if (ieee_is_nan(reference)) then
            if (.not. ieee_is_nan(actual)) error stop 'expected numerical NaN'
        else
            if (actual /= reference) error stop 'native/C difference'
        end if
    end subroutine check
end program test_hypothesis_extended_c_api
