! SPDX-License-Identifier: MIT
program test_contingency_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_contingency_meta, only : binomtest, barnard_exact, boschloo_exact, odds_ratio, &
        relative_risk, association, margins, combine_pvalues, false_discovery_control, &
        binomtest_result, exact_2x2_result, odds_ratio_result, relative_risk_result, &
        combined_pvalue_result, confidence_interval
    use scifort_c_api_generated_contingency
    implicit none
    integer(c_int) :: k(1),n(1),ec(1),et(1),cc(1),ct(1),table(2,2,1)
    integer(c_int) :: native_status(1),status,rows_int(2,1),cols_int(2,1)
    real(dp) :: p(1),ps(3,1),weights(3,1),values(2,2,1)
    real(dp) :: statistic(1),pvalue(1),low(1),high(1),risk(1),row_sums(2,1),column_sums(2,1)
    real(dp) :: adjusted(3,1)
    integer, allocatable :: mi0(:,:),mi1(:,:)
    real(dp), allocatable :: mr0(:,:),mr1(:,:),expected(:)
    type(binomtest_result) :: br
    type(exact_2x2_result) :: er
    type(odds_ratio_result) :: orr
    type(relative_risk_result) :: rr
    type(combined_pvalue_result) :: cp
    type(confidence_interval) :: ci
    k = 3
    n = 10
    ec = 3
    et = 10
    cc = 2
    ct = 12
    p = 0.4_dp
    ps(:,1) = [0.01_dp,0.2_dp,0.05_dp]
    weights(:,1) = [1.0_dp,2.0_dp,1.0_dp]
    table(:,:,1) = reshape([1,3,2,4],[2,2])
    values = real(table,dp)
    call scifort_binomtest_slices_f64( &
        1, k, n, p, 0, statistic, &
        pvalue, native_status, status)
    call check(status == 0,"transport binomtest")
    br = binomtest(k(1),n(1),p(1))
    call same(statistic(1),br%statistic,"binomtest statistic")
    call same(pvalue(1),br%pvalue,"binomtest pvalue")
    call check(native_status(1) == 0,"numerical status binomtest")
    call scifort_binomtest_proportion_ci_slices_f64( &
        1, k, n, 0, 0.9_dp, 0, &
        low, high, native_status, status)
    call check(status == 0,"transport binomtest_proportion_ci")
    br = binomtest(k(1),n(1))
    ci = br%proportion_ci(0.9_dp,"exact")
    call same(low(1),ci%low,"binomtest_proportion_ci low")
    call same(high(1),ci%high,"binomtest_proportion_ci high")
    call check(native_status(1) == 0,"numerical status binomtest_proportion_ci")
    call scifort_barnard_exact_slices_f64( &
        2, 2, 1, table, 0, 1, &
        8, statistic, pvalue, native_status, status)
    call check(status == 0,"transport barnard_exact")
    er = barnard_exact(table(:,:,1),pooled=.true.,n=8)
    call same(statistic(1),er%statistic,"barnard_exact statistic")
    call same(pvalue(1),er%pvalue,"barnard_exact pvalue")
    call check(native_status(1) == 0,"numerical status barnard_exact")
    call scifort_boschloo_exact_slices_f64( &
        2, 2, 1, table, 0, 8, &
        statistic, pvalue, native_status, status)
    call check(status == 0,"transport boschloo_exact")
    er = boschloo_exact(table(:,:,1),n=8)
    call same(statistic(1),er%statistic,"boschloo_exact statistic")
    call same(pvalue(1),er%pvalue,"boschloo_exact pvalue")
    call check(native_status(1) == 0,"numerical status boschloo_exact")
    call scifort_odds_ratio_slices_f64( &
        2, 2, 1, table, 1, statistic, &
        native_status, status)
    call check(status == 0,"transport odds_ratio")
    orr = odds_ratio(table(:,:,1),"sample")
    call same(statistic(1),orr%statistic,"odds_ratio statistic")
    call check(native_status(1) == 0,"numerical status odds_ratio")
    call scifort_odds_ratio_confidence_interval_slices_f64( &
        2, 2, 1, table, 1, 0.9_dp, &
        0, low, high, native_status, status)
    call check(status == 0,"transport odds_ratio_confidence_interval")
    orr = odds_ratio(table(:,:,1),"sample")
    ci = orr%confidence_interval(0.9_dp)
    call same(low(1),ci%low,"odds_ratio_confidence_interval low")
    call same(high(1),ci%high,"odds_ratio_confidence_interval high")
    call check(native_status(1) == 0,"numerical status odds_ratio_confidence_interval")
    call scifort_relative_risk_slices_f64( &
        1, ec, et, cc, ct, risk, &
        native_status, status)
    call check(status == 0,"transport relative_risk")
    rr = relative_risk(ec(1),et(1),cc(1),ct(1))
    call same(risk(1),rr%relative_risk,"relative_risk relative_risk")
    call check(native_status(1) == 0,"numerical status relative_risk")
    call scifort_relative_risk_confidence_interval_slices_f64( &
        1, ec, et, cc, ct, 0.9_dp, &
        low, high, native_status, status)
    call check(status == 0,"transport relative_risk_confidence_interval")
    rr = relative_risk(ec(1),et(1),cc(1),ct(1))
    ci = rr%confidence_interval(0.9_dp)
    call same(low(1),ci%low,"relative_risk_confidence_interval low")
    call same(high(1),ci%high,"relative_risk_confidence_interval high")
    call check(native_status(1) == 0,"numerical status relative_risk_confidence_interval")
    call scifort_association_slices_f64( &
        2, 2, 1, table, 0, 0, &
        1.0_dp, statistic, native_status, status)
    call check(status == 0,"transport association")
    call same(statistic(1),association(table(:,:,1)),"association")
    call check(native_status(1) == 0,"numerical status association")
    call scifort_margins_real_slices_f64( &
        2, 2, 1, values, row_sums, column_sums, &
        status)
    call check(status == 0,"transport margins_real")
    call margins(values(:,:,1),mr0,mr1)
    call check(all(row_sums(:,1) == mr0(:,1)),"native margins_real row_sums")
    call check(all(column_sums(:,1) == mr1(1,:)),"native margins_real column_sums")
    call scifort_margins_integer_slices_f64( &
        2, 2, 1, table, rows_int, cols_int, &
        status)
    call check(status == 0,"transport margins_integer")
    call margins(table(:,:,1),mi0,mi1)
    call check(all(rows_int(:,1) == mi0(:,1)),"native margins_integer row_sums")
    call check(all(cols_int(:,1) == mi1(1,:)),"native margins_integer column_sums")
    call scifort_combine_pvalues_slices_f64( &
        3, 1, ps, weights, 1, 4, &
        0, statistic, pvalue, native_status, status)
    call check(status == 0,"transport combine_pvalues")
    cp = combine_pvalues(ps(:,1),"stouffer",weights(:,1))
    call same(statistic(1),cp%statistic,"combine_pvalues statistic")
    call same(pvalue(1),cp%pvalue,"combine_pvalues pvalue")
    call check(native_status(1) == 0,"numerical status combine_pvalues")
    call scifort_false_discovery_control_slices_f64( &
        3, 1, ps, 1, 0, adjusted, &
        native_status, status)
    call check(status == 0,"transport false_discovery_control")
    expected = false_discovery_control(ps(:,1),"by")
    call check(all(adjusted(:,1) == expected),"native FDR")
    call check(native_status(1) == 0,"numerical status false_discovery_control")
    print '(a)', 'contingency native/C agreement: PASS'
contains
    subroutine same(a,b,label)
        real(dp), intent(in) :: a !! adapter estimate
        real(dp), intent(in) :: b !! native estimate
        character(len=*), intent(in) :: label !! comparison description
        if (ieee_is_nan(a) .and. ieee_is_nan(b)) return
        call check(a == b,label)
    end subroutine same
    subroutine check(condition,label)
        logical, intent(in) :: condition !! assertion to verify
        character(len=*), intent(in) :: label !! assertion label
        if (.not. condition) then
            print *, 'FAIL ',label
            error stop 1
        end if
    end subroutine check
end program test_contingency_c_api
