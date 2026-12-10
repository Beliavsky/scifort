! SPDX-License-Identifier: MIT
program test_association_c_api
    use, intrinsic :: iso_c_binding, only : c_int, c_int64_t, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_random, only : rng_seed, rng_state, rng_get_state
    use scifort_association_extended, only : kendalltau, weightedtau, pointbiserialr, &
        linregress, theilslopes, siegelslopes, brunnermunzel, somersd, spearmanrho, &
        chatterjeexi, page_trend_test, association_result, linregress_result, &
        theilslopes_result, siegelslopes_result, somersd_result, page_trend_result
    use scifort_c_api_generated_association
    implicit none
    real(dp) :: x(5,1), y(5,1), importance(5,1), table(2,3,1), data(3,3,1)
    integer(c_int) :: status, predicted_ranks(3)
    integer(c_int64_t) :: state(6), expected_state(6)
    type(rng_state) :: native
    type(association_result) :: ar
    type(linregress_result) :: lr
    type(theilslopes_result) :: tr
    type(siegelslopes_result) :: sr
    type(somersd_result) :: sd
    type(page_trend_result) :: pr
    real(dp) :: correlation(1)
    real(dp) :: high_slope(1)
    real(dp) :: intercept(1)
    real(dp) :: intercept_stderr(1)
    real(dp) :: low_slope(1)
    integer(c_int) :: native_status(1)
    real(dp) :: pvalue(1)
    real(dp) :: rvalue(1)
    real(dp) :: slope(1)
    real(dp) :: statistic(1)
    real(dp) :: stderr(1)
    integer(c_int) :: used_method(1)
    x(:,1) = [1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp]
    y(:,1) = [3.0_dp,1.0_dp,5.0_dp,2.0_dp,4.0_dp]
    importance(:,1) = [4.0_dp,1.0_dp,3.0_dp,0.0_dp,2.0_dp]
    table(:,:,1) = reshape([3.0_dp,1.0_dp,1.0_dp,3.0_dp,0.0_dp,2.0_dp],[2,3])
    data(:,:,1) = reshape([3.0_dp,2.0_dp,1.0_dp,1.0_dp,3.0_dp,2.0_dp,2.0_dp,1.0_dp,3.0_dp],[3,3])
    predicted_ranks = [1,2,3]
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_kendalltau_slices_f64( &
        5, 1, x, y, 2, 0, &
        0, 0, statistic, pvalue, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport kendalltau")
    call rng_seed(native,77)
    ar = kendalltau(x(:,1),y(:,1),"asymptotic")
    call same(statistic(1),ar%statistic,"kendalltau statistic")
    call same(pvalue(1),ar%pvalue,"kendalltau pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream kendalltau")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_weightedtau_slices_f64( &
        5, 1, x, y, importance, 3, &
        0, 1, 0, statistic, pvalue, native_status, &
        status)
    call check(status == 0 .and. native_status(1) == 0,"transport weightedtau")
    call rng_seed(native,77)
    ar = weightedtau(x(:,1),y(:,1),importance(:,1))
    call same(statistic(1),ar%statistic,"weightedtau statistic")
    call same(pvalue(1),ar%pvalue,"weightedtau pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream weightedtau")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_pointbiserialr_slices_f64( &
        5, 1, x, y, 0, statistic, &
        pvalue, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport pointbiserialr")
    call rng_seed(native,77)
    ar = pointbiserialr(x(:,1),y(:,1))
    call same(statistic(1),ar%statistic,"pointbiserialr statistic")
    call same(pvalue(1),ar%pvalue,"pointbiserialr pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream pointbiserialr")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_linregress_slices_f64( &
        5, 1, x, y, 0, 0, &
        slope, intercept, rvalue, pvalue, stderr, intercept_stderr, &
        native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport linregress")
    call rng_seed(native,77)
    lr = linregress(x(:,1),y(:,1))
    call same(slope(1),lr%slope,"linregress slope")
    call same(intercept(1),lr%intercept,"linregress intercept")
    call same(rvalue(1),lr%rvalue,"linregress rvalue")
    call same(pvalue(1),lr%pvalue,"linregress pvalue")
    call same(stderr(1),lr%stderr,"linregress stderr")
    call same(intercept_stderr(1),lr%intercept_stderr,"linregress intercept_stderr")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream linregress")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_theilslopes_slices_f64( &
        5, 1, x, y, 0.9_dp, 1, &
        0, slope, intercept, low_slope, high_slope, native_status, &
        status)
    call check(status == 0 .and. native_status(1) == 0,"transport theilslopes")
    call rng_seed(native,77)
    tr = theilslopes(y(:,1),x(:,1),0.9_dp,"joint")
    call same(slope(1),tr%slope,"theilslopes slope")
    call same(intercept(1),tr%intercept,"theilslopes intercept")
    call same(low_slope(1),tr%low_slope,"theilslopes low_slope")
    call same(high_slope(1),tr%high_slope,"theilslopes high_slope")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream theilslopes")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_siegelslopes_slices_f64( &
        5, 1, x, y, 1, 0, &
        slope, intercept, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport siegelslopes")
    call rng_seed(native,77)
    sr = siegelslopes(y(:,1),x(:,1),"separate")
    call same(slope(1),sr%slope,"siegelslopes slope")
    call same(intercept(1),sr%intercept,"siegelslopes intercept")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream siegelslopes")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_brunnermunzel_slices_f64( &
        5, 5, 1, x, y, 0, &
        0, 0, statistic, pvalue, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport brunnermunzel")
    call rng_seed(native,77)
    ar = brunnermunzel(x(:,1),y(:,1))
    call same(statistic(1),ar%statistic,"brunnermunzel statistic")
    call same(pvalue(1),ar%pvalue,"brunnermunzel pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream brunnermunzel")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_somersd_slices_f64( &
        5, 1, x, y, 0, 0, &
        statistic, pvalue, correlation, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport somersd")
    call rng_seed(native,77)
    sd = somersd(x(:,1),y(:,1))
    call same(statistic(1),sd%statistic,"somersd statistic")
    call same(pvalue(1),sd%pvalue,"somersd pvalue")
    call same(correlation(1),sd%correlation,"somersd correlation")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream somersd")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_somersd_table_slices_f64( &
        2, 3, 1, table, 0, 0, &
        statistic, pvalue, correlation, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport somersd_table")
    call rng_seed(native,77)
    sd = somersd(table(:,:,1))
    call same(statistic(1),sd%statistic,"somersd_table statistic")
    call same(pvalue(1),sd%pvalue,"somersd_table pvalue")
    call same(correlation(1),sd%correlation,"somersd_table correlation")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream somersd_table")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_spearmanrho_slices_f64( &
        5, 1, x, y, 0, 0, &
        statistic, pvalue, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport spearmanrho")
    call rng_seed(native,77)
    ar = spearmanrho(x(:,1),y(:,1))
    call same(statistic(1),ar%statistic,"spearmanrho statistic")
    call same(pvalue(1),ar%pvalue,"spearmanrho pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream spearmanrho")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_spearmanrho_random_slices_f64( &
        5, 1, x, y, state, 1, &
        0, 7, 0, statistic, pvalue, native_status, &
        status)
    call check(status == 0 .and. native_status(1) == 0,"transport spearmanrho_random")
    call rng_seed(native,77)
    ar = spearmanrho(x(:,1),y(:,1),method="permutation",state=native,n_resamples=7)
    call same(statistic(1),ar%statistic,"spearmanrho_random statistic")
    call same(pvalue(1),ar%pvalue,"spearmanrho_random pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream spearmanrho_random")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_chatterjeexi_slices_f64( &
        5, 1, x, y, 1, 0, &
        statistic, pvalue, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport chatterjeexi")
    call rng_seed(native,77)
    ar = chatterjeexi(x(:,1),y(:,1),.true.)
    call same(statistic(1),ar%statistic,"chatterjeexi statistic")
    call same(pvalue(1),ar%pvalue,"chatterjeexi pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream chatterjeexi")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_chatterjeexi_random_slices_f64( &
        5, 1, x, y, state, 1, &
        7, 0, statistic, pvalue, native_status, status)
    call check(status == 0 .and. native_status(1) == 0,"transport chatterjeexi_random")
    call rng_seed(native,77)
    ar = chatterjeexi(x(:,1),y(:,1),.true.,"permutation",native,7)
    call same(statistic(1),ar%statistic,"chatterjeexi_random statistic")
    call same(pvalue(1),ar%pvalue,"chatterjeexi_random pvalue")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream chatterjeexi_random")
    call rng_seed(native,77)
    call rng_get_state(native,state)
    call scifort_page_trend_test_slices_f64( &
        3, 3, 1, data, predicted_ranks, 0, &
        1, 0, statistic, pvalue, used_method, native_status, &
        status)
    call check(status == 0 .and. native_status(1) == 0,"transport page_trend_test")
    call rng_seed(native,77)
    pr = page_trend_test(data(:,:,1),.false.,predicted_ranks,"exact")
    call same(statistic(1),pr%statistic,"page_trend_test statistic")
    call same(pvalue(1),pr%pvalue,"page_trend_test pvalue")
    call check(used_method(1) == 1 .and. pr%method == "exact","Page method")
    call rng_get_state(native,expected_state)
    call check(all(state == expected_state),"stream page_trend_test")
    print '(a)', 'association native/C agreement: PASS'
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
        character(len=*), intent(in) :: label !! assertion description
        if (.not. condition) then
            print *, 'FAIL ',label
            error stop 1
        end if
    end subroutine check
end program test_association_c_api
