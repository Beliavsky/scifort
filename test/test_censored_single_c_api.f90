! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
program test_censored_single_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_censored, only : censored_data, make_censored_data, &
        t_censored_loglikelihood, t_censored_nnlf, &
        chi2_censored_loglikelihood, chi2_censored_nnlf, &
        chi_censored_loglikelihood, chi_censored_nnlf, &
        nakagami_censored_loglikelihood, nakagami_censored_nnlf, &
        rdist_censored_loglikelihood, rdist_censored_nnlf, &
        skewnorm_censored_loglikelihood, skewnorm_censored_nnlf, &
        pearson3_censored_loglikelihood, pearson3_censored_nnlf, &
        genextreme_censored_loglikelihood, genextreme_censored_nnlf, &
        genpareto_censored_loglikelihood, genpareto_censored_nnlf, &
        skewcauchy_censored_loglikelihood, skewcauchy_censored_nnlf, &
        foldnorm_censored_loglikelihood, foldnorm_censored_nnlf, &
        foldcauchy_censored_loglikelihood, foldcauchy_censored_nnlf, &
        tukeylambda_censored_loglikelihood, tukeylambda_censored_nnlf, &
        kstwo_censored_loglikelihood, kstwo_censored_nnlf, &
        ksone_censored_loglikelihood, ksone_censored_nnlf, &
        irwinhall_censored_loglikelihood, irwinhall_censored_nnlf, &
        triang_censored_loglikelihood, triang_censored_nnlf, &
        vonmises_censored_loglikelihood, vonmises_censored_nnlf, &
        vonmises_line_censored_loglikelihood, vonmises_line_censored_nnlf, &
        wrapcauchy_censored_loglikelihood, wrapcauchy_censored_nnlf, &
        rice_censored_loglikelihood, rice_censored_nnlf, &
        exponnorm_censored_loglikelihood, exponnorm_censored_nnlf, &
        rel_breitwigner_censored_loglikelihood, rel_breitwigner_censored_nnlf, &
        argus_censored_loglikelihood, argus_censored_nnlf, &
        alpha_censored_loglikelihood, alpha_censored_nnlf
    use scifort_c_api_generated_censored
    implicit none
    real(c_double) :: exact(3), left(1), right(1), lower(2), upper(2), intervals(2,2)
    real(c_double) :: value, expected
    integer(c_int) :: status
    type(censored_data) :: data

    exact = [0.15_dp,0.3_dp,0.55_dp]
    left = [0.1_dp]
    right = [0.65_dp]
    lower = [0.2_dp,0.4_dp]
    upper = [0.25_dp,0.5_dp]
    intervals(:,1) = lower
    intervals(:,2) = upper
    data = make_censored_data(exact,left,right,intervals)
    expected = t_censored_loglikelihood(data,5.0_dp,0.0_dp,1.0_dp)
    call scifort_t_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,5.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 't finite fixture'
    if (status /= 0 .or. value /= expected) error stop 't loglikelihood native/C mismatch'
    expected = t_censored_nnlf(data,5.0_dp,0.0_dp,1.0_dp)
    call scifort_t_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,5.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 't finite fixture'
    if (status /= 0 .or. value /= expected) error stop 't nnlf native/C mismatch'
    expected = chi2_censored_loglikelihood(data,3.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'chi2 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'chi2 loglikelihood native/C mismatch'
    expected = chi2_censored_nnlf(data,3.0_dp,0.0_dp,1.0_dp)
    call scifort_chi2_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'chi2 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'chi2 nnlf native/C mismatch'
    expected = chi_censored_loglikelihood(data,3.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'chi finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'chi loglikelihood native/C mismatch'
    expected = chi_censored_nnlf(data,3.0_dp,0.0_dp,1.0_dp)
    call scifort_chi_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'chi finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'chi nnlf native/C mismatch'
    expected = nakagami_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'nakagami finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'nakagami loglikelihood native/C mismatch'
    expected = nakagami_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_nakagami_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'nakagami finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'nakagami nnlf native/C mismatch'
    expected = rdist_censored_loglikelihood(data,3.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'rdist finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'rdist loglikelihood native/C mismatch'
    expected = rdist_censored_nnlf(data,3.0_dp,0.0_dp,1.0_dp)
    call scifort_rdist_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,3.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'rdist finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'rdist nnlf native/C mismatch'
    expected = skewnorm_censored_loglikelihood(data,-1.2_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'skewnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'skewnorm loglikelihood native/C mismatch'
    expected = skewnorm_censored_nnlf(data,-1.2_dp,0.0_dp,1.0_dp)
    call scifort_skewnorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'skewnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'skewnorm nnlf native/C mismatch'
    expected = pearson3_censored_loglikelihood(data,-0.8_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'pearson3 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'pearson3 loglikelihood native/C mismatch'
    expected = pearson3_censored_nnlf(data,-0.8_dp,0.0_dp,1.0_dp)
    call scifort_pearson3_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.8_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'pearson3 finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'pearson3 nnlf native/C mismatch'
    expected = genextreme_censored_loglikelihood(data,-0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genextreme finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genextreme loglikelihood native/C mismatch'
    expected = genextreme_censored_nnlf(data,-0.2_dp,0.0_dp,1.0_dp)
    call scifort_genextreme_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genextreme finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genextreme nnlf native/C mismatch'
    expected = genpareto_censored_loglikelihood(data,-0.2_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genpareto finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genpareto loglikelihood native/C mismatch'
    expected = genpareto_censored_nnlf(data,-0.2_dp,0.0_dp,1.0_dp)
    call scifort_genpareto_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'genpareto finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'genpareto nnlf native/C mismatch'
    expected = skewcauchy_censored_loglikelihood(data,-0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'skewcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'skewcauchy loglikelihood native/C mismatch'
    expected = skewcauchy_censored_nnlf(data,-0.3_dp,0.0_dp,1.0_dp)
    call scifort_skewcauchy_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.3_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'skewcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'skewcauchy nnlf native/C mismatch'
    expected = foldnorm_censored_loglikelihood(data,0.7_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'foldnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'foldnorm loglikelihood native/C mismatch'
    expected = foldnorm_censored_nnlf(data,0.7_dp,0.0_dp,1.0_dp)
    call scifort_foldnorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'foldnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'foldnorm nnlf native/C mismatch'
    expected = foldcauchy_censored_loglikelihood(data,0.7_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'foldcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'foldcauchy loglikelihood native/C mismatch'
    expected = foldcauchy_censored_nnlf(data,0.7_dp,0.0_dp,1.0_dp)
    call scifort_foldcauchy_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.7_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'foldcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'foldcauchy nnlf native/C mismatch'
    expected = tukeylambda_censored_loglikelihood(data,-0.5_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'tukeylambda finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'tukeylambda loglikelihood native/C mismatch'
    expected = tukeylambda_censored_nnlf(data,-0.5_dp,0.0_dp,1.0_dp)
    call scifort_tukeylambda_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,-0.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'tukeylambda finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'tukeylambda nnlf native/C mismatch'
    expected = kstwo_censored_loglikelihood(data,8.0_dp,0.0_dp,1.0_dp)
    call scifort_kstwo_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,8.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kstwo finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kstwo loglikelihood native/C mismatch'
    expected = kstwo_censored_nnlf(data,8.0_dp,0.0_dp,1.0_dp)
    call scifort_kstwo_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,8.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'kstwo finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'kstwo nnlf native/C mismatch'
    expected = ksone_censored_loglikelihood(data,4.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,4.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'ksone finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'ksone loglikelihood native/C mismatch'
    expected = ksone_censored_nnlf(data,4.0_dp,0.0_dp,1.0_dp)
    call scifort_ksone_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,4.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'ksone finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'ksone nnlf native/C mismatch'
    expected = irwinhall_censored_loglikelihood(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'irwinhall finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'irwinhall loglikelihood native/C mismatch'
    expected = irwinhall_censored_nnlf(data,2.0_dp,0.0_dp,1.0_dp)
    call scifort_irwinhall_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,2.0_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'irwinhall finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'irwinhall nnlf native/C mismatch'
    expected = triang_censored_loglikelihood(data,0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'triang finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'triang loglikelihood native/C mismatch'
    expected = triang_censored_nnlf(data,0.4_dp,0.0_dp,1.0_dp)
    call scifort_triang_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.4_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'triang finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'triang nnlf native/C mismatch'
    expected = vonmises_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'vonmises finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'vonmises loglikelihood native/C mismatch'
    expected = vonmises_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'vonmises finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'vonmises nnlf native/C mismatch'
    expected = vonmises_line_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'vonmises_line finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'vonmises_line loglikelihood native/C mismatch'
    expected = vonmises_line_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_vonmises_line_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'vonmises_line finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'vonmises_line nnlf native/C mismatch'
    expected = wrapcauchy_censored_loglikelihood(data,0.5_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'wrapcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'wrapcauchy loglikelihood native/C mismatch'
    expected = wrapcauchy_censored_nnlf(data,0.5_dp,0.0_dp,1.0_dp)
    call scifort_wrapcauchy_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,0.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'wrapcauchy finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'wrapcauchy nnlf native/C mismatch'
    expected = rice_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_rice_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'rice finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'rice loglikelihood native/C mismatch'
    expected = rice_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_rice_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'rice finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'rice nnlf native/C mismatch'
    expected = exponnorm_censored_loglikelihood(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'exponnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'exponnorm loglikelihood native/C mismatch'
    expected = exponnorm_censored_nnlf(data,1.2_dp,0.0_dp,1.0_dp)
    call scifort_exponnorm_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.2_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'exponnorm finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'exponnorm nnlf native/C mismatch'
    expected = rel_breitwigner_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'rel_breitwigner finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'rel_breitwigner loglikelihood native/C mismatch'
    expected = rel_breitwigner_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_rel_breitwigner_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'rel_breitwigner finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'rel_breitwigner nnlf native/C mismatch'
    expected = argus_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_argus_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'argus finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'argus loglikelihood native/C mismatch'
    expected = argus_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_argus_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'argus finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'argus nnlf native/C mismatch'
    expected = alpha_censored_loglikelihood(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_alpha_censored_loglikelihood_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'alpha finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'alpha loglikelihood native/C mismatch'
    expected = alpha_censored_nnlf(data,1.5_dp,0.0_dp,1.0_dp)
    call scifort_alpha_censored_nnlf_f64(3_c_int,1_c_int,1_c_int,2_c_int, &
        exact,left,right,lower,upper,1.5_dp,0.0_dp,1.0_dp,value,status)
    if (.not. ieee_is_finite(expected)) error stop 'alpha finite fixture'
    if (status /= 0 .or. value /= expected) error stop 'alpha nnlf native/C mismatch'
end program test_censored_single_c_api
