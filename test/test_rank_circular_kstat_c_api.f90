! SPDX-License-Identifier: MIT
program test_rank_circular_kstat_c_api
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_constants, only : scifort_pi
    use scifort_descriptive_rank_engine, only : rankdata_vector_core, tiecorrect
    use scifort_descriptive_circular_engine, only : circular_vector, &
        circular_kind_mean, circular_kind_var, circular_kind_std
    use scifort_descriptive_kstat_engine, only : kstat_vector, kstatvar_vector
    use scifort_c_api_generated_rank_circular_kstat
    implicit none
    real(dp) :: x(8,2), value(2), ranked(8,2), expected(2), nan
    real(dp), allocatable :: column(:)
    integer :: i, status

    x = reshape([0.1_dp,0.2_dp,0.1_dp,0.5_dp,0.9_dp,0.7_dp,0.3_dp,0.7_dp, &
        1.2_dp,1.3_dp,1.1_dp,1.7_dp,1.4_dp,1.3_dp,1.2_dp,1.8_dp],[8,2])
    call scifort_descriptive_rankdata_slices_f64(8,2,x,5,0,ranked,status)
    call check(status == 0)
    do i=1,2
        column = rankdata_vector_core(x(:,i),'ordinal','propagate')
        call check(all(ranked(:,i) == column))
    end do
    expected = [(tiecorrect(x(:,i)),i=1,2)]
    call scifort_descriptive_tiecorrect_slices_f64(8,2,x,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(circular_vector(x(:,i),circular_kind_mean,2.0_dp*scifort_pi,0.0_dp),i=1,2)]
    call scifort_descriptive_circmean_slices_f64(8,2,x,2.0_dp*scifort_pi,0.0_dp,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(circular_vector(x(:,i),circular_kind_var,2.0_dp*scifort_pi,0.0_dp),i=1,2)]
    call scifort_descriptive_circvar_slices_f64(8,2,x,2.0_dp*scifort_pi,0.0_dp,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(circular_vector(x(:,i),circular_kind_std,2.0_dp*scifort_pi,0.0_dp, &
        normalize=.true.),i=1,2)]
    call scifort_descriptive_circstd_slices_f64(8,2,x,2.0_dp*scifort_pi,0.0_dp,1,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(kstat_vector(x(:,i),4,'propagate'),i=1,2)]
    call scifort_descriptive_kstat_slices_f64(8,2,x,4,0,value,status)
    call check(status == 0 .and. all(value == expected))
    expected = [(kstatvar_vector(x(:,i),2,'propagate'),i=1,2)]
    call scifort_descriptive_kstatvar_slices_f64(8,2,x,2,0,value,status)
    call check(status == 0 .and. all(value == expected))
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    x(1,2) = nan
    expected = [(kstat_vector(x(:,i),3,'omit'),i=1,2)]
    call scifort_descriptive_kstat_slices_f64(8,2,x,3,1,value,status)
    call check(status == 0 .and. all(value == expected))
    value = 91.0_dp
    call scifort_descriptive_circvar_slices_f64(8,2,x,2.0_dp*scifort_pi,0.0_dp,2,value,status)
    call check(status == 2 .and. all(value == 91.0_dp))
    call scifort_descriptive_kstatvar_slices_f64(8,2,x,3,0,value,status)
    call check(status == 1 .and. all(value == 91.0_dp))
    call scifort_descriptive_rankdata_slices_f64(8,2,x,1,1,ranked,status)
    call check(status == 0 .and. ieee_is_nan(ranked(1,2)))
    print '(a)', 'rank circular kstat native/C: PASS'
contains
    subroutine check(ok)
        logical, intent(in) :: ok !! assertion result
        if (.not. ok) error stop 'rank circular kstat native/C agreement'
    end subroutine check
end program test_rank_circular_kstat_c_api
