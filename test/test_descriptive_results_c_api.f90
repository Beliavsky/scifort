! SPDX-License-Identifier: MIT
program test_descriptive_results_c_api
    use scifort_kinds, only : dp
    use scifort_descriptive_summary_engine, only : mode, describe
    use scifort_descriptive_proportion_trim_engine, only : proportion_trim_all_assumed_rank, &
        trim_mode_both, trim_mode_right
    use scifort_c_api_generated_descriptive_results
    implicit none
    real(dp) :: x(4,2), modal(2), low(2), high(2), mu(2), var(2), sk(2), ku(2)
    integer :: counts(2), nobs(2), status, i
    real(dp) :: both(2,2), one(3,2), wrong(4,2)
    real(dp), allocatable :: nm(:), nl(:), nh(:), nmu(:), nv(:), ns(:), nk(:), trimmed(:)
    integer, allocatable :: nc(:), nn(:)

    x = reshape([1.0_dp,1.0_dp,2.0_dp,4.0_dp,2.0_dp,3.0_dp,3.0_dp,5.0_dp],[4,2])
    call mode(x,nm,nc,axis=1)
    call scifort_descriptive_mode_slices_f64(4,2,x,0,modal,counts,status)
    call check(status == 0 .and. all(modal == nm) .and. all(counts == nc))
    call describe(x,nn,nl,nh,nmu,nv,ns,nk,axis=1,ddof=1,bias=.true.)
    call scifort_descriptive_describe_slices_f64(4,2,x,1,1,0,nobs,low,high,mu,var,sk,ku,status)
    call check(status == 0 .and. all(nobs == nn))
    call check(all(low == nl) .and. all(high == nh) .and. all(mu == nmu))
    call check(all(var == nv) .and. all(sk == ns) .and. all(ku == nk))
    call scifort_descriptive_trimboth_slices_f64(4,2,2,x,0.25_dp,both,status)
    call check(status == 0)
    do i=1,2
        trimmed = proportion_trim_all_assumed_rank(x(:,i),0.25_dp,trim_mode_both)
        call check(all(both(:,i) == trimmed))
    end do
    call scifort_descriptive_trim1_slices_f64(4,2,3,x,0.25_dp,2,one,status)
    call check(status == 0)
    do i=1,2
        trimmed = proportion_trim_all_assumed_rank(x(:,i),0.25_dp,trim_mode_right)
        call check(all(one(:,i) == trimmed))
    end do
    wrong = 91.0_dp
    call scifort_descriptive_trimboth_slices_f64(4,2,4,x,0.25_dp,wrong,status)
    call check(status == 3 .and. all(wrong == 91.0_dp))
    nobs = 92
    low = 92.0_dp
    high = 92.0_dp
    mu = 92.0_dp
    var = 92.0_dp
    sk = 92.0_dp
    ku = 92.0_dp
    call scifort_descriptive_describe_slices_f64(4,2,x,1,2,0,nobs,low,high,mu,var,sk,ku,status)
    call check(status == 1 .and. all(nobs == 92) .and. all(low == 92.0_dp))
    call check(all(high == 92.0_dp) .and. all(mu == 92.0_dp) .and. all(var == 92.0_dp))
    call check(all(sk == 92.0_dp) .and. all(ku == 92.0_dp))
    print '(a)', 'descriptive result native/C: PASS'
contains
    subroutine check(ok)
        logical, intent(in) :: ok !! assertion result
        if (.not. ok) error stop 'descriptive result native/C agreement'
    end subroutine check
end program test_descriptive_results_c_api
