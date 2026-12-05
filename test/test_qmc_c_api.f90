! SPDX-License-Identifier: MIT
program test_qmc_c_api
    use, intrinsic :: iso_fortran_env, only : int64
    use scifort_kinds, only : dp
    use scifort_random, only : rng_state, rng_seed, rng_get_state
    use scifort_qmc, only : qmc_scale, qmc_discrepancy, qmc_update_discrepancy, &
        qmc_geometric_discrepancy, qmc_van_der_corput, qmc_random_cd, qmc_sobol, qmc_sobol_init
    use scifort_qmc_lloyd, only : qmc_lloyd
    use scifort_c_api_generated_qmc
    use qmc_reference, only : qmc_ref_space, qmc_ref_lloyd_input
    implicit none
    real(dp) :: scaled(6,2), expected(6,2), optimized(6,2)
    real(dp) :: lower(2), upper(2), point(2), value, reference, initial
    real(dp) :: boundary(2), sequence(8), seq_ref(8), lloyd(10,2), lloyd_ref(10,2)
    integer :: status, info, method, metric, accepted, performed, a_ref, p_ref, iterations
    integer(int64) :: serial(6), serial_ref(6)
    type(rng_state) :: state
    type(qmc_sobol) :: sobol
    real(dp) :: sobol_points(4,2)
    character(len=7), parameter :: methods(4) = [character(len=7) :: 'CD','WD','MD','L2-star']
    character(len=7), parameter :: geo(2) = [character(len=7) :: 'mindist','mst']
    character(len=9), parameter :: metrics(2) = [character(len=9) :: 'euclidean','cityblock']
    lower = [-2.0_dp,1.0_dp]
    upper = [3.0_dp,5.0_dp]
    point = [0.3_dp,0.7_dp]
    call qmc_scale(qmc_ref_space,lower,upper,expected,info)
    call scifort_qmc_scale_f64(6,2,qmc_ref_space,lower,upper,0,scaled,status)
    call check(status == info .and. all(scaled == expected),'scale native agreement')
    do method=1,4
        reference = qmc_discrepancy(qmc_ref_space,trim(methods(method)),status=info)
        call scifort_qmc_discrepancy_f64(6,2,qmc_ref_space,method,0,value,status)
        call check(status == info .and. abs(value-reference) < 1e-14_dp,'discrepancy native agreement')
    end do
    initial = qmc_discrepancy(qmc_ref_space,'CD',.true.)
    reference = qmc_update_discrepancy(point,qmc_ref_space,initial,info)
    call scifort_qmc_update_discrepancy_f64(6,2,point,qmc_ref_space,initial,value,status)
    call check(status == info .and. abs(value-reference) < 1e-14_dp,'update native agreement')
    do method=1,2
        do metric=1,2
            reference = qmc_geometric_discrepancy(qmc_ref_space,trim(geo(method)),trim(metrics(metric)),info)
            call scifort_qmc_geometric_discrepancy_f64(6,2,qmc_ref_space,method,metric,value,status)
            call check(status == info .and. abs(value-reference) < 1e-14_dp,'geometry native agreement')
        end do
    end do
    call rng_seed(state,12345_int64)
    call rng_get_state(state,serial)
    call qmc_van_der_corput(8,3,seq_ref,info,1,.true.,state)
    call scifort_qmc_van_der_corput_f64(8,3,1,1,serial,sequence,status)
    call rng_get_state(state,serial_ref)
    call check(status == info .and. all(sequence == seq_ref),'scrambled sequence native agreement')
    call check(all(serial == serial_ref),'sequence stream agreement')
    call qmc_van_der_corput(1,2,boundary(:1),info,huge(0),.false.)
    reference = 1.0_dp-2.0_dp**(-(bit_size(0)-1))
    call check(info == 0 .and. boundary(1) == reference,'largest valid native index')
    call scifort_qmc_van_der_corput_f64(1,2,huge(0),0,serial,sequence(:1),status)
    call check(status == 0 .and. sequence(1) == reference,'largest valid C index')
    call rng_get_state(state,serial_ref)
    call qmc_van_der_corput(2,2,boundary,info,huge(0),.true.,state)
    call check(info == 2 .and. all(boundary == 0.0_dp),'native index overflow rejection')
    call rng_get_state(state,serial)
    call check(all(serial == serial_ref),'rejected native index preserves stream')
    call rng_seed(state,54321_int64)
    call rng_get_state(state,serial)
    expected = qmc_ref_space
    call qmc_random_cd(expected,state,info,30,10,a_ref,p_ref)
    call scifort_qmc_random_cd_f64(6,2,qmc_ref_space,optimized,serial,30,10,accepted,performed,status)
    call rng_get_state(state,serial_ref)
    call check(status == info .and. all(optimized == expected),'random CD native agreement')
    call check(accepted == a_ref .and. performed == p_ref,'random CD counters')
    call check(all(serial == serial_ref),'random CD stream agreement')
    lloyd_ref = qmc_ref_lloyd_input
    call qmc_lloyd(lloyd_ref,info,0.0_dp,1,iterations)
    call scifort_qmc_lloyd_f64(10,2,qmc_ref_lloyd_input,lloyd,0.0_dp,1,performed,status)
    call check(status == info .and. all(lloyd == lloyd_ref),'Lloyd native agreement')
    call check(performed == iterations,'Lloyd iteration count')
    call qmc_sobol_init(sobol,2,info,scramble=.false.,bits=64)
    call check(info == 0,'64-bit Sobol initialization without signed overflow')
    call sobol%random(4,sobol_points,info)
    call check(info == 0 .and. all(sobol_points == reshape([ &
        0.0_dp,0.5_dp,0.75_dp,0.25_dp,0.0_dp,0.5_dp,0.25_dp,0.75_dp],[4,2])), &
        '64-bit Sobol leading points')
    print '(a)', 'qmc native/C agreement: PASS'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! assertion result
        character(len=*), intent(in) :: label !! behavior under test
        if (.not. ok) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_qmc_c_api
