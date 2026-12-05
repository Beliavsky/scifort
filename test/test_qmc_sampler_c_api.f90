! SPDX-License-Identifier: MIT
program test_qmc_sampler_c_api
    use, intrinsic :: iso_c_binding, only: c_ptr, c_associated
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use scifort_kinds, only: dp
    use scifort_random, only: rng_state, rng_seed, rng_get_state
    use scifort_qmc, only: qmc_multinomial, qmc_multinomial_init, &
        qmc_multivariate_normal, qmc_multivariate_normal_init, &
        qmc_poisson_disk, qmc_poisson_disk_init, qmc_to_integers
    use scifort_c_api_generated_qmc_sampler
    implicit none
    type(qmc_multinomial) :: multinomial
    type(qmc_multivariate_normal) :: normal
    type(qmc_poisson_disk) :: disk
    type(rng_state) :: state
    type(c_ptr) :: handle
    integer :: status, info, got, native_got, i
    integer :: counts(4,3), expected_counts(4,3), mapped(3,2)
    integer(int64) :: serial(6), expected_serial(6), wide(3,2)
    integer(int64) :: native_wide(3,2), wide_lower(2), wide_upper(2)
    real(dp) :: points(12,2), expected(12,2), mean(2), root(2,2), unit(3,2)
    real(dp) :: lower(2), upper(2)

    call rng_seed(state,4321_int64)
    call rng_get_state(state,serial)
    call scifort_qmc_sampler_multinomial_create_f64(3,[0.0_dp,0.5_dp,0.5_dp],2,1,3, &
        serial,handle,status)
    call check(status == 0,'multinomial create')
    call qmc_multinomial_init(multinomial,[0.0_dp,0.5_dp,0.5_dp],2,state,info,.true.,3)
    call multinomial%random(4,expected_counts,info)
    call scifort_qmc_sampler_counts_f64(4,3,handle,counts,status)
    call check(status == info .and. all(counts == expected_counts),'multinomial native agreement')
    call check(all(counts(:,1) == 0) .and. all(sum(counts,dim=2) == 2),'multinomial invariants')
    call rng_get_state(state,expected_serial)
    call check(all(serial == expected_serial),'multinomial init RNG agreement')
    call scifort_qmc_sampler_counts_f64(1,3,handle,counts(:1,:),status)
    call check(status == 2 .and. all(counts(:1,:) == 0),'multinomial exhausted sequence')
    call scifort_qmc_sampler_destroy_f64(handle,status)

    ! Rejected requests must not partly consume a finite Sobol sequence.
    call qmc_multinomial_init(multinomial,[0.0_dp,0.5_dp,0.5_dp],3,status=info,scramble=.false.,bits=3)
    call multinomial%random(3,counts(:3,:),info)
    call check(info == 2,'whole multinomial request preflight')
    call multinomial%random(1,counts(:1,:),info)
    call check(info == 0 .and. all(counts(1,:) == [0,1,2]),'boundary partition and preserved sequence')

    mean = [1.0_dp,-2.0_dp]
    root = reshape([2.0_dp,0.0_dp,0.5_dp,1.0_dp],[2,2])
    do i=0,1
        call rng_seed(state,321_int64)
        call rng_get_state(state,serial)
        call scifort_qmc_sampler_normal_create_f64(2,mean,root,2,i,1,8,serial,handle,status)
        call check(status == 0,'normal create')
        call qmc_multivariate_normal_init(normal,mean,info,state,cov_root=root,inv_transform=i==1,bits=8)
        call normal%random(12,expected,info)
        call scifort_qmc_sampler_points_f64(12,2,handle,serial,points,got,status)
        call check(status == info .and. got == 12 .and. all(points == expected),'normal native agreement')
        call rng_get_state(state,expected_serial)
        call check(all(serial == expected_serial),'normal RNG agreement')
        call scifort_qmc_sampler_destroy_f64(handle,status)
    end do

    lower = [-2.0_dp,1.0_dp]
    upper = [-1.0_dp,2.0_dp]
    do i=0,1
        call rng_seed(state,765_int64)
        call rng_get_state(state,serial)
        call scifort_qmc_sampler_disk_create_f64(2,lower,upper,0.2_dp,i,10,handle,status)
        call check(status == 0,'disk create')
        if (i == 0) then
            call qmc_poisson_disk_init(disk,2,info,0.2_dp,'volume',10,lower,upper)
        else
            call qmc_poisson_disk_init(disk,2,info,0.2_dp,'surface',10,lower,upper)
        end if
        call disk%random(state,12,expected,info,native_got)
        call scifort_qmc_sampler_points_f64(12,2,handle,serial,points,got,status)
        call check(status == info .and. got == native_got,'disk native count')
        call check(all(points(:got,:) == expected(:got,:)),'disk native agreement')
        call check(all(ieee_is_nan(points(got+1:,:))),'disk unused rows')
        call rng_get_state(state,expected_serial)
        call check(all(serial == expected_serial),'disk RNG agreement')
        call scifort_qmc_sampler_destroy_f64(handle,status)
    end do
    disk%num_generated = huge(0)
    call rng_get_state(state,serial)
    call disk%random(state,1,points(:1,:),info,native_got)
    call rng_get_state(state,expected_serial)
    call check(info == 2 .and. native_got == 0 .and. all(serial == expected_serial),'disk overflow guard')

    unit = reshape([0.0_dp,0.5_dp,1.0_dp,0.0_dp,0.5_dp,1.0_dp],[3,2])
    call qmc_to_integers(unit,[-2147483647_int64,-4_int64],[2147483647_int64,5_int64],wide,info,.true.)
    call scifort_qmc_sampler_integers_i32(3,2,unit,[-2147483647,-4],[2147483647,5],1,mapped,status)
    call check(status == info .and. all(int(mapped,int64) == wide),'wide interval native agreement')
    call check(all(mapped(:,1) == [-2147483647,0,2147483647]),'mapping wider than default integer')
    call qmc_to_integers(unit,[0_int64,0_int64],[huge(0_int64),1_int64],wide,info)
    call check(info == 0 .and. wide(3,1) == huge(0_int64)-1_int64,'largest signed width endpoint')
    call qmc_to_integers(unit,[-1_int64,0_int64],[huge(0_int64),1_int64],wide,info)
    call check(info == 2,'overflowing interval rejected')
    call qmc_to_integers(unit,[0_int64,0_int64],[huge(0_int64),1_int64],wide,info,.true.)
    call check(info == 2,'inclusive interval overflow rejected')
    wide_lower = [-huge(0_int64)-1_int64,ishft(1_int64,40)]
    wide_upper = wide_lower + 8_int64
    call qmc_to_integers(unit,wide_lower,wide_upper,native_wide,info,.true.)
    call scifort_qmc_sampler_integers_i64(3,2,unit,wide_lower,wide_upper,1,wide,status)
    call check(status == info .and. all(wide == native_wide),'int64 mapping native agreement')
    call check(all(wide(1,:) == wide_lower) .and. all(wide(3,:) == wide_upper),'int64 exact endpoints')
    wide_lower = [-1_int64,0_int64]
    wide_upper = [huge(0_int64),1_int64]
    call scifort_qmc_sampler_integers_i64(3,2,unit,wide_lower,wide_upper,0,wide,status)
    call check(status == 2 .and. all(wide == 0_int64),'int64 interval overflow rejection')
    call scifort_qmc_sampler_destroy_f64(handle,status)
    call check(status == 0 .and. .not. c_associated(handle),'null destroy')
    call scifort_qmc_sampler_reset_f64(handle,status)
    call check(status == 5,'null sampler rejected')
    print '(a)', 'qmc sampler native/C agreement: PASS'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! assertion result
        character(len=*), intent(in) :: label !! behavior under test
        if (.not. ok) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_qmc_sampler_c_api
