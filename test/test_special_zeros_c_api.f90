! SPDX-License-Identifier: MIT
program test_special_zeros_c_api
    use scifort_kinds, only: dp
    use scifort_airy, only: ai_zeros, bi_zeros
    use scifort_bessel_zeros, only: jn_zeros, jnp_zeros, yn_zeros, ynp_zeros, &
        jnyn_zeros, jnjnp_zeros, y0_zeros, y1_zeros, y1p_zeros
    use scifort_c_api_generated_airy_zeros
    use scifort_c_api_generated_bessel_zeros
    use scifort_c_api_generated_complex_bessel_zeros
    implicit none
    real(dp), allocatable :: a(:), b(:), c(:), d(:)
    complex(dp), allocatable :: z(:), v(:)
    integer, allocatable :: orders(:), serials(:), kinds(:)
    real(dp) :: output(4,4), zpair(2,4), vpair(2,4)
    integer :: status, info, family, metadata(4,3)
    do family=1,2
        if (family == 1) then
            call ai_zeros(4,a,b,c,d,info)
            call scifort_ai_zeros_f64(4,4,output(:,1),output(:,2),output(:,3),output(:,4),status)
        else
            call bi_zeros(4,a,b,c,d,info)
            call scifort_bi_zeros_f64(4,4,output(:,1),output(:,2),output(:,3),output(:,4),status)
        end if
        call check(status == info .and. status == 0,'Airy status')
        call check(all(output(:,1) == a) .and. all(output(:,2) == b),'Airy roots')
        call check(all(output(:,3) == c) .and. all(output(:,4) == d),'Airy companions')
    end do
    do family=1,4
        select case (family)
        case (1)
            call jn_zeros(2,4,a,info)
            call scifort_jn_zeros_f64(4,2,4,output(:,1),status)
        case (2)
            call jnp_zeros(2,4,a,info)
            call scifort_jnp_zeros_f64(4,2,4,output(:,1),status)
        case (3)
            call yn_zeros(2,4,a,info)
            call scifort_yn_zeros_f64(4,2,4,output(:,1),status)
        case (4)
            call ynp_zeros(2,4,a,info)
            call scifort_ynp_zeros_f64(4,2,4,output(:,1),status)
        end select
        call check(status == info .and. status == 0 .and. all(output(:,1) == a),'ordered Bessel roots')
    end do
    call jnyn_zeros(2,4,a,b,c,d,info)
    call scifort_jnyn_zeros_f64(4,2,4,output(:,1),output(:,2),output(:,3),output(:,4),status)
    call check(status == info .and. status == 0,'combined Bessel status')
    call check(all(output(:,1) == a) .and. all(output(:,2) == b),'combined J roots')
    call check(all(output(:,3) == c) .and. all(output(:,4) == d),'combined Y roots')
    call jnjnp_zeros(4,a,orders,serials,kinds,info)
    call scifort_jnjnp_zeros_f64(4,4,output(:,1),metadata(:,1),metadata(:,2),metadata(:,3),status)
    call check(status == info .and. status == 0 .and. all(output(:,1) == a),'merged roots')
    call check(all(metadata(:,1) == orders) .and. all(metadata(:,2) == serials),'merged indices')
    call check(all(metadata(:,3) == kinds),'merged kinds')
    do family=1,3
        select case (family)
        case (1)
            call y0_zeros(4,a,b,info)
            call scifort_y0_zeros_f64(4,4,output(:,1),output(:,2),status)
        case (2)
            call y1_zeros(4,a,b,info)
            call scifort_y1_zeros_f64(4,4,output(:,1),output(:,2),status)
        case (3)
            call y1p_zeros(4,a,b,info)
            call scifort_y1p_zeros_f64(4,4,output(:,1),output(:,2),status)
        end select
        call check(status == info .and. status == 0,'real Y pair status')
        call check(all(output(:,1) == a) .and. all(output(:,2) == b),'real Y pairs')
        select case (family)
        case (1)
            call y0_zeros(4,z,v,info)
            call scifort_complex_y0_zeros_f64(4,4,zpair,vpair,status)
        case (2)
            call y1_zeros(4,z,v,info)
            call scifort_complex_y1_zeros_f64(4,4,zpair,vpair,status)
        case (3)
            call y1p_zeros(4,z,v,info)
            call scifort_complex_y1p_zeros_f64(4,4,zpair,vpair,status)
        end select
        call check(status == info .and. status == 0,'complex Y pair status')
        call check(all(cmplx(zpair(1,:),zpair(2,:),dp) == z),'complex root layout')
        call check(all(cmplx(vpair(1,:),vpair(2,:),dp) == v),'complex companion layout')
    end do
    output = 99.0_dp
    call scifort_ai_zeros_f64(4,5,output(:,1),output(:,2),output(:,3),output(:,4),status)
    call check(status == 1 .and. all(output == 99.0_dp),'count mismatch preserves outputs')
    call scifort_jn_zeros_f64(4,2,0,output(:,1),status)
    call check(status == 1 .and. all(output == 99.0_dp),'invalid count preserves outputs')
    print '(a)', 'special zeros native/C agreement: PASS'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! assertion result
        character(len=*), intent(in) :: label !! behavior under test
        if (.not. ok) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_special_zeros_c_api
