! SPDX-License-Identifier: MIT
program test_integral_sequence_c_api
    use scifort_kinds, only : dp
    use scifort_bessel_integrals
    use scifort_integer_sequences
    use scifort_erf_zeros
    use scifort_fresnel_zeros
    use scifort_c_api_generated_bessel_integrals
    use scifort_c_api_generated_complex_zeros
    use scifort_c_api_generated_integer_sequences
    implicit none
    real(dp) :: x(3)=[0.1_dp,1.0_dp,20.0_dp], a(3), b(3), ca(3), cb(3), u, v
    real(dp) :: pairs(2,5), other(2,5), values(21), value, bulk(3)
    real(dp), allocatable :: expected(:)
    complex(dp), allocatable :: zeros(:), zeros2(:)
    integer :: status, j

    call itj0y0(x,a,b)
    call scifort_itj0y0_array_f64(3,x,ca,cb,status)
    call check(status == 0 .and. all(ca == a) .and. all(cb == b))
    do j = 1, 3
        call scifort_itj0y0_f64(x(j),u,v,status)
        call check(status == 0 .and. u == a(j) .and. v == b(j))
    end do
    call it2j0y0(x,a,b)
    call scifort_it2j0y0_array_f64(3,x,ca,cb,status)
    call check(status == 0 .and. all(ca == a) .and. all(cb == b))
    do j = 1, 3
        call scifort_it2j0y0_f64(x(j),u,v,status)
        call check(status == 0 .and. u == a(j) .and. v == b(j))
    end do
    call iti0k0(x,a,b)
    call scifort_iti0k0_array_f64(3,x,ca,cb,status)
    call check(status == 0 .and. all(ca == a) .and. all(cb == b))
    do j = 1, 3
        call scifort_iti0k0_f64(x(j),u,v,status)
        call check(status == 0 .and. u == a(j) .and. v == b(j))
    end do
    call it2i0k0(x,a,b)
    call scifort_it2i0k0_array_f64(3,x,ca,cb,status)
    call check(status == 0 .and. all(ca == a) .and. all(cb == b))
    do j = 1, 3
        call scifort_it2i0k0_f64(x(j),u,v,status)
        call check(status == 0 .and. u == a(j) .and. v == b(j))
    end do
    call bernoulli(20,expected,status)
    call scifort_bernoulli_numbers_f64(21,20,values,status)
    call check(status == 0 .and. all(values == expected))
    call euler(20,expected,status)
    call scifort_euler_numbers_f64(21,20,values,status)
    call check(status == 0 .and. all(values == expected))
    call scifort_stirling2_f64(10,3,value,status)
    call check(status == 0 .and. value == stirling2(10,3))
    call scifort_stirling2_array_f64(3,[0,10,-1],[0,3,0],bulk,status)
    call check(status == 0 .and. all(bulk == stirling2([0,10,-1],[0,3,0])))
    call erf_zeros(5,zeros,status)
    call scifort_erf_zeros_f64(5,5,pairs,status)
    call check(status == 0 .and. all(cmplx(pairs(1,:),pairs(2,:),dp) == zeros))
    call fresnels_zeros(5,zeros,status)
    call scifort_fresnels_zeros_f64(5,5,pairs,status)
    call check(status == 0 .and. all(cmplx(pairs(1,:),pairs(2,:),dp) == zeros))
    call fresnelc_zeros(5,zeros,status)
    call scifort_fresnelc_zeros_f64(5,5,pairs,status)
    call check(status == 0 .and. all(cmplx(pairs(1,:),pairs(2,:),dp) == zeros))
    call fresnel_zeros(5,zeros,zeros2,status)
    call scifort_fresnel_zeros_f64(5,5,pairs,other,status)
    call check(status == 0 .and. all(cmplx(pairs(1,:),pairs(2,:),dp) == zeros))
    call check(all(cmplx(other(1,:),other(2,:),dp) == zeros2))
    print '(a)', 'test_integral_sequence_c_api: PASS'
contains
    subroutine check(condition)
        logical, intent(in) :: condition !! required assertion
        if (.not. condition) error stop 'native/C integral or sequence disagreement'
    end subroutine check
end program test_integral_sequence_c_api
