! SPDX-License-Identifier: MIT
program test_probability_plot_callbacks_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int, c_ptr, c_funloc, c_null_ptr
    use scifort_kinds, only : dp
    use scifort_probability_plot, only : probplot, ppcc_max, ppcc_plot
    use scifort_c_api_generated_probability_plot_callbacks
    implicit none
    real(dp) :: x(5)=[.1_dp,.25_dp,.5_dp,.75_dp,.9_dp]
    real(dp) :: params(3)=[2.0_dp,.5_dp,1.2_dp], bracket(3)=[.5_dp,2.0_dp,5.0_dp]
    real(dp) :: q(5), y(5), slope, intercept, r, nslope, nintercept, nr, shape, nshape
    real(dp) :: grid(9), correlations(9)
    real(dp), allocatable :: nq(:), ny(:), ng(:), nc(:)
    integer :: status, used
    call scifort_probplot_callback_f64(5,3,x,params,c_funloc(c_ppf),c_null_ptr,1, &
                                      q,y,slope,intercept,r,status)
    call probplot(x,nq,ny,nslope,nintercept,nr,sparams=params,ppf=quantile)
    if (status /= 0) error stop 1
    if (any(q /= nq) .or. any(y /= ny)) error stop 2
    if (slope /= nslope .or. intercept /= nintercept .or. r /= nr) error stop 3
    call scifort_ppcc_max_callback_f64(5,3,x,bracket,c_funloc(c_ppf),c_null_ptr,shape,status)
    nshape = ppcc_max(x,brack=bracket,ppf=quantile)
    if (status /= 0 .or. shape /= nshape) error stop 4
    call scifort_ppcc_plot_callback_f64(5,9,x,.5_dp,5.0_dp,c_funloc(c_ppf),c_null_ptr, &
                                      grid,correlations,used,status)
    call ppcc_plot(x,.5_dp,5.0_dp,ng,nc,n=9,ppf=quantile)
    if (status /= 0 .or. used /= 9) error stop 5
    if (any(grid /= ng) .or. any(correlations /= nc)) error stop 6
    print '(a)', 'test_probability_plot_callbacks_c_api: PASS'
contains
    recursive function quantile(probability,params) result(value)
        real(dp), intent(in) :: probability !! probability in the unit interval
        real(dp), intent(in) :: params(:) !! parameters: optional shape, location and scale
        real(dp) :: value
        value = probability
        if (size(params) >= 1) value = probability**(1.0_dp/params(1))
        if (size(params) >= 3) value = value*params(3)
        if (size(params) >= 2) value = value+params(2)
    end function
    function c_ppf(probability,n,params,context) result(value) bind(c)
        real(c_double), value, intent(in) :: probability !! evaluation probability
        integer(c_int), value, intent(in) :: n !! parameter count, >= 0
        real(c_double), intent(in) :: params(*) !! borrowed parameters, first n entries
        type(c_ptr), value, intent(in) :: context !! unused caller context
        real(c_double) :: value
        value = quantile(probability,params(1:n))
    end function
end program
