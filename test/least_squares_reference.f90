! SPDX-License-Identifier: MIT
! Direct native reference for interface tests; no alternative numerical implementation.
module scifort_test_least_squares_reference
    use iso_c_binding, only : c_int, c_double
    use scifort_kinds, only : dp
    use scifort_optimize_least_squares, only : &
        least_squares, leastsq, curve_fit, least_squares_result, leastsq_result, curve_fit_result
    implicit none
    private
    public :: least_squares_reference
contains
    recursive subroutine least_squares_reference(which,data,counts,text) bind(c)
        integer(c_int), value, intent(in) :: which !! selected reference case
        real(c_double), intent(out) :: data(100) !! packed native numeric fields
        integer(c_int), intent(out) :: counts(50) !! native array extents
        integer(c_int), intent(out) :: text(176) !! message followed by method ASCII codes
        integer :: k,d,i
        data=0
        counts=0
        text=32
        k=1
        d=1
        select case(which)
        case(0)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(1)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,x_scale='jac',jac=jacobian, &
            method='dogbox',loss='soft_l1', &
                & lower=[-1.0_dp,-1.0_dp],upper=[3.0_dp,4.0_dp],callback=proceed)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(2)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,method='lm',jac=jacobian)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(3)
        block
            type(leastsq_result) :: r
            r=leastsq(residual,[0.0_dp,0.0_dp],3,jac=jacobian,diag=[1.0_dp,2.0_dp])
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%cov_x)) then
                counts(d:d+1)=shape(r%cov_x)
                data(k:k+size(r%cov_x)-1)=reshape(real(r%cov_x,dp),[size(r%cov_x)])
                k=k+size(r%cov_x)
            end if
            d=d+2
            if (allocated(r%fvec)) then
                counts(d:d+0)=shape(r%fvec)
                data(k:k+size(r%fvec)-1)=reshape(real(r%fvec,dp),[size(r%fvec)])
                k=k+size(r%fvec)
            end if
            d=d+1
            if (allocated(r%fjac)) then
                counts(d:d+1)=shape(r%fjac)
                data(k:k+size(r%fjac)-1)=reshape(real(r%fjac,dp),[size(r%fjac)])
                k=k+size(r%fjac)
            end if
            d=d+2
            if (allocated(r%ipvt)) then
                counts(d:d+0)=shape(r%ipvt)
                data(k:k+size(r%ipvt)-1)=reshape(real(r%ipvt,dp),[size(r%ipvt)])
                k=k+size(r%ipvt)
            end if
            d=d+1
            if (allocated(r%qtf)) then
                counts(d:d+0)=shape(r%qtf)
                data(k:k+size(r%qtf)-1)=reshape(real(r%qtf,dp),[size(r%qtf)])
                k=k+size(r%qtf)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(4)
        block
            type(curve_fit_result) :: r
            r=curve_fit(model,[0.0_dp,1.0_dp,2.0_dp],[1.0_dp,3.0_dp,5.0_dp], &
            [0.0_dp,0.0_dp],jac=model_jacobian, &
                & sigma=[1.0_dp,2.0_dp,3.0_dp],absolute_sigma=.true.)
            if (allocated(r%popt)) then
                counts(d:d+0)=shape(r%popt)
                data(k:k+size(r%popt)-1)=reshape(real(r%popt,dp),[size(r%popt)])
                k=k+size(r%popt)
            end if
            d=d+1
            if (allocated(r%pcov)) then
                counts(d:d+1)=shape(r%pcov)
                data(k:k+size(r%pcov)-1)=reshape(real(r%pcov,dp),[size(r%pcov)])
                k=k+size(r%pcov)
            end if
            d=d+2
            if (allocated(r%fvec)) then
                counts(d:d+0)=shape(r%fvec)
                data(k:k+size(r%fvec)-1)=reshape(real(r%fvec,dp),[size(r%fvec)])
                k=k+size(r%fvec)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(5)
        block
            type(curve_fit_result) :: r
            r=curve_fit(model,[0.0_dp,1.0_dp,2.0_dp],[1.0_dp,3.0_dp,5.0_dp], &
            [0.0_dp,0.0_dp],method='trf', &
                & lower=[-1.0_dp,-1.0_dp],upper=[3.0_dp,4.0_dp])
            if (allocated(r%popt)) then
                counts(d:d+0)=shape(r%popt)
                data(k:k+size(r%popt)-1)=reshape(real(r%popt,dp),[size(r%popt)])
                k=k+size(r%popt)
            end if
            d=d+1
            if (allocated(r%pcov)) then
                counts(d:d+1)=shape(r%pcov)
                data(k:k+size(r%pcov)-1)=reshape(real(r%pcov,dp),[size(r%pcov)])
                k=k+size(r%pcov)
            end if
            d=d+2
            if (allocated(r%fvec)) then
                counts(d:d+0)=shape(r%fvec)
                data(k:k+size(r%fvec)-1)=reshape(real(r%fvec,dp),[size(r%fvec)])
                k=k+size(r%fvec)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(6)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,tr_solver='lsmr',jac_matvec=jmv,jac_rmatvec=jrmv)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(7)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,callback=halt)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(8)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,tr_solver='lsmr', &
            jac_sparsity=reshape([.true.,.true.,.true., &
                & .true.,.true.,.true.],[3,2]))
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(9)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,loss_fun=linear_loss)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(10)
        block
            type(least_squares_result) :: r
            r=least_squares(residual,[0.0_dp,0.0_dp],3,diff_scheme='cs',complex_fun=complex_residual)
            if (allocated(r%x)) then
                counts(d:d+0)=shape(r%x)
                data(k:k+size(r%x)-1)=reshape(real(r%x,dp),[size(r%x)])
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            if (allocated(r%fun)) then
                counts(d:d+0)=shape(r%fun)
                data(k:k+size(r%fun)-1)=reshape(real(r%fun,dp),[size(r%fun)])
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%jac)) then
                counts(d:d+1)=shape(r%jac)
                data(k:k+size(r%jac)-1)=reshape(real(r%jac,dp),[size(r%jac)])
                k=k+size(r%jac)
            end if
            d=d+2
            data(k)=real(merge(1,0,r%jac_is_operator),dp)
            k=k+1
            if (allocated(r%grad)) then
                counts(d:d+0)=shape(r%grad)
                data(k:k+size(r%grad)-1)=reshape(real(r%grad,dp),[size(r%grad)])
                k=k+size(r%grad)
            end if
            d=d+1
            data(k)=real(r%optimality,dp)
            k=k+1
            if (allocated(r%active_mask)) then
                counts(d:d+0)=shape(r%active_mask)
                data(k:k+size(r%active_mask)-1)=reshape(real(r%active_mask,dp),[size(r%active_mask)])
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
            do i=1,len(r%method)
                text(160+i)=iachar(r%method(i:i))
            end do
        end block
        case(11)
        block
            type(curve_fit_result) :: r
            r=curve_fit(model,[0.0_dp,1.0_dp,2.0_dp],[1.0_dp,3.0_dp,5.0_dp], &
            [0.0_dp,0.0_dp],method='trf', &
                & diff_scheme='cs',complex_model=complex_model)
            if (allocated(r%popt)) then
                counts(d:d+0)=shape(r%popt)
                data(k:k+size(r%popt)-1)=reshape(real(r%popt,dp),[size(r%popt)])
                k=k+size(r%popt)
            end if
            d=d+1
            if (allocated(r%pcov)) then
                counts(d:d+1)=shape(r%pcov)
                data(k:k+size(r%pcov)-1)=reshape(real(r%pcov,dp),[size(r%pcov)])
                k=k+size(r%pcov)
            end if
            d=d+2
            if (allocated(r%fvec)) then
                counts(d:d+0)=shape(r%fvec)
                data(k:k+size(r%fvec)-1)=reshape(real(r%fvec,dp),[size(r%fvec)])
                k=k+size(r%fvec)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            data(k)=real(r%nfev,dp)
            k=k+1
            data(k)=real(r%njev,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        end select
    end subroutine least_squares_reference
    recursive subroutine residual(x,f)
        real(dp), intent(in) :: x(:) !! shape (2); intercept and slope
        real(dp), intent(out) :: f(:) !! shape (3); residual at t=0,1,2
        f=x(1)+x(2)*[0.0_dp,1.0_dp,2.0_dp]-[1.0_dp,3.0_dp,5.0_dp]
    end subroutine
    recursive subroutine complex_residual(x,f)
        complex(dp), intent(in) :: x(:) !! shape (2); analytic model parameters
        complex(dp), intent(out) :: f(:) !! shape (3); analytic residual continuation
        f=x(1)+x(2)*[0.0_dp,1.0_dp,2.0_dp]-[1.0_dp,3.0_dp,5.0_dp]
    end subroutine
    recursive subroutine jacobian(x,j)
        real(dp), intent(in) :: x(:) !! shape (2); current parameters
        real(dp), intent(out) :: j(:,:) !! shape (3,2); residual Jacobian
        j(:,1)=1
        j(:,2)=[0.0_dp,1.0_dp,2.0_dp]
    end subroutine
    recursive subroutine jmv(x,v,y)
        real(dp), intent(in) :: x(:) !! shape (2); current parameters
        real(dp), intent(in) :: v(:) !! shape (2); parameter direction
        real(dp), intent(out) :: y(:) !! shape (3); Jacobian product
        y=v(1)+v(2)*[0.0_dp,1.0_dp,2.0_dp]
    end subroutine
    recursive subroutine jrmv(x,v,y)
        real(dp), intent(in) :: x(:) !! shape (2); current parameters
        real(dp), intent(in) :: v(:) !! shape (3); residual direction
        real(dp), intent(out) :: y(:) !! shape (2); transposed Jacobian product
        y=[sum(v),v(2)+2*v(3)]
    end subroutine
    recursive subroutine model(t,p,y)
        real(dp), intent(in) :: t(:) !! independent observations
        real(dp), intent(in) :: p(:) !! shape (2); intercept and slope
        real(dp), intent(out) :: y(:) !! shape (size(t)); model values
        y=p(1)+p(2)*t
    end subroutine
    recursive subroutine complex_model(t,p,y)
        real(dp), intent(in) :: t(:) !! independent observations
        complex(dp), intent(in) :: p(:) !! shape (2); analytic model parameters
        complex(dp), intent(out) :: y(:) !! shape (size(t)); analytic model values
        y=p(1)+p(2)*t
    end subroutine
    recursive subroutine model_jacobian(t,p,j)
        real(dp), intent(in) :: t(:) !! independent observations
        real(dp), intent(in) :: p(:) !! shape (2); intercept and slope
        real(dp), intent(out) :: j(:,:) !! shape (size(t),2); model Jacobian
        j(:,1)=1
        j(:,2)=t
    end subroutine
    recursive subroutine linear_loss(z,r0,r1,r2)
        !! All four array lengths agree; empty arrays are permitted.
        real(dp), intent(in) :: z(:) !! squared residuals
        real(dp), intent(out) :: r0(:) !! shape (size(z)); loss values
        real(dp), intent(out) :: r1(:) !! shape (size(z)); first derivative
        real(dp), intent(out) :: r2(:) !! shape (size(z)); second derivative
        r0=z
        r1=1
        r2=0
    end subroutine
    recursive logical function proceed(x,f,cost,nit,nfev) result(stop)
        real(dp), intent(in) :: x(:) !! parameter vector
        real(dp), intent(in) :: f(:) !! independent residual vector
        real(dp), intent(in) :: cost !! native cost
        integer, intent(in) :: nit !! completed iterations
        integer, intent(in) :: nfev !! residual evaluations
        stop=.false.
    end function
    recursive logical function halt(x,f,cost,nit,nfev) result(stop)
        real(dp), intent(in) :: x(:) !! parameter vector
        real(dp), intent(in) :: f(:) !! independent residual vector
        real(dp), intent(in) :: cost !! native cost
        integer, intent(in) :: nit !! completed iterations
        integer, intent(in) :: nfev !! residual evaluations
        stop=.true.
    end function
end module scifort_test_least_squares_reference
