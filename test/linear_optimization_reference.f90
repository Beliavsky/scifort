! SPDX-License-Identifier: MIT
! Direct native result snapshots for interface validation.
module scifort_test_linear_optimization_reference
    use iso_c_binding, only : c_int, c_double
    use ieee_arithmetic, only : ieee_value, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_optimize_linear_least_squares, only : linear_lsq_result, lsq_linear
    use scifort_optimize_linear_least_squares_slsqp, only : lsq_linear_slsqp
    use scifort_optimize_isotonic, only : isotonic_result, isotonic_regression
    use scifort_optimize_quadratic_assignment, only : qap_result, quadratic_assignment
    use scifort_optimize_linprog, only : linprog_result, linprog
    use scifort_optimize_milp, only : milp_result, milp
    implicit none
    private
    public :: linear_optimization_reference
contains
    recursive subroutine linear_optimization_reference(which,data,counts,text) bind(c)
        integer(c_int), value, intent(in) :: which !! selected native case
        real(c_double), intent(out) :: data(128) !! packed native fields
        integer(c_int), intent(out) :: counts(32) !! native array extents
        integer(c_int), intent(out) :: text(180) !! complete native message, blank-padded
        real(dp) :: a2(3,2),b2(3),a3(3,3),b3(3,3),inf
        integer :: k,d,i
        a2=reshape([1.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp],[3,2])
        b2=[2.0_dp,1.0_dp,1.0_dp]
        a3=reshape([0.0_dp,3.0_dp,5.0_dp,1.0_dp,0.0_dp,6.0_dp,2.0_dp,4.0_dp,0.0_dp],[3,3])
        b3=a3(3:1:-1,3:1:-1)
        inf=ieee_value(0.0_dp,ieee_positive_inf)
        data=0
        counts=0
        text=32
        k=1
        d=1
        select case(which)
        case(0)
        block
            type(linear_lsq_result) :: r
            r=lsq_linear(a2,b2,lower=[0.0_dp,0.0_dp],upper=[1.0_dp,inf])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%fun)) then
                counts(d)=size(r%fun)
                data(k:k+size(r%fun)-1)=real(r%fun,dp)
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%grad)) then
                counts(d)=size(r%grad)
                data(k:k+size(r%grad)-1)=real(r%grad,dp)
                k=k+size(r%grad)
            end if
            d=d+1
            if (allocated(r%active_mask)) then
                counts(d)=size(r%active_mask)
                data(k:k+size(r%active_mask)-1)=real(r%active_mask,dp)
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            data(k)=real(r%optimality,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(1)
        block
            type(linear_lsq_result) :: r
            r=lsq_linear_slsqp(a2,b2,[0.0_dp,0.0_dp],[1.0_dp,inf])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%fun)) then
                counts(d)=size(r%fun)
                data(k:k+size(r%fun)-1)=real(r%fun,dp)
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%grad)) then
                counts(d)=size(r%grad)
                data(k:k+size(r%grad)-1)=real(r%grad,dp)
                k=k+size(r%grad)
            end if
            d=d+1
            if (allocated(r%active_mask)) then
                counts(d)=size(r%active_mask)
                data(k:k+size(r%active_mask)-1)=real(r%active_mask,dp)
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            data(k)=real(r%optimality,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(2)
        block
            type(isotonic_result) :: r
            r=isotonic_regression([3.0_dp,1.0_dp,2.0_dp,4.0_dp],weights=[1.0_dp,2.0_dp,1.0_dp,3.0_dp])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%weights)) then
                counts(d)=size(r%weights)
                data(k:k+size(r%weights)-1)=real(r%weights,dp)
                k=k+size(r%weights)
            end if
            d=d+1
            if (allocated(r%blocks)) then
                counts(d)=size(r%blocks)
                data(k:k+size(r%blocks)-1)=real(r%blocks,dp)
                k=k+size(r%blocks)
            end if
            d=d+1
            data(k)=real(r%status,dp)
            k=k+1
        end block
        case(3)
        block
            type(qap_result) :: r
            r=quadratic_assignment(a3,b3,method='faq',maximize=.true.,partial_match=reshape([1,2],[1,2]),p0=reshape([0.5_dp, &
                & 0.5_dp,0.5_dp,0.5_dp],[2,2]))
            if (allocated(r%col_ind)) then
                counts(d)=size(r%col_ind)
                data(k:k+size(r%col_ind)-1)=real(r%col_ind,dp)
                k=k+size(r%col_ind)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
        end block
        case(4)
        block
            type(qap_result) :: r
            r=quadratic_assignment(a3,b3,method='2opt',maximize=.true.,partial_match=reshape([1,2],[1,2]), &
                & partial_guess=reshape([2,3],[1,2]))
            if (allocated(r%col_ind)) then
                counts(d)=size(r%col_ind)
                data(k:k+size(r%col_ind)-1)=real(r%col_ind,dp)
                k=k+size(r%col_ind)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
        end block
        case(5)
        block
            type(linprog_result) :: r
            r=linprog([-1.0_dp,-1.0_dp],a_ub=reshape([1.0_dp,4.0_dp,2.0_dp,2.0_dp],[2,2]),b_ub=[4.0_dp,12.0_dp])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%slack)) then
                counts(d)=size(r%slack)
                data(k:k+size(r%slack)-1)=real(r%slack,dp)
                k=k+size(r%slack)
            end if
            d=d+1
            if (allocated(r%con)) then
                counts(d)=size(r%con)
                data(k:k+size(r%con)-1)=real(r%con,dp)
                k=k+size(r%con)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(6)
        block
            type(milp_result) :: r
            r=milp([-1.0_dp,-2.0_dp],integrality=[1,1],a=reshape([1.0_dp,1.0_dp],[1,2]),b_l=[-inf],b_u=[2.5_dp],upper=[3.0_dp, &
                & 3.0_dp])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%mip_dual_bound,dp)
            k=k+1
            data(k)=real(r%mip_gap,dp)
            k=k+1
            data(k)=real(r%mip_node_count,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(7)
        block
            type(linear_lsq_result) :: r
            r=lsq_linear(a2,b2,lower=[0.0_dp,0.0_dp],upper=[1.0_dp,inf],maxiter=0)
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%fun)) then
                counts(d)=size(r%fun)
                data(k:k+size(r%fun)-1)=real(r%fun,dp)
                k=k+size(r%fun)
            end if
            d=d+1
            if (allocated(r%grad)) then
                counts(d)=size(r%grad)
                data(k:k+size(r%grad)-1)=real(r%grad,dp)
                k=k+size(r%grad)
            end if
            d=d+1
            if (allocated(r%active_mask)) then
                counts(d)=size(r%active_mask)
                data(k:k+size(r%active_mask)-1)=real(r%active_mask,dp)
                k=k+size(r%active_mask)
            end if
            d=d+1
            data(k)=real(r%cost,dp)
            k=k+1
            data(k)=real(r%optimality,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(8)
        block
            type(isotonic_result) :: r
            r=isotonic_regression([1.0_dp],weights=[0.0_dp])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%weights)) then
                counts(d)=size(r%weights)
                data(k:k+size(r%weights)-1)=real(r%weights,dp)
                k=k+size(r%weights)
            end if
            d=d+1
            if (allocated(r%blocks)) then
                counts(d)=size(r%blocks)
                data(k:k+size(r%blocks)-1)=real(r%blocks,dp)
                k=k+size(r%blocks)
            end if
            d=d+1
            data(k)=real(r%status,dp)
            k=k+1
        end block
        case(9)
        block
            type(linprog_result) :: r
            r=linprog([1.0_dp,1.0_dp],a_ub=reshape([1.0_dp,1.0_dp],[1,2]))
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            if (allocated(r%slack)) then
                counts(d)=size(r%slack)
                data(k:k+size(r%slack)-1)=real(r%slack,dp)
                k=k+size(r%slack)
            end if
            d=d+1
            if (allocated(r%con)) then
                counts(d)=size(r%con)
                data(k:k+size(r%con)-1)=real(r%con,dp)
                k=k+size(r%con)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(10)
        block
            type(milp_result) :: r
            r=milp([1.0_dp],integrality=[4])
            if (allocated(r%x)) then
                counts(d)=size(r%x)
                data(k:k+size(r%x)-1)=real(r%x,dp)
                k=k+size(r%x)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%mip_dual_bound,dp)
            k=k+1
            data(k)=real(r%mip_gap,dp)
            k=k+1
            data(k)=real(r%mip_node_count,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
            do i=1,len(r%message)
                text(i)=iachar(r%message(i:i))
            end do
        end block
        case(11)
        block
            type(qap_result) :: r
            r=quadratic_assignment(a3,b3,partial_match=reshape([1,1,1,2],[2,2]))
            if (allocated(r%col_ind)) then
                counts(d)=size(r%col_ind)
                data(k:k+size(r%col_ind)-1)=real(r%col_ind,dp)
                k=k+size(r%col_ind)
            end if
            d=d+1
            data(k)=real(r%fun,dp)
            k=k+1
            data(k)=real(r%nit,dp)
            k=k+1
            data(k)=real(r%status,dp)
            k=k+1
            data(k)=real(merge(1,0,r%success),dp)
            k=k+1
        end block
        end select
    end subroutine linear_optimization_reference
end module scifort_test_linear_optimization_reference
