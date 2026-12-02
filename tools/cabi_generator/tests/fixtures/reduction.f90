! SPDX-License-Identifier: MIT
module example_reduction
    use iso_c_binding, only: c_double
    implicit none
    private
    public :: reduce_sum
contains
    subroutine reduce_sum(packed,extents,factor,along,retained,bias,totals,shape_out,rank_out,status)
        !! @dimension n = size(packed)
        !! @require n >= 0
        !! @dimension r = size(extents)
        !! @require r >= 0
        !! @dimension k = size(totals)
        !! @require k >= 0
        !! r is in [1,4]; extents are nonnegative with product n.
        !! k is one for along=0, otherwise the product of unreduced extents.
        !! shape_out has r entries; empty input and retained extents are permitted.
        real(c_double),intent(in) :: packed(:) !! shape (n); flat observations
        integer,intent(in) :: extents(:) !! shape (r); original dimensions
        real(c_double),intent(in) :: factor !! multiplicative weight
        integer,intent(in) :: along !! zero for all, otherwise one-based axis
        integer,intent(in) :: retained !! zero drops axes, one keeps singleton axes
        real(c_double),intent(in) :: bias !! additive offset per result
        real(c_double),intent(out) :: totals(:) !! shape (k); weighted slice sums
        integer,intent(out) :: shape_out(:) !! shape (r); meaningful prefix followed by zeros
        integer,intent(out) :: rank_out !! meaningful result rank
        integer,intent(out) :: status !! zero for valid input; one for shapes, two for options
        integer :: r,d,j,i,idx,base,rem,count,strides(4),reduced(4),nr
        status=1
        r=size(extents)
        if (r<1 .or. r>4) return
        if (any(extents<0) .or. size(shape_out)/=r) return
        if (product(extents)/=size(packed)) return
        status=2
        if (along<0 .or. along>r) return
        if (retained/=0 .and. retained/=1) return
        shape_out=0
        if (along==0) then
            status=1
            if (size(totals)/=1) return
            rank_out=0
            if (retained==1) then
                rank_out=r
                shape_out=1
            end if
            totals=factor*sum(packed)+bias
        else
            nr=0
            do d=1,r
                if (d==along) cycle
                nr=nr+1
                reduced(nr)=extents(d)
            end do
            count=product(reduced(:nr))
            status=1
            if (size(totals)/=count) return
            rank_out=nr
            if (retained==1) then
                rank_out=r
                shape_out=extents
                shape_out(along)=1
            else
                shape_out(:nr)=reduced(:nr)
            end if
            totals=bias
            if (size(packed)>0) then
                strides(1)=1
                do d=2,r
                    strides(d)=strides(d-1)*extents(d-1)
                end do
                do i=0,count-1
                    rem=i
                    base=1
                    do d=1,r
                        if (d==along) cycle
                        idx=mod(rem,extents(d))
                        rem=rem/extents(d)
                        base=base+idx*strides(d)
                    end do
                    do j=0,extents(along)-1
                        totals(i+1)=totals(i+1)+factor*packed(base+j*strides(along))
                    end do
                end do
            end if
        end if
        status=0
    end subroutine reduce_sum
end module example_reduction
