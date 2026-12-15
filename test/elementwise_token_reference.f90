! SPDX-License-Identifier: MIT
! Compare foreign typed/indexed callbacks with the original shaped native APIs.
module elementwise_token_reference
    use iso_c_binding, only: c_int,c_double
    use iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_optimize_elementwise_batch, only: elementwise_typed_argument, &
        elementwise_typed_argument_from
    use scifort_optimize_root_scalar, only: find_root_result,bracket_root_result, &
        find_root_vectorized_args_into,bracket_root_vectorized_args_into, &
        find_root_vectorized_indexed_args_into,bracket_root_vectorized_indexed_args_into
    use scifort_optimize_minimize_scalar, only: find_minimum_result,bracket_minimum_result, &
        find_minimum_vectorized_args_into,bracket_minimum_vectorized_args_into, &
        find_minimum_vectorized_indexed_args_into,bracket_minimum_vectorized_indexed_args_into
    implicit none
    private
    public :: token_reference
    type :: metadata
        real(dp) :: bias=0.25_dp
    end type metadata
contains
    recursive subroutine token_reference(which,values,counts,used) bind(c)
        integer(c_int), value, intent(in) :: which !! method 0:3 typed; 4:7 indexed
        real(c_double), intent(out) :: values(6,12) !! copied lane diagnostics; unused columns zero
        integer(c_int), intent(out) :: counts(128) !! packed point count per callback
        integer(c_int), intent(out) :: used !! number of recorded callbacks
        integer(int64), parameter :: base=2_int64**60
        type(elementwise_typed_argument) :: args(4)
        type(metadata) :: data
        type(find_root_result) :: rr(2,3)
        type(find_minimum_result) :: mr(2,3)
        type(bracket_root_result) :: rb(2,3)
        type(bracket_minimum_result) :: mb(2,3)
        real(dp) :: bracket(2,2,3),triple(3,2,3),start(2,3)
        integer :: i,j
        args=[elementwise_typed_argument_from(reshape([base+1,base+2],[2,1])), &
            elementwise_typed_argument_from(['low ','high','low ']), &
            elementwise_typed_argument_from([.false.,.true.,.false.]), &
            elementwise_typed_argument_from(data)]
        do j=1,3
            do i=1,2
                bracket(:,i,j)=[-5.0_dp,5.0_dp]
                triple(:,i,j)=[-10.0_dp,0.0_dp,10.0_dp]
            end do
        end do
        used=0
        counts=0
        values=0
        select case(which)
        case (0)
            call find_root_vectorized_args_into(typed,bracket,args,rr)
            values(:,1)=reshape(rr%x,[6])
            values(:,2)=reshape(rr%f_x,[6])
            values(:,3)=reshape(rr%xl,[6])
            values(:,4)=reshape(rr%xr,[6])
            values(:,5)=reshape(rr%fl,[6])
            values(:,6)=reshape(rr%fr,[6])
            values(:,7)=reshape(rr%nit,[6])
            values(:,8)=reshape(rr%nfev,[6])
            values(:,9)=reshape(rr%status,[6])
            values(:,10)=reshape(merge(1.0_dp,0.0_dp,rr%success),[6])
        case (1)
            call find_minimum_vectorized_args_into(typed,triple,args,mr)
            values(:,1)=reshape(mr%x,[6])
            values(:,2)=reshape(mr%f_x,[6])
            values(:,3)=reshape(mr%xl,[6])
            values(:,4)=reshape(mr%xm,[6])
            values(:,5)=reshape(mr%xr,[6])
            values(:,6)=reshape(mr%fl,[6])
            values(:,7)=reshape(mr%fm,[6])
            values(:,8)=reshape(mr%fr,[6])
            values(:,9)=reshape(mr%nit,[6])
            values(:,10)=reshape(mr%nfev,[6])
            values(:,11)=reshape(mr%status,[6])
            values(:,12)=reshape(merge(1.0_dp,0.0_dp,mr%success),[6])
        case (2)
            start=-5.0_dp
            call bracket_root_vectorized_args_into(typed,start,args,rb,xr0=5.0_dp)
            values(:,1)=reshape(rb%xl,[6])
            values(:,2)=reshape(rb%xr,[6])
            values(:,3)=reshape(rb%fl,[6])
            values(:,4)=reshape(rb%fr,[6])
            values(:,5)=reshape(rb%nfev,[6])
            values(:,6)=reshape(rb%nit,[6])
            values(:,7)=reshape(rb%status,[6])
            values(:,8)=reshape(merge(1.0_dp,0.0_dp,rb%success),[6])
        case (3)
            start=0.0_dp
            call bracket_minimum_vectorized_args_into(typed,start,args,mb,xl0=-10.0_dp,xr0=10.0_dp)
            values(:,1)=reshape(mb%xl,[6])
            values(:,2)=reshape(mb%xm,[6])
            values(:,3)=reshape(mb%xr,[6])
            values(:,4)=reshape(mb%fl,[6])
            values(:,5)=reshape(mb%fm,[6])
            values(:,6)=reshape(mb%fr,[6])
            values(:,7)=reshape(mb%nit,[6])
            values(:,8)=reshape(mb%nfev,[6])
            values(:,9)=reshape(mb%status,[6])
            values(:,10)=reshape(merge(1.0_dp,0.0_dp,mb%success),[6])
        case (4)
            call find_root_vectorized_indexed_args_into(indexed,bracket,args,rr)
            values(:,1)=reshape(rr%x,[6])
            values(:,2)=reshape(rr%f_x,[6])
            values(:,3)=reshape(rr%xl,[6])
            values(:,4)=reshape(rr%xr,[6])
            values(:,5)=reshape(rr%fl,[6])
            values(:,6)=reshape(rr%fr,[6])
            values(:,7)=reshape(rr%nit,[6])
            values(:,8)=reshape(rr%nfev,[6])
            values(:,9)=reshape(rr%status,[6])
            values(:,10)=reshape(merge(1.0_dp,0.0_dp,rr%success),[6])
        case (5)
            call find_minimum_vectorized_indexed_args_into(indexed,triple,args,mr)
            values(:,1)=reshape(mr%x,[6])
            values(:,2)=reshape(mr%f_x,[6])
            values(:,3)=reshape(mr%xl,[6])
            values(:,4)=reshape(mr%xm,[6])
            values(:,5)=reshape(mr%xr,[6])
            values(:,6)=reshape(mr%fl,[6])
            values(:,7)=reshape(mr%fm,[6])
            values(:,8)=reshape(mr%fr,[6])
            values(:,9)=reshape(mr%nit,[6])
            values(:,10)=reshape(mr%nfev,[6])
            values(:,11)=reshape(mr%status,[6])
            values(:,12)=reshape(merge(1.0_dp,0.0_dp,mr%success),[6])
        case (6)
            start=-5.0_dp
            call bracket_root_vectorized_indexed_args_into(indexed,start,args,rb,xr0=5.0_dp)
            values(:,1)=reshape(rb%xl,[6])
            values(:,2)=reshape(rb%xr,[6])
            values(:,3)=reshape(rb%fl,[6])
            values(:,4)=reshape(rb%fr,[6])
            values(:,5)=reshape(rb%nfev,[6])
            values(:,6)=reshape(rb%nit,[6])
            values(:,7)=reshape(rb%status,[6])
            values(:,8)=reshape(merge(1.0_dp,0.0_dp,rb%success),[6])
        case (7)
            start=0.0_dp
            call bracket_minimum_vectorized_indexed_args_into(indexed,start,args,mb,xl0=-10.0_dp,xr0=10.0_dp)
            values(:,1)=reshape(mb%xl,[6])
            values(:,2)=reshape(mb%xm,[6])
            values(:,3)=reshape(mb%xr,[6])
            values(:,4)=reshape(mb%fl,[6])
            values(:,5)=reshape(mb%fm,[6])
            values(:,6)=reshape(mb%fr,[6])
            values(:,7)=reshape(mb%nit,[6])
            values(:,8)=reshape(mb%nfev,[6])
            values(:,9)=reshape(mb%status,[6])
            values(:,10)=reshape(merge(1.0_dp,0.0_dp,mb%success),[6])
        end select
    contains
        subroutine typed(x,parameters,fx)
            !! m=size(x)>=0; k=size(parameters)=4; every packed argument has m values.
            real(dp), intent(in) :: x(:) !! shape (m); native active points
            type(elementwise_typed_argument), intent(in) :: parameters(:) !! shape (4); packed values
            real(dp), intent(out) :: fx(:) !! shape (m); objective values
            integer :: offsets(4,size(x)),i
            do i=1,size(x)
                offsets(:,i)=i
            end do
            call evaluate(x,parameters,offsets,fx)
        end subroutine typed

        subroutine indexed(x,parameters,offsets,fx)
            !! m=size(x)>=0; four source snapshots retain their independent shapes.
            real(dp), intent(in) :: x(:) !! shape (m); native active points
            type(elementwise_typed_argument), intent(in) :: parameters(:) !! shape (4); original values
            integer, intent(in) :: offsets(:,:) !! shape (4,m); one-based source offsets
            real(dp), intent(out) :: fx(:) !! shape (m); objective values
            call evaluate(x,parameters,offsets,fx)
        end subroutine indexed

        subroutine evaluate(x,parameters,offsets,fx)
            !! m=size(x)>=0; offsets select valid scalar payloads in the four snapshots.
            real(dp), intent(in) :: x(:) !! shape (m); native active points
            type(elementwise_typed_argument), intent(in) :: parameters(:) !! shape (4); typed values
            integer, intent(in) :: offsets(:,:) !! shape (4,m); selected source offsets
            real(dp), intent(out) :: fx(:) !! shape (m); objective values
            real(dp) :: target
            integer :: i
            used=used+1
            if (used>size(counts)) error stop 'reference callback trace capacity'
            counts(used)=size(x)
            do i=1,size(x)
                select type(value=>parameters(1)%values(offsets(1,i))%value)
                type is(integer(int64))
                    target=real(value-base,dp)
                class default
                    error stop 'reference integer type'
                end select
                select type(value=>parameters(2)%values(offsets(2,i))%value)
                type is(character(len=*))
                    if (value=='high') then
                        target=target+0.25_dp
                    else
                        target=target+0.125_dp
                    end if
                class default
                    error stop 'reference character type'
                end select
                select type(value=>parameters(4)%values(offsets(4,i))%value)
                type is(metadata)
                    target=target+value%bias
                class default
                    error stop 'reference derived type'
                end select
                select type(value=>parameters(3)%values(offsets(3,i))%value)
                type is(logical)
                    if (value) target=target+0.5_dp
                class default
                    error stop 'reference logical type'
                end select
                fx(i)=x(i)-target
            end do
            if (mod(which,2)==1) fx=fx**2
        end subroutine evaluate
    end subroutine token_reference
end module elementwise_token_reference
