! SPDX-License-Identifier: MIT
! Original SciFort serialization for tensor-product coordinate vectors.
module scifort_spline_nd_tensor_transport
    use, intrinsic :: iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_signal_spline_nd, only: spline_interpolation_plan, spline_axis_grid, &
        evaluate_spline_plan_tensor_nd
    implicit none
    private
    public :: tensor_real, tensor_complex
contains
    recursive subroutine pack_axes(lengths, coordinates, grid, status)
        !! d=size(lengths) is in 1..15; every length is positive.
        !! nc=size(coordinates)=sum(int(lengths,int64)); empty axes are invalid.
        !! grid is allocated with d entries only after length validation.
        integer, intent(in) :: lengths(:) !! shape (d); coordinate count for each axis
        real(dp), intent(in) :: coordinates(:) !! shape (nc); concatenated one-based axes
        type(spline_axis_grid), allocatable, intent(out) :: grid(:) !! shape (d) on success
        integer, intent(out) :: status !! zero success; invalid lengths 9; allocation failure 8
        integer(int64) :: total, first, last
        integer :: d, info

        status=9
        if (size(lengths)<1 .or. size(lengths)>15) return
        if (any(lengths<1)) return
        total=0_int64
        do d=1,size(lengths)
            total=total+int(lengths(d),int64)
        end do
        if (total/=size(coordinates,kind=int64)) return
        status=8
        allocate(grid(size(lengths)),stat=info)
        if (info/=0) return
        first=1_int64
        do d=1,size(lengths)
            allocate(grid(d)%coordinates(lengths(d)),stat=info)
            if (info/=0) return
            last=first+int(lengths(d),int64)-1_int64
            grid(d)%coordinates=coordinates(first:last)
            first=last+1_int64
        end do
        status=0
    end subroutine pack_axes

    recursive subroutine tensor_real(plan, lengths, coordinates, y, status)
        !! d=size(lengths)=rank(y) is in 1..15; tj=size(y,j)=lengths(j)>=1.
        !! nc=size(coordinates)=sum(int(lengths,int64)); plan has source rank d.
        type(spline_interpolation_plan), intent(in) :: plan !! prepared real source cache
        integer, intent(in) :: lengths(:) !! shape (d); destination coordinate-axis counts
        real(dp), intent(in) :: coordinates(:) !! shape (nc); concatenated one-based axes
        real(dp), intent(out) :: y(..) !! shape (t1,...,td); tensor-product sampled values
        integer, intent(out) :: status !! native status; serialization 9; allocation failure 8
        type(spline_axis_grid), allocatable :: grid(:)

        status=9
        if (rank(y)/=size(lengths)) return
        if (any(shape(y)/=lengths)) return
        call pack_axes(lengths,coordinates,grid,status)
        if (status/=0) return
        call evaluate_spline_plan_tensor_nd(plan,grid,y,status)
    end subroutine tensor_real

    recursive subroutine tensor_complex(plan, lengths, coordinates, y, status)
        !! d=size(lengths)=rank(y) is in 1..15; tj=size(y,j)=lengths(j)>=1.
        !! nc=size(coordinates)=sum(int(lengths,int64)); plan has source rank d.
        type(spline_interpolation_plan), intent(in) :: plan !! prepared complex source cache
        integer, intent(in) :: lengths(:) !! shape (d); destination coordinate-axis counts
        real(dp), intent(in) :: coordinates(:) !! shape (nc); concatenated one-based axes
        complex(dp), intent(out) :: y(..) !! shape (t1,...,td); tensor-product sampled values
        integer, intent(out) :: status !! native status; serialization 9; allocation failure 8
        type(spline_axis_grid), allocatable :: grid(:)

        status=9
        if (rank(y)/=size(lengths)) return
        if (any(shape(y)/=lengths)) return
        call pack_axes(lengths,coordinates,grid,status)
        if (status/=0) return
        call evaluate_spline_plan_tensor_nd(plan,grid,y,status)
    end subroutine tensor_complex
end module scifort_spline_nd_tensor_transport
