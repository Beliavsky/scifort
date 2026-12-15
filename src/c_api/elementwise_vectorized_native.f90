! SPDX-License-Identifier: MIT
! Project-specific flat preparation for existing vectorized solver APIs.
! Native algorithms, callback ordering and result codes remain in the providers.
module scifort_elementwise_vectorized_native
    use scifort_kinds, only: dp
    use scifort_optimize_elementwise_batch, only: elementwise_broadcast_optional, &
        elementwise_broadcast_arguments
    use scifort_optimize_root_scalar, only: find_root_result, bracket_root_result, &
        find_root_callback, elementwise_root_vector_function, elementwise_root_args_function, &
        find_root_vectorized_into, bracket_root_vectorized_into
    use scifort_optimize_minimize_scalar, only: find_minimum_result, bracket_minimum_result, &
        find_minimum_callback, elementwise_minimum_vector_function, &
        elementwise_minimum_args_function, find_minimum_vectorized_into, &
        bracket_minimum_vectorized_into
    implicit none
    private
    public :: find_root_flat
    public :: find_minimum_flat
    public :: bracket_root_flat
    public :: bracket_minimum_flat
contains
    recursive subroutine find_root_flat( &
            f,bracket,batch_shape,res,xatol,xrtol, &
            fatol,frtol,maxiter,callback,args,f_args)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(bracket,2) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/2 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! args has shape (nargs,optional grid axes), nargs>=1 and nargs*n<=huge(0).
        !! Absent args remains absent; f_args and args must be supplied together.
        procedure(elementwise_root_vector_function), optional &
            :: f !! borrowed packed objective; values have the same length as input points
        real(dp), intent(in) :: bracket(:,:) !! shape (2,n); initial bracket columns
        integer, intent(in) :: batch_shape(:) !! shape (r); original grid extents
        type(find_root_result), allocatable, intent(out) &
            :: res(:) !! shape (n); allocated native lane diagnostics, including numerical failure
        real(dp), intent(in), optional :: xatol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xrtol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: fatol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: frtol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        integer, intent(in), optional :: maxiter !! shared iteration limit >=0 (default 2046)
        procedure(find_root_callback), optional &
            :: callback !! borrowed scalar lane state; true stop output terminates a pending lane
        real(dp), intent(in), optional :: args(..) !! shape (nargs,trailing grid axes); parameter stack broadcast by native helpers
        procedure(elementwise_root_args_function), optional &
            :: f_args !! borrowed packed objective receiving points and their parameter columns
        real(dp), allocatable :: flat_xatol(:),flat_xrtol(:),flat_fatol(:),flat_frtol(:)
        real(dp), allocatable :: packed_args(:,:)
        integer, allocatable :: arg_dims(:)
        integer :: n
        logical :: valid

        n=size(bracket,2)
        allocate(res(n))
        if (.not.valid_grid(batch_shape,n)) return
        if (size(bracket,1)/=2) return
        valid=.true.
        call elementwise_broadcast_optional(xatol,batch_shape,flat_xatol,valid)
        call elementwise_broadcast_optional(xrtol,batch_shape,flat_xrtol,valid)
        call elementwise_broadcast_optional(fatol,batch_shape,flat_fatol,valid)
        call elementwise_broadcast_optional(frtol,batch_shape,flat_frtol,valid)
        if (present(args)) then
            arg_dims=shape(args)
            if (size(arg_dims)<1) return
            if (arg_dims(1)<1) return
            if (n>0) then
                if (arg_dims(1)>huge(0)/n) return
            end if
            call elementwise_broadcast_arguments(args,batch_shape,packed_args,valid)
        end if
        if (.not.valid) return
        call find_root_vectorized_into( &
            f=f,bracket=bracket,res=res, &
            xatol=flat_xatol,xrtol=flat_xrtol,fatol=flat_fatol, &
            frtol=flat_frtol,maxiter=maxiter,callback=callback, &
            args=packed_args,f_args=f_args)
    end subroutine find_root_flat

    recursive subroutine find_minimum_flat( &
            f,bracket,batch_shape,res,xatol,xrtol, &
            fatol,frtol,maxiter,callback,args,f_args)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(bracket,2) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/3 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! args has shape (nargs,optional grid axes), nargs>=1 and nargs*n<=huge(0).
        !! Absent args remains absent; f_args and args must be supplied together.
        procedure(elementwise_minimum_vector_function), optional &
            :: f !! borrowed packed objective; values have the same length as input points
        real(dp), intent(in) :: bracket(:,:) !! shape (3,n); initial bracket columns
        integer, intent(in) :: batch_shape(:) !! shape (r); original grid extents
        type(find_minimum_result), allocatable, intent(out) &
            :: res(:) !! shape (n); allocated native lane diagnostics, including numerical failure
        real(dp), intent(in), optional :: xatol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xrtol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: fatol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: frtol(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        integer, intent(in), optional :: maxiter !! shared iteration limit >=0 (default 100)
        procedure(find_minimum_callback), optional &
            :: callback !! borrowed scalar lane state; true stop output terminates a pending lane
        real(dp), intent(in), optional :: args(..) !! shape (nargs,trailing grid axes); parameter stack broadcast by native helpers
        procedure(elementwise_minimum_args_function), optional &
            :: f_args !! borrowed packed objective receiving points and their parameter columns
        real(dp), allocatable :: flat_xatol(:),flat_xrtol(:),flat_fatol(:),flat_frtol(:)
        real(dp), allocatable :: packed_args(:,:)
        integer, allocatable :: arg_dims(:)
        integer :: n
        logical :: valid

        n=size(bracket,2)
        allocate(res(n))
        if (.not.valid_grid(batch_shape,n)) return
        if (size(bracket,1)/=3) return
        valid=.true.
        call elementwise_broadcast_optional(xatol,batch_shape,flat_xatol,valid)
        call elementwise_broadcast_optional(xrtol,batch_shape,flat_xrtol,valid)
        call elementwise_broadcast_optional(fatol,batch_shape,flat_fatol,valid)
        call elementwise_broadcast_optional(frtol,batch_shape,flat_frtol,valid)
        if (present(args)) then
            arg_dims=shape(args)
            if (size(arg_dims)<1) return
            if (arg_dims(1)<1) return
            if (n>0) then
                if (arg_dims(1)>huge(0)/n) return
            end if
            call elementwise_broadcast_arguments(args,batch_shape,packed_args,valid)
        end if
        if (.not.valid) return
        call find_minimum_vectorized_into( &
            f=f,bracket=bracket,res=res, &
            xatol=flat_xatol,xrtol=flat_xrtol,fatol=flat_fatol, &
            frtol=flat_frtol,maxiter=maxiter,callback=callback, &
            args=packed_args,f_args=f_args)
    end subroutine find_minimum_flat

    recursive subroutine bracket_root_flat( &
            f,xl0,batch_shape,res,xr0,xmin, &
            xmax,factor,maxiter,args,f_args)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(xl0) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/2 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! args has shape (nargs,optional grid axes), nargs>=1 and nargs*n<=huge(0).
        !! Absent args remains absent; f_args and args must be supplied together.
        procedure(elementwise_root_vector_function), optional &
            :: f !! borrowed packed objective; values have the same length as input points
        real(dp), intent(in) :: xl0(:) !! shape (n); initial grid points
        integer, intent(in) :: batch_shape(:) !! shape (r); original grid extents
        type(bracket_root_result), allocatable, intent(out) &
            :: res(:) !! shape (n); allocated native lane diagnostics, including numerical failure
        real(dp), intent(in), optional :: xr0(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmin(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmax(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: factor(..) !! shape broadcasts to batch_shape; finite >1 (default 2)
        integer, intent(in), optional :: maxiter !! shared iteration limit >=0 (default 1000)
        real(dp), intent(in), optional :: args(..) !! shape (nargs,trailing grid axes); parameter stack broadcast by native helpers
        procedure(elementwise_root_args_function), optional &
            :: f_args !! borrowed packed objective receiving points and their parameter columns
        real(dp), allocatable :: flat_xr0(:),flat_xmin(:),flat_xmax(:),flat_factor(:)
        real(dp), allocatable :: packed_args(:,:)
        integer, allocatable :: arg_dims(:)
        integer :: n
        logical :: valid

        n=size(xl0)
        allocate(res(n))
        if (.not.valid_grid(batch_shape,n)) return
        valid=.true.
        call elementwise_broadcast_optional(xr0,batch_shape,flat_xr0,valid)
        call elementwise_broadcast_optional(xmin,batch_shape,flat_xmin,valid)
        call elementwise_broadcast_optional(xmax,batch_shape,flat_xmax,valid)
        call elementwise_broadcast_optional(factor,batch_shape,flat_factor,valid)
        if (present(args)) then
            arg_dims=shape(args)
            if (size(arg_dims)<1) return
            if (arg_dims(1)<1) return
            if (n>0) then
                if (arg_dims(1)>huge(0)/n) return
            end if
            call elementwise_broadcast_arguments(args,batch_shape,packed_args,valid)
        end if
        if (.not.valid) return
        call bracket_root_vectorized_into( &
            f=f,xl0=xl0,res=res, &
            xr0=flat_xr0,xmin=flat_xmin,xmax=flat_xmax, &
            factor=flat_factor,maxiter=maxiter,args=packed_args, &
            f_args=f_args)
    end subroutine bracket_root_flat

    recursive subroutine bracket_minimum_flat( &
            f,xm0,batch_shape,res,xl0,xr0, &
            xmin,xmax,factor,maxiter,args,f_args)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(xm0) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/3 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! args has shape (nargs,optional grid axes), nargs>=1 and nargs*n<=huge(0).
        !! Absent args remains absent; f_args and args must be supplied together.
        procedure(elementwise_minimum_vector_function), optional &
            :: f !! borrowed packed objective; values have the same length as input points
        real(dp), intent(in) :: xm0(:) !! shape (n); initial grid points
        integer, intent(in) :: batch_shape(:) !! shape (r); original grid extents
        type(bracket_minimum_result), allocatable, intent(out) &
            :: res(:) !! shape (n); allocated native lane diagnostics, including numerical failure
        real(dp), intent(in), optional :: xl0(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xr0(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmin(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmax(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: factor(..) !! shape broadcasts to batch_shape; finite >1 (default 2)
        integer, intent(in), optional :: maxiter !! shared iteration limit >=0 (default 1000)
        real(dp), intent(in), optional :: args(..) !! shape (nargs,trailing grid axes); parameter stack broadcast by native helpers
        procedure(elementwise_minimum_args_function), optional &
            :: f_args !! borrowed packed objective receiving points and their parameter columns
        real(dp), allocatable :: flat_xl0(:),flat_xr0(:),flat_xmin(:),flat_xmax(:),flat_factor(:)
        real(dp), allocatable :: packed_args(:,:)
        integer, allocatable :: arg_dims(:)
        integer :: n
        logical :: valid

        n=size(xm0)
        allocate(res(n))
        if (.not.valid_grid(batch_shape,n)) return
        valid=.true.
        call elementwise_broadcast_optional(xl0,batch_shape,flat_xl0,valid)
        call elementwise_broadcast_optional(xr0,batch_shape,flat_xr0,valid)
        call elementwise_broadcast_optional(xmin,batch_shape,flat_xmin,valid)
        call elementwise_broadcast_optional(xmax,batch_shape,flat_xmax,valid)
        call elementwise_broadcast_optional(factor,batch_shape,flat_factor,valid)
        if (present(args)) then
            arg_dims=shape(args)
            if (size(arg_dims)<1) return
            if (arg_dims(1)<1) return
            if (n>0) then
                if (arg_dims(1)>huge(0)/n) return
            end if
            call elementwise_broadcast_arguments(args,batch_shape,packed_args,valid)
        end if
        if (.not.valid) return
        call bracket_minimum_vectorized_into( &
            f=f,xm0=xm0,res=res, &
            xl0=flat_xl0,xr0=flat_xr0,xmin=flat_xmin, &
            xmax=flat_xmax,factor=flat_factor,maxiter=maxiter, &
            args=packed_args,f_args=f_args)
    end subroutine bracket_minimum_flat

    pure function valid_grid(extents,n) result(valid)
        !! Empty metadata represents one scalar; nonzero products must fit default integer.
        integer, intent(in) :: extents(:) !! nonnegative grid extents; length unrestricted
        integer, intent(in) :: n !! required flat problem count, >=0
        logical :: valid
        integer :: product_nonzero,i
        valid=.false.
        if (n<0.or.any(extents<0)) return
        product_nonzero=1
        do i=1,size(extents)
            if (extents(i)==0) cycle
            if (product_nonzero>huge(0)/extents(i)) return
            product_nonzero=product_nonzero*extents(i)
        end do
        if (any(extents==0)) then
            valid=n==0
        else
            valid=n==product_nonzero
        end if
    end function valid_grid
end module scifort_elementwise_vectorized_native
