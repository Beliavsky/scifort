! SPDX-License-Identifier: MIT
! Project-specific flat preparation for existing vectorized solver APIs.
! Native algorithms, callback ordering and result codes remain in the providers.
module scifort_elementwise_token_native
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use scifort_kinds, only: dp
    use scifort_optimize_elementwise_batch, only: elementwise_broadcast_optional, &
        elementwise_typed_argument, elementwise_typed_argument_from, &
        elementwise_broadcast_typed_argument_list, elementwise_pack_typed_arguments
    use scifort_optimize_root_scalar, only: find_root_result, bracket_root_result, &
        find_root_callback, elementwise_root_vector_function, elementwise_root_args_function, &
        find_root_vectorized_into, bracket_root_vectorized_into
    use scifort_optimize_minimize_scalar, only: find_minimum_result, bracket_minimum_result, &
        find_minimum_callback, elementwise_minimum_vector_function, &
        elementwise_minimum_args_function, find_minimum_vectorized_into, &
        bracket_minimum_vectorized_into
    implicit none
    private
    public :: token_argument, token_argument_from, elementwise_token_function
    public :: find_root_typed
    public :: find_minimum_typed
    public :: bracket_root_typed
    public :: bracket_minimum_typed
    public :: find_root_indexed
    public :: find_minimum_indexed
    public :: bracket_root_indexed
    public :: bracket_minimum_indexed
    type :: token_argument
        integer, allocatable, private :: tokens(:) !! original foreign value identifiers
        integer, allocatable, private :: token_shape(:) !! original parameter dimensions
        integer :: status=1 !! zero after validated construction
    end type token_argument
    abstract interface
        subroutine elementwise_token_function(x,identifiers,fx)
            import dp
            implicit none
            !! m=size(x)>=0; k=size(identifiers,1)>=1; every column pairs with one point.
            real(dp), intent(in) :: x(:) !! shape (m); packed objective points
            integer, intent(in) :: identifiers(:,:) !! shape (k,m); value IDs or source offsets
            real(dp), intent(out) :: fx(:) !! shape (m); caller objective values
        end subroutine elementwise_token_function
    end interface
contains
    recursive function token_argument_from(tokens,token_shape) result(argument)
        !! Copy identifiers and validate their scalar/array shape before committing.
        !! n=size(tokens)>=0; r=size(token_shape) in 0:15; product(token_shape)=n.
        !! Empty shape means one scalar. Empty extents are permitted.
        integer, intent(in) :: tokens(:) !! shape (n); caller-defined integer value identifiers
        integer, intent(in) :: token_shape(:) !! shape (r); nonnegative original extents
        type(token_argument) :: argument !! owned identifiers and shape; status zero on success
        if (size(token_shape)>15) return
        if (.not.valid_grid(token_shape,size(tokens))) return
        argument%tokens=tokens
        argument%token_shape=token_shape
        argument%status=0
    end function token_argument_from

    recursive subroutine make_snapshot(argument,snapshot)
        !! The caller has validated the owner; ranks zero through fifteen are supported.
        type(token_argument), intent(in) :: argument !! initialized identifier/shape snapshot
        type(elementwise_typed_argument), intent(out) :: snapshot !! native integer payloads
        select case (size(argument%token_shape))
        case (0)
            snapshot=elementwise_typed_argument_from(argument%tokens(1))
        case (1)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:1)))
        case (2)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:2)))
        case (3)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:3)))
        case (4)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:4)))
        case (5)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:5)))
        case (6)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:6)))
        case (7)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:7)))
        case (8)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:8)))
        case (9)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:9)))
        case (10)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:10)))
        case (11)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:11)))
        case (12)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:12)))
        case (13)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:13)))
        case (14)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:14)))
        case (15)
            snapshot=elementwise_typed_argument_from( &
                reshape(argument%tokens,argument%token_shape(1:15)))
        end select
    end subroutine make_snapshot

    recursive subroutine prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        !! k=size(arguments)>=1; n=product(batch_shape)>=0; k*n fits default integer.
        !! Each source has its own trailing-axis broadcast shape; invalid owners are rejected.
        type(token_argument), intent(in) :: arguments(:) !! shape (k); immutable identifiers
        integer, intent(in) :: batch_shape(:) !! unrestricted length; valid nonnegative grid extents
        type(elementwise_typed_argument), allocatable, intent(out) &
            :: flat_arguments(:) !! shape (k); native snapshots expanded to n lanes
        integer, allocatable, intent(out) :: source_indices(:,:) !! shape (k,n); original offsets
        logical, intent(inout) :: valid !! false on malformed owners or incompatible broadcasting
        type(elementwise_typed_argument), allocatable :: original(:)
        integer :: i
        if (.not.valid) return
        if (size(arguments)<1) then
            valid=.false.
            return
        end if
        allocate(original(size(arguments)))
        do i=1,size(arguments)
            if (arguments(i)%status/=0.or..not.allocated(arguments(i)%tokens) &
                    .or..not.allocated(arguments(i)%token_shape)) then
                valid=.false.
                return
            end if
            if (size(arguments(i)%token_shape)>15) then
                valid=.false.
                return
            end if
            if (.not.valid_grid(arguments(i)%token_shape,size(arguments(i)%tokens))) then
                valid=.false.
                return
            end if
            call make_snapshot(arguments(i),original(i))
        end do
        call elementwise_broadcast_typed_argument_list(original,batch_shape,source_indices,valid)
        if (.not.valid) return
        call elementwise_pack_typed_arguments(original,source_indices,flat_arguments)
    end subroutine prepare_arguments

    recursive subroutine find_root_typed( &
            f_typed,bracket,batch_shape,arguments,res,xatol,xrtol, &
            fatol,frtol,maxiter,callback)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(bracket,2) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/2 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_typed.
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
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_typed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xatol(:),flat_xrtol(:),flat_fatol(:),flat_frtol(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call find_root_vectorized_into( &
            bracket=bracket,res=res, &
            xatol=flat_xatol,xrtol=flat_xrtol,fatol=flat_fatol, &
            frtol=flat_frtol,maxiter=maxiter,callback=callback, &
            typed_args=flat_arguments,f_typed=native_typed)
    contains
        recursive subroutine native_typed(x,args,fx)
            !! m=size(x)>=0; k=size(args)>=1; each argument contains m packed integer IDs.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); packed IDs
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: identifiers(:,:)
            integer :: i,j
            allocate(identifiers(size(args),size(x)))
            do j=1,size(x)
                do i=1,size(args)
                    select type(value => args(i)%values(j)%value)
                    type is(integer)
                        identifiers(i,j)=value
                    class default
                        fx=ieee_value(0.0_dp,ieee_quiet_nan)
                        return
                    end select
                end do
            end do
            call f_typed(x,identifiers,fx)
        end subroutine native_typed
    end subroutine find_root_typed

    recursive subroutine find_minimum_typed( &
            f_typed,bracket,batch_shape,arguments,res,xatol,xrtol, &
            fatol,frtol,maxiter,callback)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(bracket,2) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/3 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_typed.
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
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_typed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xatol(:),flat_xrtol(:),flat_fatol(:),flat_frtol(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call find_minimum_vectorized_into( &
            bracket=bracket,res=res, &
            xatol=flat_xatol,xrtol=flat_xrtol,fatol=flat_fatol, &
            frtol=flat_frtol,maxiter=maxiter,callback=callback, &
            typed_args=flat_arguments,f_typed=native_typed)
    contains
        recursive subroutine native_typed(x,args,fx)
            !! m=size(x)>=0; k=size(args)>=1; each argument contains m packed integer IDs.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); packed IDs
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: identifiers(:,:)
            integer :: i,j
            allocate(identifiers(size(args),size(x)))
            do j=1,size(x)
                do i=1,size(args)
                    select type(value => args(i)%values(j)%value)
                    type is(integer)
                        identifiers(i,j)=value
                    class default
                        fx=ieee_value(0.0_dp,ieee_quiet_nan)
                        return
                    end select
                end do
            end do
            call f_typed(x,identifiers,fx)
        end subroutine native_typed
    end subroutine find_minimum_typed

    recursive subroutine bracket_root_typed( &
            f_typed,xl0,batch_shape,arguments,res,xr0,xmin, &
            xmax,factor,maxiter)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(xl0) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/2 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_typed.
        real(dp), intent(in) :: xl0(:) !! shape (n); initial grid points
        integer, intent(in) :: batch_shape(:) !! shape (r); original grid extents
        type(bracket_root_result), allocatable, intent(out) &
            :: res(:) !! shape (n); allocated native lane diagnostics, including numerical failure
        real(dp), intent(in), optional :: xr0(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmin(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmax(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: factor(..) !! shape broadcasts to batch_shape; finite >1 (default 2)
        integer, intent(in), optional :: maxiter !! shared iteration limit >=0 (default 1000)
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_typed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xr0(:),flat_xmin(:),flat_xmax(:),flat_factor(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call bracket_root_vectorized_into( &
            xl0=xl0,res=res, &
            xr0=flat_xr0,xmin=flat_xmin,xmax=flat_xmax, &
            factor=flat_factor,maxiter=maxiter,typed_args=flat_arguments, &
            f_typed=native_typed)
    contains
        recursive subroutine native_typed(x,args,fx)
            !! m=size(x)>=0; k=size(args)>=1; each argument contains m packed integer IDs.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); packed IDs
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: identifiers(:,:)
            integer :: i,j
            allocate(identifiers(size(args),size(x)))
            do j=1,size(x)
                do i=1,size(args)
                    select type(value => args(i)%values(j)%value)
                    type is(integer)
                        identifiers(i,j)=value
                    class default
                        fx=ieee_value(0.0_dp,ieee_quiet_nan)
                        return
                    end select
                end do
            end do
            call f_typed(x,identifiers,fx)
        end subroutine native_typed
    end subroutine bracket_root_typed

    recursive subroutine bracket_minimum_typed( &
            f_typed,xm0,batch_shape,arguments,res,xl0,xr0, &
            xmin,xmax,factor,maxiter)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(xm0) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/3 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_typed.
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
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_typed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xl0(:),flat_xr0(:),flat_xmin(:),flat_xmax(:),flat_factor(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call bracket_minimum_vectorized_into( &
            xm0=xm0,res=res, &
            xl0=flat_xl0,xr0=flat_xr0,xmin=flat_xmin, &
            xmax=flat_xmax,factor=flat_factor,maxiter=maxiter, &
            typed_args=flat_arguments,f_typed=native_typed)
    contains
        recursive subroutine native_typed(x,args,fx)
            !! m=size(x)>=0; k=size(args)>=1; each argument contains m packed integer IDs.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); packed IDs
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: identifiers(:,:)
            integer :: i,j
            allocate(identifiers(size(args),size(x)))
            do j=1,size(x)
                do i=1,size(args)
                    select type(value => args(i)%values(j)%value)
                    type is(integer)
                        identifiers(i,j)=value
                    class default
                        fx=ieee_value(0.0_dp,ieee_quiet_nan)
                        return
                    end select
                end do
            end do
            call f_typed(x,identifiers,fx)
        end subroutine native_typed
    end subroutine bracket_minimum_typed

    recursive subroutine find_root_indexed( &
            f_indexed,bracket,batch_shape,arguments,res,xatol,xrtol, &
            fatol,frtol,maxiter,callback)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(bracket,2) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/2 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_indexed.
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
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_indexed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xatol(:),flat_xrtol(:),flat_fatol(:),flat_frtol(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call find_root_vectorized_into( &
            bracket=bracket,res=res, &
            xatol=flat_xatol,xrtol=flat_xrtol,fatol=flat_fatol, &
            frtol=flat_frtol,maxiter=maxiter,callback=callback, &
            typed_args=flat_arguments,f_indexed=native_indexed)
    contains
        recursive subroutine native_indexed(x,args,indices,fx)
            !! m=size(x)>=0; k=size(args)>=1; n=size(source_indices,2)>=0.
            !! Every indices element is a native lane offset in 1:n.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); native snapshots
            integer, intent(in) :: indices(:,:) !! shape (k,m); offsets into flat snapshots
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: original_indices(:,:)
            integer :: i
            allocate(original_indices(size(args),size(x)))
            do i=1,size(args)
                original_indices(i,:)=source_indices(i,indices(i,:))
            end do
            call f_indexed(x,original_indices,fx)
        end subroutine native_indexed
    end subroutine find_root_indexed

    recursive subroutine find_minimum_indexed( &
            f_indexed,bracket,batch_shape,arguments,res,xatol,xrtol, &
            fatol,frtol,maxiter,callback)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(bracket,2) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/3 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_indexed.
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
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_indexed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xatol(:),flat_xrtol(:),flat_fatol(:),flat_frtol(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call find_minimum_vectorized_into( &
            bracket=bracket,res=res, &
            xatol=flat_xatol,xrtol=flat_xrtol,fatol=flat_fatol, &
            frtol=flat_frtol,maxiter=maxiter,callback=callback, &
            typed_args=flat_arguments,f_indexed=native_indexed)
    contains
        recursive subroutine native_indexed(x,args,indices,fx)
            !! m=size(x)>=0; k=size(args)>=1; n=size(source_indices,2)>=0.
            !! Every indices element is a native lane offset in 1:n.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); native snapshots
            integer, intent(in) :: indices(:,:) !! shape (k,m); offsets into flat snapshots
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: original_indices(:,:)
            integer :: i
            allocate(original_indices(size(args),size(x)))
            do i=1,size(args)
                original_indices(i,:)=source_indices(i,indices(i,:))
            end do
            call f_indexed(x,original_indices,fx)
        end subroutine native_indexed
    end subroutine find_minimum_indexed

    recursive subroutine bracket_root_indexed( &
            f_indexed,xl0,batch_shape,arguments,res,xr0,xmin, &
            xmax,factor,maxiter)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(xl0) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/2 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_indexed.
        real(dp), intent(in) :: xl0(:) !! shape (n); initial grid points
        integer, intent(in) :: batch_shape(:) !! shape (r); original grid extents
        type(bracket_root_result), allocatable, intent(out) &
            :: res(:) !! shape (n); allocated native lane diagnostics, including numerical failure
        real(dp), intent(in), optional :: xr0(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmin(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: xmax(..) !! shape broadcasts to batch_shape; native parameter rules and defaults apply
        real(dp), intent(in), optional :: factor(..) !! shape broadcasts to batch_shape; finite >1 (default 2)
        integer, intent(in), optional :: maxiter !! shared iteration limit >=0 (default 1000)
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_indexed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xr0(:),flat_xmin(:),flat_xmax(:),flat_factor(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call bracket_root_vectorized_into( &
            xl0=xl0,res=res, &
            xr0=flat_xr0,xmin=flat_xmin,xmax=flat_xmax, &
            factor=flat_factor,maxiter=maxiter,typed_args=flat_arguments, &
            f_indexed=native_indexed)
    contains
        recursive subroutine native_indexed(x,args,indices,fx)
            !! m=size(x)>=0; k=size(args)>=1; n=size(source_indices,2)>=0.
            !! Every indices element is a native lane offset in 1:n.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); native snapshots
            integer, intent(in) :: indices(:,:) !! shape (k,m); offsets into flat snapshots
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: original_indices(:,:)
            integer :: i
            allocate(original_indices(size(args),size(x)))
            do i=1,size(args)
                original_indices(i,:)=source_indices(i,indices(i,:))
            end do
            call f_indexed(x,original_indices,fx)
        end subroutine native_indexed
    end subroutine bracket_root_indexed

    recursive subroutine bracket_minimum_indexed( &
            f_indexed,xm0,batch_shape,arguments,res,xl0,xr0, &
            xmin,xmax,factor,maxiter)
        !! Prepare a flat grid, then call the existing packed native solver.
        !! n=size(xm0) >=0; r=size(batch_shape)>=0.
        !! Grid extents are nonnegative and product(batch_shape)=n; scalar grids use r=0.
        !! The product of nonzero extents must fit the default integer kind.
        !! n <= huge(0)/3 so packed active-point workspaces fit default integer.
        !! Optional value axes align to trailing grid axes and are one or the grid extent.
        !! nargs=size(arguments)>=1; each parameter broadcasts independently to the grid.
        !! nargs*n<=huge(0); empty grids are permitted.
        !! Default-created argument records are rejected before evaluating f_indexed.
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
        type(token_argument), intent(in) :: arguments(:) !! shape (nargs); owned foreign identifier snapshots
        procedure(elementwise_token_function) &
            :: f_indexed !! borrowed packed objective receiving points and integer identifiers
        real(dp), allocatable :: flat_xl0(:),flat_xr0(:),flat_xmin(:),flat_xmax(:),flat_factor(:)
        type(elementwise_typed_argument), allocatable :: flat_arguments(:)
        integer, allocatable :: source_indices(:,:)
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
        if (size(arguments)<1) return
        if (n>0) then
            if (size(arguments)>huge(0)/n) return
        end if
        if (any(arguments%status/=0)) return
        call prepare_arguments(arguments,batch_shape,flat_arguments,source_indices,valid)
        if (.not.valid) return
        call bracket_minimum_vectorized_into( &
            xm0=xm0,res=res, &
            xl0=flat_xl0,xr0=flat_xr0,xmin=flat_xmin, &
            xmax=flat_xmax,factor=flat_factor,maxiter=maxiter, &
            typed_args=flat_arguments,f_indexed=native_indexed)
    contains
        recursive subroutine native_indexed(x,args,indices,fx)
            !! m=size(x)>=0; k=size(args)>=1; n=size(source_indices,2)>=0.
            !! Every indices element is a native lane offset in 1:n.
            real(dp), intent(in) :: x(:) !! shape (m); active points
            type(elementwise_typed_argument), intent(in) :: args(:) !! shape (k); native snapshots
            integer, intent(in) :: indices(:,:) !! shape (k,m); offsets into flat snapshots
            real(dp), intent(out) :: fx(:) !! shape (m); foreign objective output
            integer, allocatable :: original_indices(:,:)
            integer :: i
            allocate(original_indices(size(args),size(x)))
            do i=1,size(args)
                original_indices(i,:)=source_indices(i,indices(i,:))
            end do
            call f_indexed(x,original_indices,fx)
        end subroutine native_indexed
    end subroutine bracket_minimum_indexed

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
end module scifort_elementwise_token_native
