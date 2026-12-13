! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_ode_bridge
    use, intrinsic :: iso_c_binding, only : c_ptr,c_null_ptr,c_loc,c_f_pointer,c_associated
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_integrate_ivp_complex, only : solve_ivp_complex,solve_ivp_complex_result,ivp_complex_event_set
    use scifort_integrate_sparse_jacobian, only : ivp_complex_sparse_matrix,ivp_csc_matrix
    implicit none
    private
    public :: complex_ode_solve,complex_ode_destroy,complex_ode_info,complex_ode_arrays
    public :: complex_ode_message,complex_ode_dense,complex_ode_event
    type :: complex_ode_box
        type(solve_ivp_complex_result) :: ivp
    end type
    public :: complex_ode_solve_sparse,complex_ode_csc_make,complex_ode_csc_release
    public :: complex_ode_csc_info,complex_ode_csc_arrays
    type :: complex_ode_csc_box
        type(ivp_complex_sparse_matrix) :: matrix
    end type
    abstract interface
        subroutine rhs_fun(t,y,values)
            !! n=size(y)>=1; derivative length equals the state length.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            complex(dp), intent(in) :: y(:) !! shape (n); state supplied by solver
            complex(dp), intent(out) :: values(:) !! shape (n); derivative values requested by solver
        end subroutine
        subroutine jac_fun(t,y,values)
            !! n=size(y)>=1; BDF requests a dense square Jacobian.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            complex(dp), intent(in) :: y(:) !! shape (n); state supplied by solver
            complex(dp), intent(out) :: values(:,:) !! shape (n,n); complex Jacobian
        end subroutine
        subroutine columns_fun(t,y,values)
            !! n=size(y,1)>=1; k=size(y,2)>=0; derivative columns have the same shape.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable shared by columns
            complex(dp), intent(in) :: y(:,:) !! shape (n,k); state columns
            complex(dp), intent(out) :: values(:,:) !! shape (n,k); derivative columns
        end subroutine
        function scalar_event_interface(t,y) result(value)
            !! n=size(y)>=1, fixed by the solver.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            complex(dp), intent(in) :: y(:) !! shape (n); state at t
            real(dp) :: value
        end function
        subroutine events_interface(t,y,values)
            !! n=size(y)>=1; k=size(values)>=1, selected by the native event request.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            complex(dp), intent(in) :: y(:) !! shape (n); complex state
            real(dp), intent(out) :: values(:) !! shape (k); real crossing-function values
        end subroutine
        subroutine sparse_fun_interface(t,y,owner)
            !! n=size(y)>=1, fixed by the native solver.
            import dp,c_ptr
            implicit none
            real(dp), intent(in) :: t !! independent variable
            complex(dp), intent(in) :: y(:) !! shape (n); state requesting the Jacobian
            type(c_ptr), intent(out) :: owner !! new independent CSC record transferred to the consumer
        end subroutine
        subroutine native_sparse_interface(t,y,matrix)
            !! n=size(y)>=1; successful CSC matrices have shape (n,n).
            import dp,ivp_complex_sparse_matrix
            implicit none
            real(dp), intent(in) :: t !! independent variable
            complex(dp), intent(in) :: y(:) !! shape (n); state requesting the Jacobian
            type(ivp_complex_sparse_matrix), intent(out) :: matrix !! native one-based CSC Jacobian
        end subroutine
    end interface
contains
    recursive subroutine complex_ode_solve( &
        fun, jac, vectorized_fun, events_fun, t_span, y0, &
        t_eval, rtol, atol, event_terminal, event_direction, event_limit, &
        jac_matrix, jac_pattern, indptr, indices, data, method, &
        has_t_eval, dense_output, vectorized, event_mode, jac_mode, has_pattern, &
        has_first_step, max_steps, first_step, max_step, handle, status)
        !! Solve a native complex initial-value problem and own its result.
        !! @dimension s = size(t_span)
        !! @require s >= 0
        !! @dimension n = size(y0)
        !! @require n >= 0
        !! @dimension p = size(t_eval)
        !! @require p >= 0
        !! @dimension r = size(rtol)
        !! @require r >= 0
        !! @dimension a = size(atol)
        !! @require a >= 0
        !! @dimension k = size(event_terminal)
        !! @require k >= 0
        !! @dimension jrow = size(jac_matrix,1)
        !! @require jrow >= 0
        !! @dimension jcol = size(jac_matrix,2)
        !! @require jcol >= 0
        !! @dimension prow = size(jac_pattern,1)
        !! @require prow >= 0
        !! @dimension pcol = size(jac_pattern,2)
        !! @require pcol >= 0
        !! @dimension c = size(indptr)
        !! @require c >= 0
        !! @dimension z = size(indices)
        !! @require z >= 0
        procedure(rhs_fun) :: fun !! right-hand side callback
        procedure(jac_fun) :: jac !! complex dense Jacobian callback; ignored unless jac_mode=1
        procedure(columns_fun) :: vectorized_fun !! batched right-hand side; ignored unless vectorized=1
        procedure(events_interface) :: events_fun !! event values; one component in scalar-event mode
        real(dp), intent(in) :: t_span(:) !! shape (s); initial/final times; success requires s=2
        complex(dp), intent(in) :: y0(:) !! shape (n); initial state; native success requires n>=1
        real(dp), intent(in) :: t_eval(:) !! shape (p); output times; ignored when has_t_eval=0
        real(dp), intent(in) :: rtol(:) !! shape (r); r=0 omits, r=1 broadcasts, otherwise r=n required
        real(dp), intent(in) :: atol(:) !! shape (a); a=0 omits, a=1 broadcasts, otherwise a=n required
        integer, intent(in) :: event_terminal(:) !! shape (k); 0/1 terminal flags; k=1 scalar, k>=1 vector events
        real(dp), intent(in) :: event_direction(:) !! shape (k); requested crossing directions
        integer, intent(in) :: event_limit(:) !! shape (k); occurrence limits; 0 unlimited
        complex(dp), intent(in) :: jac_matrix(:,:) !! shape (jrow,jcol); constant complex Jacobian; requires (n,n) when jac_mode=2
        integer, intent(in) :: jac_pattern(:,:) !! shape (prow,pcol); requires (n,n), 0/1 entries when has_pattern=1
        integer, intent(in) :: indptr(:) !! shape (c); one-based CSC pointers, c=n+1 when jac_mode=3
        integer, intent(in) :: indices(:) !! shape (z); CSC row indices in 1..n when jac_mode=3
        complex(dp), intent(in) :: data(:) !! shape (z); CSC nonzero values for jac_mode=3
        integer, intent(in) :: method !! 0 RK23; 1 RK45; 2 DOP853; 3 BDF
        integer, intent(in) :: has_t_eval !! 1 supplies output times, including empty; 0 omits
        integer, intent(in) :: dense_output !! 1 retains native dense solution; 0 does not
        integer, intent(in) :: vectorized !! 1 supplies batched RHS for finite-difference Jacobians
        integer, intent(in) :: event_mode !! 0 none; 1 scalar event; 2 vector event set
        integer, intent(in) :: jac_mode !! 0 none; 1 callback; 2 constant dense; 3 constant CSC
        integer, intent(in) :: has_pattern !! 1 supplies structural Jacobian mask
        integer, intent(in) :: has_first_step !! 1 supplies first_step; 0 uses native selection
        integer, intent(in) :: max_steps !! native step-attempt capacity, positive
        real(dp), intent(in) :: first_step !! initial step magnitude when supplied
        real(dp), intent(in) :: max_step !! maximum step magnitude; positive infinity permitted
        type(c_ptr), intent(out) :: handle !! owning result slot
        integer, intent(out) :: status !! 0 result created; 1 shape; 2 option; 6 allocation; 8 callback; 9 extent; see native_status

        call complex_ode_solve_impl( &
            fun, jac, vectorized_fun, events_fun, t_span, &
            y0, t_eval, rtol, atol, event_terminal, &
            event_direction, event_limit, jac_matrix, jac_pattern, indptr, &
            indices, data, method, has_t_eval, dense_output, &
            vectorized, event_mode, jac_mode, has_pattern, has_first_step, &
            max_steps, first_step, max_step, handle, status)
    end subroutine

    recursive subroutine complex_ode_solve_sparse( &
        fun, jac, vectorized_fun, events_fun, sparse_fun, t_span, &
        y0, t_eval, rtol, atol, event_terminal, event_direction, &
        event_limit, jac_matrix, jac_pattern, indptr, indices, data, &
        method, has_t_eval, dense_output, vectorized, event_mode, jac_mode, &
        has_pattern, has_first_step, max_steps, first_step, max_step, handle, &
        status)
        !! Solve a native complex initial-value problem and own its result.
        !! @dimension s = size(t_span)
        !! @require s >= 0
        !! @dimension n = size(y0)
        !! @require n >= 0
        !! @dimension p = size(t_eval)
        !! @require p >= 0
        !! @dimension r = size(rtol)
        !! @require r >= 0
        !! @dimension a = size(atol)
        !! @require a >= 0
        !! @dimension k = size(event_terminal)
        !! @require k >= 0
        !! @dimension jrow = size(jac_matrix,1)
        !! @require jrow >= 0
        !! @dimension jcol = size(jac_matrix,2)
        !! @require jcol >= 0
        !! @dimension prow = size(jac_pattern,1)
        !! @require prow >= 0
        !! @dimension pcol = size(jac_pattern,2)
        !! @require pcol >= 0
        !! @dimension c = size(indptr)
        !! @require c >= 0
        !! @dimension z = size(indices)
        !! @require z >= 0
        procedure(rhs_fun) :: fun !! right-hand side callback
        procedure(jac_fun) :: jac !! complex dense Jacobian callback; ignored unless jac_mode=1
        procedure(columns_fun) :: vectorized_fun !! batched right-hand side; ignored unless vectorized=1
        procedure(events_interface) :: events_fun !! event values; one component in scalar-event mode
        real(dp), intent(in) :: t_span(:) !! shape (s); initial/final times; success requires s=2
        complex(dp), intent(in) :: y0(:) !! shape (n); initial state; native success requires n>=1
        real(dp), intent(in) :: t_eval(:) !! shape (p); output times; ignored when has_t_eval=0
        real(dp), intent(in) :: rtol(:) !! shape (r); r=0 omits, r=1 broadcasts, otherwise r=n required
        real(dp), intent(in) :: atol(:) !! shape (a); a=0 omits, a=1 broadcasts, otherwise a=n required
        integer, intent(in) :: event_terminal(:) !! shape (k); 0/1 terminal flags; k=1 scalar, k>=1 vector events
        real(dp), intent(in) :: event_direction(:) !! shape (k); requested crossing directions
        integer, intent(in) :: event_limit(:) !! shape (k); occurrence limits; 0 unlimited
        complex(dp), intent(in) :: jac_matrix(:,:) !! shape (jrow,jcol); constant complex Jacobian; requires (n,n) when jac_mode=2
        integer, intent(in) :: jac_pattern(:,:) !! shape (prow,pcol); requires (n,n), 0/1 entries when has_pattern=1
        integer, intent(in) :: indptr(:) !! shape (c); one-based CSC pointers, c=n+1 when jac_mode=3
        integer, intent(in) :: indices(:) !! shape (z); CSC row indices in 1..n when jac_mode=3
        complex(dp), intent(in) :: data(:) !! shape (z); CSC nonzero values for jac_mode=3
        integer, intent(in) :: method !! 0 RK23; 1 RK45; 2 DOP853; 3 BDF
        integer, intent(in) :: has_t_eval !! 1 supplies output times, including empty; 0 omits
        integer, intent(in) :: dense_output !! 1 retains native dense solution; 0 does not
        integer, intent(in) :: vectorized !! 1 supplies batched RHS for finite-difference Jacobians
        integer, intent(in) :: event_mode !! 0 none; 1 scalar event; 2 vector event set
        integer, intent(in) :: jac_mode !! 0 none; 1 callback; 2 constant dense; 3 constant CSC; 4 CSC callback
        integer, intent(in) :: has_pattern !! 1 supplies structural Jacobian mask
        integer, intent(in) :: has_first_step !! 1 supplies first_step; 0 uses native selection
        integer, intent(in) :: max_steps !! native step-attempt capacity, positive
        real(dp), intent(in) :: first_step !! initial step magnitude when supplied
        real(dp), intent(in) :: max_step !! maximum step magnitude; positive infinity permitted
        type(c_ptr), intent(out) :: handle !! owning result slot
        integer, intent(out) :: status !! 0 result created; 1 shape; 2 option; 6 allocation; 8 callback; 9 extent; see native_status
        procedure(sparse_fun_interface) :: sparse_fun !! transfers a new CSC record for each Jacobian request
        call complex_ode_solve_impl( &
            fun, jac, vectorized_fun, events_fun, t_span, &
            y0, t_eval, rtol, atol, event_terminal, &
            event_direction, event_limit, jac_matrix, jac_pattern, indptr, &
            indices, data, method, has_t_eval, dense_output, &
            vectorized, event_mode, jac_mode, has_pattern, has_first_step, &
            max_steps, first_step, max_step, handle, status, &
            sparse_fun=sparse_fun)
    end subroutine

    recursive subroutine complex_ode_solve_impl( &
        fun, jac, vectorized_fun, events_fun, t_span, y0, &
        t_eval, rtol, atol, event_terminal, event_direction, event_limit, &
        jac_matrix, jac_pattern, indptr, indices, data, method, &
        has_t_eval, dense_output, vectorized, event_mode, jac_mode, has_pattern, &
        has_first_step, max_steps, first_step, max_step, handle, status, sparse_fun)
        !! Solve a native complex initial-value problem and own its result.
        !! @dimension s = size(t_span)
        !! @require s >= 0
        !! @dimension n = size(y0)
        !! @require n >= 0
        !! @dimension p = size(t_eval)
        !! @require p >= 0
        !! @dimension r = size(rtol)
        !! @require r >= 0
        !! @dimension a = size(atol)
        !! @require a >= 0
        !! @dimension k = size(event_terminal)
        !! @require k >= 0
        !! @dimension jrow = size(jac_matrix,1)
        !! @require jrow >= 0
        !! @dimension jcol = size(jac_matrix,2)
        !! @require jcol >= 0
        !! @dimension prow = size(jac_pattern,1)
        !! @require prow >= 0
        !! @dimension pcol = size(jac_pattern,2)
        !! @require pcol >= 0
        !! @dimension c = size(indptr)
        !! @require c >= 0
        !! @dimension z = size(indices)
        !! @require z >= 0
        procedure(rhs_fun) :: fun !! right-hand side callback
        procedure(jac_fun) :: jac !! complex dense Jacobian callback; ignored unless jac_mode=1
        procedure(columns_fun) :: vectorized_fun !! batched right-hand side; ignored unless vectorized=1
        procedure(events_interface) :: events_fun !! event values; one component in scalar-event mode
        real(dp), intent(in) :: t_span(:) !! shape (s); initial/final times; success requires s=2
        complex(dp), intent(in) :: y0(:) !! shape (n); initial state; native success requires n>=1
        real(dp), intent(in) :: t_eval(:) !! shape (p); output times; ignored when has_t_eval=0
        real(dp), intent(in) :: rtol(:) !! shape (r); r=0 omits, r=1 broadcasts, otherwise r=n required
        real(dp), intent(in) :: atol(:) !! shape (a); a=0 omits, a=1 broadcasts, otherwise a=n required
        integer, intent(in) :: event_terminal(:) !! shape (k); 0/1 terminal flags; k=1 scalar, k>=1 vector events
        real(dp), intent(in) :: event_direction(:) !! shape (k); requested crossing directions
        integer, intent(in) :: event_limit(:) !! shape (k); occurrence limits; 0 unlimited
        complex(dp), intent(in) :: jac_matrix(:,:) !! shape (jrow,jcol); constant complex Jacobian; requires (n,n) when jac_mode=2
        integer, intent(in) :: jac_pattern(:,:) !! shape (prow,pcol); requires (n,n), 0/1 entries when has_pattern=1
        integer, intent(in) :: indptr(:) !! shape (c); one-based CSC pointers, c=n+1 when jac_mode=3
        integer, intent(in) :: indices(:) !! shape (z); CSC row indices in 1..n when jac_mode=3
        complex(dp), intent(in) :: data(:) !! shape (z); CSC nonzero values for jac_mode=3
        integer, intent(in) :: method !! 0 RK23; 1 RK45; 2 DOP853; 3 BDF
        integer, intent(in) :: has_t_eval !! 1 supplies output times, including empty; 0 omits
        integer, intent(in) :: dense_output !! 1 retains native dense solution; 0 does not
        integer, intent(in) :: vectorized !! 1 supplies batched RHS for finite-difference Jacobians
        integer, intent(in) :: event_mode !! 0 none; 1 scalar event; 2 vector event set
        integer, intent(in) :: jac_mode !! 0 none; 1 callback; 2 constant dense; 3 constant CSC; 4 CSC callback
        integer, intent(in) :: has_pattern !! 1 supplies structural Jacobian mask
        integer, intent(in) :: has_first_step !! 1 supplies first_step; 0 uses native selection
        integer, intent(in) :: max_steps !! native step-attempt capacity, positive
        real(dp), intent(in) :: first_step !! initial step magnitude when supplied
        real(dp), intent(in) :: max_step !! maximum step magnitude; positive infinity permitted
        type(c_ptr), intent(out) :: handle !! owning result slot
        integer, intent(out) :: status !! 0 result created; 1 shape; 2 option; 6 allocation; 8 callback; 9 extent; see native_status
        procedure(sparse_fun_interface), optional :: sparse_fun !! optional owned CSC-record callback
        type(complex_ode_box), pointer :: box
        integer :: info
        character(len=6), parameter :: methods(0:3) = [character(len=6) :: 'RK23','RK45','DOP853','BDF']
        real(dp), allocatable :: output_times(:),rel(:),absolute(:),first
        complex(dp), allocatable :: constant(:,:)
        logical, allocatable :: pattern(:,:)
        type(ivp_complex_sparse_matrix), allocatable :: sparse
        type(ivp_complex_event_set), allocatable :: event_set
        procedure(native_sparse_interface), pointer :: sparse_ptr
        procedure(jac_fun), pointer :: jac_ptr
        procedure(columns_fun), pointer :: vector_ptr
        procedure(scalar_event_interface), pointer :: scalar_ptr
        procedure(events_interface), pointer :: events_callback
        procedure(sparse_fun_interface), pointer :: sparse_callback
        ! Preserve callback interfaces in internal procedures on gfortran 16.
        events_callback=>events_fun
        nullify(sparse_callback)
        if (present(sparse_fun)) sparse_callback=>sparse_fun
        handle=c_null_ptr
        status=1
        if (size(t_span)/=2) return
        if (size(event_direction)/=size(event_terminal) .or. size(event_limit)/=size(event_terminal)) return
        if (size(indices)/=size(data)) return
        status=2
        if (has_t_eval/=0 .and. has_t_eval/=1) return
        if (dense_output/=0 .and. dense_output/=1) return
        if (vectorized/=0 .and. vectorized/=1) return
        if (has_pattern/=0 .and. has_pattern/=1) return
        if (has_first_step/=0 .and. has_first_step/=1) return
        if (method<0 .or. method>3 .or. event_mode<0 .or. event_mode>2) return
        if (jac_mode<0 .or. jac_mode>4) return
        if (jac_mode==4 .and. .not. present(sparse_fun)) return
        if (any(event_terminal<0) .or. any(event_terminal>1)) return
        if (has_pattern==1) then
            if (any(jac_pattern<0) .or. any(jac_pattern>1)) return
            allocate(pattern,source=jac_pattern==1)
        end if
        call tolerances(rtol,size(y0),rel)
        call tolerances(atol,size(y0),absolute)
        if (has_t_eval==1) allocate(output_times,source=t_eval)
        if (has_first_step==1) allocate(first,source=first_step)
        nullify(jac_ptr,vector_ptr,scalar_ptr,sparse_ptr)
        if (jac_mode==4) sparse_ptr=>sparse_adapter
        if (jac_mode==1) jac_ptr=>jac
        if (jac_mode==2) allocate(constant,source=jac_matrix)
        if (jac_mode==3) then
            allocate(sparse)
            sparse=ivp_csc_matrix(size(y0),size(y0),indptr,indices,data)
        end if
        if (vectorized==1) vector_ptr=>vectorized_fun
        if (event_mode==1) then
            if (size(event_terminal)/=1) return
            scalar_ptr=>scalar_event
        else if (event_mode==2) then
            allocate(event_set)
            event_set%n_events=size(event_terminal)
            event_set%fun=>events_fun
            event_set%terminal=event_terminal==1
            event_set%direction=event_direction
            event_set%max_occurrences=event_limit
        end if
        allocate(box,stat=info)
        status=6
        if (info/=0) return
        box%ivp=solve_ivp_complex(fun,t_span,y0,method=trim(methods(method)),t_eval=output_times, &
            dense_output=dense_output==1,rtol=rel,atol=absolute,first_step=first,max_step=max_step, &
            max_steps=max_steps,events=scalar_ptr,event_set=event_set,jac=jac_ptr, &
            event_terminal=scalar_terminal(),event_direction=scalar_direction(), &
            event_max_occurrences=scalar_limit(),jac_matrix=constant,jac_sparsity=pattern, &
            fun_vectorized=vector_ptr,jac_sparse_matrix=sparse,jac_sparse=sparse_ptr)
        handle=c_loc(box)
        status=0
        contains
            recursive subroutine sparse_adapter(t,y,matrix)
                !! n=size(y)=size(y0)>=1; successful Jacobians have shape (n,n).
                real(dp), intent(in) :: t !! independent variable
                complex(dp), intent(in) :: y(:) !! shape (n); state requesting the Jacobian
                type(ivp_complex_sparse_matrix), intent(out) :: matrix !! copied native one-based CSC Jacobian
                type(c_ptr) :: owner
                type(complex_ode_csc_box), pointer :: payload
                integer :: release_status
                matrix=ivp_csc_matrix(0,0,[integer ::],[integer ::],[complex(dp) ::])
                owner=c_null_ptr
                if (associated(sparse_callback)) call sparse_callback(t,y,owner)
                if (c_associated(owner)) then
                    call c_f_pointer(owner,payload)
                    matrix=payload%matrix
                    call complex_ode_csc_release(owner,release_status)
                end if
            end subroutine
            recursive function scalar_event(t,y) result(value)
                real(dp), intent(in) :: t !! independent variable
                complex(dp), intent(in) :: y(:) !! shape (n); state, n=size(y0)
                real(dp) :: value, values(1)
                call events_callback(t,y,values)
                value=values(1)
            end function
            recursive function scalar_terminal() result(value)
                logical :: value
                value=.false.
                if (event_mode==1) value=event_terminal(1)==1
            end function
            recursive function scalar_direction() result(value)
                real(dp) :: value
                value=0.0_dp
                if (event_mode==1) value=event_direction(1)
            end function
            recursive function scalar_limit() result(value)
                integer :: value
                value=0
                if (event_mode==1) value=event_limit(1)
            end function
    end subroutine


    recursive subroutine complex_ode_destroy( &
        handle, status)
        !! Destroy an owned ODE result; null is harmless.
        type(c_ptr), intent(inout) :: handle !! owning result slot; null after destruction
        integer, intent(out) :: &
            status !! 0 released or already null
        type(complex_ode_box), pointer :: box
        if (c_associated(handle)) then
            call c_f_pointer(handle,box)
            deallocate(box)
            handle=c_null_ptr
        end if
        status=0
    end subroutine

    recursive subroutine complex_ode_info( &
        handle, n, m, e, k, message_size, &
        native_status, success, dense, nfev, njev, nlu, &
        nsteps, naccepted, nrejected, status)
        !! Query native solver metadata and exact output lengths.
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        integer, intent(out) :: n !! state row count
        integer, intent(out) :: m !! stored output point count
        integer, intent(out) :: e !! flat event count
        integer, intent(out) :: k !! event-function count
        integer, intent(out) :: message_size !! ASCII message length
        integer, intent(out) :: native_status !! native numerical solver status
        integer, intent(out) :: success !! 1 native success; 0 native failure
        integer, intent(out) :: dense !! 1 native dense solution is retained
        integer, intent(out) :: nfev !! right-hand side evaluation count
        integer, intent(out) :: njev !! Jacobian evaluation count
        integer, intent(out) :: nlu !! linear factorization count
        integer, intent(out) :: nsteps !! step-attempt count
        integer, intent(out) :: naccepted !! accepted-step count
        integer, intent(out) :: nrejected !! rejected-step count
        integer, intent(out) :: status !! 0 success; 5 null handle
        type(complex_ode_box), pointer :: box
        n=0
        m=0
        e=0
        k=0
        message_size=0
        native_status=0
        success=0
        dense=0
        nfev=0
        njev=0
        nlu=0
        nsteps=0
        naccepted=0
        nrejected=0
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,message_size)
        native_status=box%ivp%status
        success=merge(1,0,box%ivp%success)
        if (allocated(box%ivp%sol%t)) dense=1
        nfev=box%ivp%nfev
        njev=box%ivp%njev
        nlu=box%ivp%nlu
        nsteps=box%ivp%nsteps
        naccepted=box%ivp%naccepted
        nrejected=box%ivp%nrejected
        status=0
    end subroutine

    recursive subroutine complex_ode_arrays( &
        handle, times, states, event_times, event_states, event_indices, &
        event_counts, status)
        !! Copy exact-size native trajectory and flat event arrays.
        !! @dimension m = size(times)
        !! @require m >= 0
        !! @dimension n = size(states,1)
        !! @require n >= 0
        !! @dimension e = size(event_times)
        !! @require e >= 0
        !! @dimension k = size(event_counts)
        !! @require k >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        real(dp), intent(out) :: times(:) !! shape (m); copied output times
        complex(dp), intent(out) :: states(:,:) !! shape (n,m); state columns; n,m from complex_ode_info
        real(dp), intent(out) :: event_times(:) !! shape (e); native flat event times
        complex(dp), intent(out) :: event_states(:,:) !! shape (n,e); native flat event state columns
        integer, intent(out) :: event_indices(:) !! shape (e); one-based native event-function indices
        integer, intent(out) :: event_counts(:) !! shape (k); event occurrence counts
        integer, intent(out) :: &
            status !! 0 success; 1 output shape; 5 null handle
        type(complex_ode_box), pointer :: box
        integer :: n,m,e,k,l
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,l)
        status=1
        if (size(times)/=m .or. any(shape(states)/=[n,m])) return
        if (size(event_times)/=e .or. any(shape(event_states)/=[n,e])) return
        if (size(event_indices)/=e .or. size(event_counts)/=k) return
        times=quiet_nan(0.0_dp)
        states=cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),kind=dp)
        event_times=quiet_nan(0.0_dp)
        event_states=cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),kind=dp)
        event_indices=0
        event_counts=0
        if (allocated(box%ivp%t)) times=box%ivp%t
        if (allocated(box%ivp%y)) states=box%ivp%y
        if (allocated(box%ivp%t_events)) event_times=box%ivp%t_events
        if (allocated(box%ivp%y_events)) event_states=box%ivp%y_events
        if (allocated(box%ivp%event_indices)) event_indices=box%ivp%event_indices
        if (allocated(box%ivp%event_counts)) event_counts=box%ivp%event_counts
        status=0
    end subroutine

    recursive subroutine complex_ode_message( &
        handle, codes, status)
        !! Copy a native message as portable integer ASCII codes.
        !! @dimension l = size(codes)
        !! @require l >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        integer, intent(out) :: codes(:) !! shape (l); native message ASCII codes, without terminator
        integer, intent(out) :: &
            status !! 0 success; 1 message length; 5 null handle
        type(complex_ode_box), pointer :: box
        integer :: n,m,e,k,l,i
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,l)
        status=1
        if (size(codes)/=l) return
        do i=1,l
            codes(i)=iachar(box%ivp%message(i:i))
        end do
        status=0
    end subroutine

    recursive subroutine complex_ode_dense( &
        handle, times, states, status)
        !! Evaluate retained native dense output; preserve native query statuses.
        !! @dimension p = size(times)
        !! @require p >= 0
        !! @dimension n = size(states,1)
        !! @require n >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        real(dp), intent(in) :: times(:) !! shape (p); dense-output query points
        complex(dp), intent(out) :: states(:,:) !! shape (n,p); interpolated state columns
        integer, intent(out) :: &
            status !! 0 success; 1 output shape; 2 no dense solution; 5 null; negative native query status
        type(complex_ode_box), pointer :: box
        complex(dp), allocatable :: values(:,:)
        integer :: n,m,e,k,l
        states=cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),kind=dp)
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,l)
        status=1
        if (any(shape(states)/=[n,size(times)])) return
        status=2
        if (.not. allocated(box%ivp%sol%t)) return
        call box%ivp%sol%evaluate(times,values,status)
        if (all(shape(values)==shape(states))) states=values
    end subroutine

    recursive subroutine complex_ode_event( &
        handle, event_index, times, states, status)
        !! Call native grouped-event methods; invalid indices give empty groups.
        !! @dimension p = size(times)
        !! @require p >= 0
        !! @dimension n = size(states,1)
        !! @require n >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        integer, intent(in) :: event_index !! one-based native event-function index
        real(dp), intent(out) :: times(:) !! shape (p); grouped native event times
        complex(dp), intent(out) :: states(:,:) !! shape (n,p); grouped native event state columns
        integer, intent(out) :: &
            status !! 0 success; 1 output shape; 5 null handle
        type(complex_ode_box), pointer :: box
        complex(dp), allocatable :: values(:,:)
        real(dp), allocatable :: points(:)
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        points=box%ivp%event_times_for(event_index)
        values=box%ivp%event_states_for(event_index)
        status=1
        if (size(times)/=size(points) .or. any(shape(states)/=shape(values))) return
        times=points
        states=values
        status=0
    end subroutine

    subroutine tolerances(values,n,output)
        !! r=size(values)>=0; n>=0. Empty omits the option; a singleton broadcasts.
        real(dp), intent(in) :: values(:) !! shape (r); requested scalar/vector tolerance
        integer, intent(in) :: n !! number of state components
        real(dp), allocatable, intent(out) :: output(:) !! shape (n) for singleton; otherwise (r), or unallocated
        if (size(values)==0) return
        if (size(values)==1) then
            allocate(output(n))
            output=values(1)
        else
            allocate(output,source=values)
        end if
    end subroutine
    subroutine box_sizes(box,n,m,e,k,l)
        type(complex_ode_box), intent(in) :: box !! owned native result storage
        integer, intent(out) :: n !! state component count
        integer, intent(out) :: m !! stored output point count
        integer, intent(out) :: e !! flat event occurrence count
        integer, intent(out) :: k !! event-function count
        integer, intent(out) :: l !! ASCII message length
        n=0
        m=0
        e=0
        k=box%ivp%n_event_functions
        l=0
        if (allocated(box%ivp%y)) then
            n=size(box%ivp%y,1)
            m=size(box%ivp%y,2)
        end if
        if (allocated(box%ivp%t_events)) e=size(box%ivp%t_events)
        if (allocated(box%ivp%message)) l=len(box%ivp%message)
    end subroutine

    recursive subroutine complex_ode_csc_make(nrows,ncols,indptr,indices,data,handle,status)
        !! Copy a candidate CSC matrix without validating its mathematical structure.
        !! @dimension c = size(indptr)
        !! @require c >= 0
        !! @dimension i = size(indices)
        !! @require i >= 0
        !! @dimension z = size(data)
        !! @require z >= 0
        integer, intent(in) :: nrows !! candidate row count; nonnegative for valid matrices
        integer, intent(in) :: ncols !! candidate column count; nonnegative for valid matrices
        integer, intent(in) :: indptr(:) !! shape (c); unvalidated one-based column pointers
        integer, intent(in) :: indices(:) !! shape (i); unvalidated one-based row indices
        complex(dp), intent(in) :: data(:) !! shape (z); unvalidated matrix values
        type(c_ptr), intent(out) :: handle !! newly owned CSC record, independent of input buffers
        integer, intent(out) :: status !! 0 created; 6 outer record allocation failure
        type(complex_ode_csc_box), pointer :: box
        integer :: allocation_status
        handle=c_null_ptr
        allocate(box,stat=allocation_status)
        status=6
        if (allocation_status/=0) return
        box%matrix=ivp_csc_matrix(nrows,ncols,indptr,indices,data)
        handle=c_loc(box)
        status=0
    end subroutine
    recursive subroutine complex_ode_csc_release(handle,status)
        !! Release an owned CSC record; null is harmless.
        type(c_ptr), intent(inout) :: handle !! owner slot; null after release
        integer, intent(out) :: status !! 0 released or already null
        type(complex_ode_csc_box), pointer :: box
        if (c_associated(handle)) then
            call c_f_pointer(handle,box)
            deallocate(box)
            handle=c_null_ptr
        end if
        status=0
    end subroutine
    recursive subroutine complex_ode_csc_info(handle,nrows,ncols,pointer_count,index_count,data_count,valid,status)
        !! Query candidate dimensions and native structural/finite-value validity.
        type(c_ptr), intent(in) :: handle !! live CSC record; null returns 5
        integer, intent(out) :: nrows !! candidate row count
        integer, intent(out) :: ncols !! candidate column count
        integer, intent(out) :: pointer_count !! column-pointer buffer length
        integer, intent(out) :: index_count !! row-index buffer length
        integer, intent(out) :: data_count !! matrix-value buffer length
        integer, intent(out) :: valid !! 1 native-valid CSC matrix; 0 invalid candidate
        integer, intent(out) :: status !! 0 success; 5 null handle
        type(complex_ode_csc_box), pointer :: box
        nrows=0
        ncols=0
        pointer_count=0
        index_count=0
        data_count=0
        valid=0
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        nrows=box%matrix%nrows
        ncols=box%matrix%ncols
        pointer_count=size(box%matrix%indptr)
        index_count=size(box%matrix%indices)
        data_count=size(box%matrix%data)
        valid=merge(1,0,box%matrix%is_valid())
        status=0
    end subroutine
    recursive subroutine complex_ode_csc_arrays(handle,indptr,indices,data,status)
        !! Copy exact candidate buffers; their lengths may differ for invalid matrices.
        !! @dimension c = size(indptr)
        !! @require c >= 0
        !! @dimension i = size(indices)
        !! @require i >= 0
        !! @dimension z = size(data)
        !! @require z >= 0
        type(c_ptr), intent(in) :: handle !! live CSC record; null returns 5
        integer, intent(out) :: indptr(:) !! shape (c); one-based pointers; c from csc_info
        integer, intent(out) :: indices(:) !! shape (i); one-based indices; i from csc_info
        complex(dp), intent(out) :: data(:) !! shape (z); matrix values; z from csc_info
        integer, intent(out) :: status !! 0 success; 1 length mismatch; 5 null handle
        type(complex_ode_csc_box), pointer :: box
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        status=1
        if (size(indptr)/=size(box%matrix%indptr) .or. size(indices)/=size(box%matrix%indices)) return
        if (size(data)/=size(box%matrix%data)) return
        indptr=box%matrix%indptr
        indices=box%matrix%indices
        data=box%matrix%data
        status=0
    end subroutine
end module
