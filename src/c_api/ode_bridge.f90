! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_ode_bridge
    use, intrinsic :: iso_c_binding, only : c_ptr, c_null_ptr, c_associated, c_loc, c_f_pointer
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan
    use scifort_integrate_ivp, only : solve_ivp, solve_ivp_result, ivp_event_set
    use scifort_integrate_odeint, only : odeint, odeint_tfirst, odeint_result
    use scifort_integrate_sparse_jacobian, only : ivp_sparse_matrix, ivp_csc_matrix
    implicit none
    private
    public :: ode_solve, ode_odeint, ode_destroy, ode_info, ode_arrays
    public :: ode_message, ode_diagnostics, ode_dense, ode_event
    type :: ode_box
        integer :: family = 1
        type(solve_ivp_result) :: ivp
        type(odeint_result) :: legacy
        real(dp), allocatable :: times(:)
    end type
    public :: ode_solve_sparse,ode_csc_make,ode_csc_release
    public :: ode_csc_info,ode_csc_arrays
    type :: ode_csc_box
        type(ivp_sparse_matrix) :: matrix
    end type
    abstract interface
        subroutine rhs_fun(t,y,values)
            !! n=size(y)>=0; m=size(values)>=0. Native RHS uses m=n; events use m=event count.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            real(dp), intent(in) :: y(:) !! shape (n); state supplied by solver
            real(dp), intent(out) :: values(:) !! shape (m); derivative/event values requested by solver
        end subroutine
        subroutine jac_fun(t,y,values)
            !! n=size(y); r=size(values,1); c=size(values,2); native solver sets dense/packed shape.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            real(dp), intent(in) :: y(:) !! shape (n); state supplied by solver
            real(dp), intent(out) :: values(:,:) !! shape (r,c); dense or packed Jacobian
        end subroutine
        subroutine columns_fun(t,y,values)
            !! n=size(y,1)>=1; k=size(y,2)>=0; derivative columns have the same shape.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable shared by columns
            real(dp), intent(in) :: y(:,:) !! shape (n,k); state columns
            real(dp), intent(out) :: values(:,:) !! shape (n,k); derivative columns
        end subroutine
        function scalar_event_interface(t,y) result(value)
            !! n=size(y)>=1, fixed by the solver.
            import dp
            implicit none
            real(dp), intent(in) :: t !! independent variable
            real(dp), intent(in) :: y(:) !! shape (n); state at t
            real(dp) :: value
        end function
        subroutine jac_yfirst(y,t,values)
            !! n=size(y); r=size(values,1); c=size(values,2), set by native Jacobian convention.
            import dp
            implicit none
            real(dp), intent(in) :: y(:) !! shape (n); state at t
            real(dp), intent(in) :: t !! independent variable
            real(dp), intent(out) :: values(:,:) !! shape (r,c); native dense/packed Jacobian
        end subroutine
        subroutine sparse_fun_interface(t,y,owner)
            !! n=size(y)>=1, fixed by the native solver.
            import dp,c_ptr
            implicit none
            real(dp), intent(in) :: t !! independent variable
            real(dp), intent(in) :: y(:) !! shape (n); state requesting the Jacobian
            type(c_ptr), intent(out) :: owner !! new independent CSC record transferred to the consumer
        end subroutine
        subroutine native_sparse_interface(t,y,matrix)
            !! n=size(y)>=1; successful CSC matrices have shape (n,n).
            import dp,ivp_sparse_matrix
            implicit none
            real(dp), intent(in) :: t !! independent variable
            real(dp), intent(in) :: y(:) !! shape (n); state requesting the Jacobian
            type(ivp_sparse_matrix), intent(out) :: matrix !! native one-based CSC Jacobian
        end subroutine
    end interface
contains
    recursive subroutine ode_solve( &
        fun, jac, vectorized_fun, events_fun, t_span, y0, &
        t_eval, rtol, atol, event_terminal, event_direction, event_limit, &
        jac_matrix, jac_pattern, indptr, indices, data, tcrit, &
        method, has_t_eval, dense_output, vectorized, event_mode, jac_mode, &
        has_pattern, has_first_step, has_lband, lband, has_uband, uband, &
        max_steps, has_tcrit, has_lsoda_controls, max_order_adams, max_order_bdf, print_switches, &
        max_hnil, has_output_limit, output_limit, collect_output, first_step, max_step, &
        min_step, handle, status)
        !! Solve a native real initial-value problem and own its result.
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
        !! @dimension z = size(data)
        !! @require z >= 0
        !! @dimension q = size(tcrit)
        !! @require q >= 0
        procedure(rhs_fun) :: fun !! right-hand side callback
        procedure(jac_fun) :: jac !! optional Jacobian callback; ignored unless jac_mode=1
        procedure(columns_fun) :: vectorized_fun !! batched right-hand side; ignored unless vectorized=1
        procedure(rhs_fun) :: events_fun !! event values; one component in scalar-event mode
        real(dp), intent(in) :: t_span(:) !! shape (s); initial/final times; success requires s=2
        real(dp), intent(in) :: y0(:) !! shape (n); initial state; native success requires n>=1
        real(dp), intent(in) :: t_eval(:) !! shape (p); output times; ignored when has_t_eval=0
        real(dp), intent(in) :: rtol(:) !! shape (r); r=0 omits, r=1 broadcasts, otherwise r=n required
        real(dp), intent(in) :: atol(:) !! shape (a); a=0 omits, a=1 broadcasts, otherwise a=n required
        integer, intent(in) :: event_terminal(:) !! shape (k); 0/1 terminal flags; k=1 scalar, k>=1 vector events
        real(dp), intent(in) :: event_direction(:) !! shape (k); requested crossing directions
        integer, intent(in) :: event_limit(:) !! shape (k); occurrence limits; 0 unlimited
        real(dp), intent(in) :: jac_matrix(:,:) !! shape (jrow,jcol); requires (n,n) when jac_mode=2
        integer, intent(in) :: jac_pattern(:,:) !! shape (prow,pcol); requires (n,n), 0/1 entries when has_pattern=1
        integer, intent(in) :: indptr(:) !! shape (c); one-based CSC pointers, c=n+1 when jac_mode=3
        integer, intent(in) :: indices(:) !! shape (z); CSC row indices in 1..n when jac_mode=3
        real(dp), intent(in) :: data(:) !! shape (z); CSC nonzero values for jac_mode=3
        real(dp), intent(in) :: tcrit(:) !! shape (q); LSODA critical times when has_tcrit=1
        integer, intent(in) :: method !! 0 RK23; 1 RK45; 2 DOP853; 3 Radau; 4 BDF; 5 LSODA
        integer, intent(in) :: has_t_eval !! 1 supplies output times, including empty; 0 omits
        integer, intent(in) :: dense_output !! 1 retains native dense solution; 0 does not
        integer, intent(in) :: vectorized !! 1 supplies batched RHS for finite-difference Jacobians
        integer, intent(in) :: event_mode !! 0 none; 1 scalar event; 2 vector event set
        integer, intent(in) :: jac_mode !! 0 none; 1 callback; 2 constant dense; 3 constant CSC
        integer, intent(in) :: has_pattern !! 1 supplies structural Jacobian mask
        integer, intent(in) :: has_first_step !! 1 supplies first_step; 0 uses native selection
        integer, intent(in) :: has_lband !! 1 supplies lower LSODA bandwidth
        integer, intent(in) :: lband !! lower LSODA Jacobian bandwidth
        integer, intent(in) :: has_uband !! 1 supplies upper LSODA bandwidth
        integer, intent(in) :: uband !! upper LSODA Jacobian bandwidth
        integer, intent(in) :: max_steps !! native step-attempt capacity, positive
        integer, intent(in) :: has_tcrit !! 1 supplies LSODA critical times
        integer, intent(in) :: has_lsoda_controls !! 1 supplies LSODA order/message controls; 0 omits
        integer, intent(in) :: max_order_adams !! LSODA Adams order cap, 1..12
        integer, intent(in) :: max_order_bdf !! LSODA BDF order cap, 1..5
        integer, intent(in) :: print_switches !! 0 quiet; 1 print LSODA method switches
        integer, intent(in) :: max_hnil !! LSODA too-small-step message cap, nonnegative
        integer, intent(in) :: has_output_limit !! 1 supplies per-output LSODA step limit
        integer, intent(in) :: output_limit !! positive accepted-step cap per requested output
        integer, intent(in) :: collect_output !! 1 collects per-output LSODA diagnostics
        real(dp), intent(in) :: first_step !! initial step magnitude when supplied
        real(dp), intent(in) :: max_step !! maximum step magnitude; positive infinity permitted
        real(dp), intent(in) :: min_step !! LSODA minimum retry step magnitude
        type(c_ptr), intent(out) :: handle !! owning result slot
        integer, intent(out) :: status !! 0 result created; 1 shape; 2 option; 6 allocation; numerical status is in result

        call ode_solve_impl( &
            fun, jac, vectorized_fun, events_fun, t_span, &
            y0, t_eval, rtol, atol, event_terminal, &
            event_direction, event_limit, jac_matrix, jac_pattern, indptr, &
            indices, data, tcrit, method, has_t_eval, &
            dense_output, vectorized, event_mode, jac_mode, has_pattern, &
            has_first_step, has_lband, lband, has_uband, uband, &
            max_steps, has_tcrit, has_lsoda_controls, max_order_adams, max_order_bdf, &
            print_switches, max_hnil, has_output_limit, output_limit, collect_output, &
            first_step, max_step, min_step, handle, status)
    end subroutine

    recursive subroutine ode_solve_sparse( &
        fun, jac, vectorized_fun, events_fun, sparse_fun, t_span, &
        y0, t_eval, rtol, atol, event_terminal, event_direction, &
        event_limit, jac_matrix, jac_pattern, indptr, indices, data, &
        tcrit, method, has_t_eval, dense_output, vectorized, event_mode, &
        jac_mode, has_pattern, has_first_step, has_lband, lband, has_uband, &
        uband, max_steps, has_tcrit, has_lsoda_controls, max_order_adams, max_order_bdf, &
        print_switches, max_hnil, has_output_limit, output_limit, collect_output, first_step, &
        max_step, min_step, handle, status)
        !! Solve a native real initial-value problem and own its result.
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
        !! @dimension z = size(data)
        !! @require z >= 0
        !! @dimension q = size(tcrit)
        !! @require q >= 0
        procedure(rhs_fun) :: fun !! right-hand side callback
        procedure(jac_fun) :: jac !! optional Jacobian callback; ignored unless jac_mode=1
        procedure(columns_fun) :: vectorized_fun !! batched right-hand side; ignored unless vectorized=1
        procedure(rhs_fun) :: events_fun !! event values; one component in scalar-event mode
        real(dp), intent(in) :: t_span(:) !! shape (s); initial/final times; success requires s=2
        real(dp), intent(in) :: y0(:) !! shape (n); initial state; native success requires n>=1
        real(dp), intent(in) :: t_eval(:) !! shape (p); output times; ignored when has_t_eval=0
        real(dp), intent(in) :: rtol(:) !! shape (r); r=0 omits, r=1 broadcasts, otherwise r=n required
        real(dp), intent(in) :: atol(:) !! shape (a); a=0 omits, a=1 broadcasts, otherwise a=n required
        integer, intent(in) :: event_terminal(:) !! shape (k); 0/1 terminal flags; k=1 scalar, k>=1 vector events
        real(dp), intent(in) :: event_direction(:) !! shape (k); requested crossing directions
        integer, intent(in) :: event_limit(:) !! shape (k); occurrence limits; 0 unlimited
        real(dp), intent(in) :: jac_matrix(:,:) !! shape (jrow,jcol); requires (n,n) when jac_mode=2
        integer, intent(in) :: jac_pattern(:,:) !! shape (prow,pcol); requires (n,n), 0/1 entries when has_pattern=1
        integer, intent(in) :: indptr(:) !! shape (c); one-based CSC pointers, c=n+1 when jac_mode=3
        integer, intent(in) :: indices(:) !! shape (z); CSC row indices in 1..n when jac_mode=3
        real(dp), intent(in) :: data(:) !! shape (z); CSC nonzero values for jac_mode=3
        real(dp), intent(in) :: tcrit(:) !! shape (q); LSODA critical times when has_tcrit=1
        integer, intent(in) :: method !! 0 RK23; 1 RK45; 2 DOP853; 3 Radau; 4 BDF; 5 LSODA
        integer, intent(in) :: has_t_eval !! 1 supplies output times, including empty; 0 omits
        integer, intent(in) :: dense_output !! 1 retains native dense solution; 0 does not
        integer, intent(in) :: vectorized !! 1 supplies batched RHS for finite-difference Jacobians
        integer, intent(in) :: event_mode !! 0 none; 1 scalar event; 2 vector event set
        integer, intent(in) :: jac_mode !! 0 none; 1 callback; 2 constant dense; 3 constant CSC; 4 CSC callback
        integer, intent(in) :: has_pattern !! 1 supplies structural Jacobian mask
        integer, intent(in) :: has_first_step !! 1 supplies first_step; 0 uses native selection
        integer, intent(in) :: has_lband !! 1 supplies lower LSODA bandwidth
        integer, intent(in) :: lband !! lower LSODA Jacobian bandwidth
        integer, intent(in) :: has_uband !! 1 supplies upper LSODA bandwidth
        integer, intent(in) :: uband !! upper LSODA Jacobian bandwidth
        integer, intent(in) :: max_steps !! native step-attempt capacity, positive
        integer, intent(in) :: has_tcrit !! 1 supplies LSODA critical times
        integer, intent(in) :: has_lsoda_controls !! 1 supplies LSODA order/message controls; 0 omits
        integer, intent(in) :: max_order_adams !! LSODA Adams order cap, 1..12
        integer, intent(in) :: max_order_bdf !! LSODA BDF order cap, 1..5
        integer, intent(in) :: print_switches !! 0 quiet; 1 print LSODA method switches
        integer, intent(in) :: max_hnil !! LSODA too-small-step message cap, nonnegative
        integer, intent(in) :: has_output_limit !! 1 supplies per-output LSODA step limit
        integer, intent(in) :: output_limit !! positive accepted-step cap per requested output
        integer, intent(in) :: collect_output !! 1 collects per-output LSODA diagnostics
        real(dp), intent(in) :: first_step !! initial step magnitude when supplied
        real(dp), intent(in) :: max_step !! maximum step magnitude; positive infinity permitted
        real(dp), intent(in) :: min_step !! LSODA minimum retry step magnitude
        type(c_ptr), intent(out) :: handle !! owning result slot
        integer, intent(out) :: status !! 0 result created; 1 shape; 2 option; 6 allocation; numerical status is in result
        procedure(sparse_fun_interface) :: sparse_fun !! transfers a new CSC record for each Jacobian request
        call ode_solve_impl( &
            fun, jac, vectorized_fun, events_fun, t_span, &
            y0, t_eval, rtol, atol, event_terminal, &
            event_direction, event_limit, jac_matrix, jac_pattern, indptr, &
            indices, data, tcrit, method, has_t_eval, &
            dense_output, vectorized, event_mode, jac_mode, has_pattern, &
            has_first_step, has_lband, lband, has_uband, uband, &
            max_steps, has_tcrit, has_lsoda_controls, max_order_adams, max_order_bdf, &
            print_switches, max_hnil, has_output_limit, output_limit, collect_output, &
            first_step, max_step, min_step, handle, status, &
            sparse_fun=sparse_fun)
    end subroutine

    recursive subroutine ode_solve_impl( &
        fun, jac, vectorized_fun, events_fun, t_span, y0, &
        t_eval, rtol, atol, event_terminal, event_direction, event_limit, &
        jac_matrix, jac_pattern, indptr, indices, data, tcrit, &
        method, has_t_eval, dense_output, vectorized, event_mode, jac_mode, &
        has_pattern, has_first_step, has_lband, lband, has_uband, uband, &
        max_steps, has_tcrit, has_lsoda_controls, max_order_adams, max_order_bdf, print_switches, &
        max_hnil, has_output_limit, output_limit, collect_output, first_step, max_step, &
        min_step, handle, status, sparse_fun)
        !! Solve a native real initial-value problem and own its result.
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
        !! @dimension z = size(data)
        !! @require z >= 0
        !! @dimension q = size(tcrit)
        !! @require q >= 0
        procedure(rhs_fun) :: fun !! right-hand side callback
        procedure(jac_fun) :: jac !! optional Jacobian callback; ignored unless jac_mode=1
        procedure(columns_fun) :: vectorized_fun !! batched right-hand side; ignored unless vectorized=1
        procedure(rhs_fun) :: events_fun !! event values; one component in scalar-event mode
        real(dp), intent(in) :: t_span(:) !! shape (s); initial/final times; success requires s=2
        real(dp), intent(in) :: y0(:) !! shape (n); initial state; native success requires n>=1
        real(dp), intent(in) :: t_eval(:) !! shape (p); output times; ignored when has_t_eval=0
        real(dp), intent(in) :: rtol(:) !! shape (r); r=0 omits, r=1 broadcasts, otherwise r=n required
        real(dp), intent(in) :: atol(:) !! shape (a); a=0 omits, a=1 broadcasts, otherwise a=n required
        integer, intent(in) :: event_terminal(:) !! shape (k); 0/1 terminal flags; k=1 scalar, k>=1 vector events
        real(dp), intent(in) :: event_direction(:) !! shape (k); requested crossing directions
        integer, intent(in) :: event_limit(:) !! shape (k); occurrence limits; 0 unlimited
        real(dp), intent(in) :: jac_matrix(:,:) !! shape (jrow,jcol); requires (n,n) when jac_mode=2
        integer, intent(in) :: jac_pattern(:,:) !! shape (prow,pcol); requires (n,n), 0/1 entries when has_pattern=1
        integer, intent(in) :: indptr(:) !! shape (c); one-based CSC pointers, c=n+1 when jac_mode=3
        integer, intent(in) :: indices(:) !! shape (z); CSC row indices in 1..n when jac_mode=3
        real(dp), intent(in) :: data(:) !! shape (z); CSC nonzero values for jac_mode=3
        real(dp), intent(in) :: tcrit(:) !! shape (q); LSODA critical times when has_tcrit=1
        integer, intent(in) :: method !! 0 RK23; 1 RK45; 2 DOP853; 3 Radau; 4 BDF; 5 LSODA
        integer, intent(in) :: has_t_eval !! 1 supplies output times, including empty; 0 omits
        integer, intent(in) :: dense_output !! 1 retains native dense solution; 0 does not
        integer, intent(in) :: vectorized !! 1 supplies batched RHS for finite-difference Jacobians
        integer, intent(in) :: event_mode !! 0 none; 1 scalar event; 2 vector event set
        integer, intent(in) :: jac_mode !! 0 none; 1 callback; 2 constant dense; 3 constant CSC; 4 CSC callback
        integer, intent(in) :: has_pattern !! 1 supplies structural Jacobian mask
        integer, intent(in) :: has_first_step !! 1 supplies first_step; 0 uses native selection
        integer, intent(in) :: has_lband !! 1 supplies lower LSODA bandwidth
        integer, intent(in) :: lband !! lower LSODA Jacobian bandwidth
        integer, intent(in) :: has_uband !! 1 supplies upper LSODA bandwidth
        integer, intent(in) :: uband !! upper LSODA Jacobian bandwidth
        integer, intent(in) :: max_steps !! native step-attempt capacity, positive
        integer, intent(in) :: has_tcrit !! 1 supplies LSODA critical times
        integer, intent(in) :: has_lsoda_controls !! 1 supplies LSODA order/message controls; 0 omits
        integer, intent(in) :: max_order_adams !! LSODA Adams order cap, 1..12
        integer, intent(in) :: max_order_bdf !! LSODA BDF order cap, 1..5
        integer, intent(in) :: print_switches !! 0 quiet; 1 print LSODA method switches
        integer, intent(in) :: max_hnil !! LSODA too-small-step message cap, nonnegative
        integer, intent(in) :: has_output_limit !! 1 supplies per-output LSODA step limit
        integer, intent(in) :: output_limit !! positive accepted-step cap per requested output
        integer, intent(in) :: collect_output !! 1 collects per-output LSODA diagnostics
        real(dp), intent(in) :: first_step !! initial step magnitude when supplied
        real(dp), intent(in) :: max_step !! maximum step magnitude; positive infinity permitted
        real(dp), intent(in) :: min_step !! LSODA minimum retry step magnitude
        type(c_ptr), intent(out) :: handle !! owning result slot
        integer, intent(out) :: status !! 0 result created; 1 shape; 2 option; 6 allocation; numerical status is in result
        procedure(sparse_fun_interface), optional :: sparse_fun !! optional owned CSC-record callback
        type(ode_box), pointer :: box
        integer :: info
        character(len=6), parameter :: methods(0:5) = [character(len=6) :: 'RK23','RK45','DOP853','Radau','BDF','LSODA']
        real(dp), allocatable :: output_times(:), rel(:), absolute(:), critical(:), constant(:,:), first
        integer, allocatable :: lower_band, upper_band, adams, bdf_order, hnil, output_steps
        logical, allocatable :: pattern(:,:), switches
        type(ivp_sparse_matrix), allocatable :: sparse
        type(ivp_event_set), allocatable :: event_set
        procedure(native_sparse_interface), pointer :: sparse_ptr
        procedure(jac_fun), pointer :: jac_ptr
        procedure(columns_fun), pointer :: vector_ptr
        procedure(scalar_event_interface), pointer :: scalar_ptr
        procedure(rhs_fun), pointer :: events_callback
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
        if (has_lband/=0 .and. has_lband/=1) return
        if (has_uband/=0 .and. has_uband/=1) return
        if (has_tcrit/=0 .and. has_tcrit/=1) return
        if (has_lsoda_controls/=0 .and. has_lsoda_controls/=1) return
        if (print_switches/=0 .and. print_switches/=1) return
        if (has_output_limit/=0 .and. has_output_limit/=1) return
        if (collect_output/=0 .and. collect_output/=1) return
        if (method<0 .or. method>5 .or. event_mode<0 .or. event_mode>2) return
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
        if (has_tcrit==1) allocate(critical,source=tcrit)
        if (has_first_step==1) allocate(first,source=first_step)
        if (has_lband==1) allocate(lower_band,source=lband)
        if (has_uband==1) allocate(upper_band,source=uband)
        if (has_output_limit==1) allocate(output_steps,source=output_limit)
        if (has_lsoda_controls==1) then
            allocate(adams,source=max_order_adams)
            allocate(bdf_order,source=max_order_bdf)
            allocate(hnil,source=max_hnil)
            allocate(switches,source=print_switches==1)
        end if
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
        box%family=1
        box%ivp=solve_ivp(fun,t_span,y0,method=trim(methods(method)),t_eval=output_times, &
            dense_output=dense_output==1,rtol=rel,atol=absolute,first_step=first,max_step=max_step, &
            max_steps=max_steps,events=scalar_ptr,event_set=event_set,jac=jac_ptr, &
            event_terminal=scalar_terminal(),event_direction=scalar_direction(), &
            event_max_occurrences=scalar_limit(),min_step=min_step,lband=lower_band,uband=upper_band, &
            jac_matrix=constant,jac_sparsity=pattern,fun_vectorized=vector_ptr,jac_sparse_matrix=sparse,jac_sparse=sparse_ptr, &
            lsoda_tcrit=critical,lsoda_max_order_adams=adams,lsoda_max_order_bdf=bdf_order, &
            lsoda_output_max_steps=output_steps,lsoda_collect_output_info=collect_output==1, &
            lsoda_print_switches=switches,lsoda_max_hnil_messages=hnil)
        handle=c_loc(box)
        status=0
        contains
            recursive subroutine sparse_adapter(t,y,matrix)
                !! n=size(y)=size(y0)>=1; successful Jacobians have shape (n,n).
                real(dp), intent(in) :: t !! independent variable
                real(dp), intent(in) :: y(:) !! shape (n); state requesting the Jacobian
                type(ivp_sparse_matrix), intent(out) :: matrix !! copied native one-based CSC Jacobian
                type(c_ptr) :: owner
                type(ode_csc_box), pointer :: payload
                integer :: release_status
                matrix=ivp_csc_matrix(0,0,[integer ::],[integer ::],[real(dp) ::])
                owner=c_null_ptr
                if (associated(sparse_callback)) call sparse_callback(t,y,owner)
                if (c_associated(owner)) then
                    call c_f_pointer(owner,payload)
                    matrix=payload%matrix
                    call ode_csc_release(owner,release_status)
                end if
            end subroutine
            recursive function scalar_event(t,y) result(value)
                real(dp), intent(in) :: t !! independent variable
                real(dp), intent(in) :: y(:) !! shape (n); state, n=size(y0)
                real(dp) :: value, values(1)
                call events_callback(t,y,values)
                value=values(1)
            end function
            function scalar_terminal() result(value)
                logical :: value
                value=.false.
                if (event_mode==1) value=event_terminal(1)==1
            end function
            function scalar_direction() result(value)
                real(dp) :: value
                value=0.0_dp
                if (event_mode==1) value=event_direction(1)
            end function
            function scalar_limit() result(value)
                integer :: value
                value=0
                if (event_mode==1) value=event_limit(1)
            end function
    end subroutine

    recursive subroutine ode_odeint( &
        fun, jac, y0, times, rtol, atol, &
        tcrit, tfirst, has_jac, col_deriv, has_ml, ml, &
        has_mu, mu, mxstep, has_tcrit, mxordn, mxords, &
        full_output, ixpr, mxhnil, printmessg, h0, hmax, &
        hmin, handle, status)
        !! Solve native odeint/odeint_tfirst and own its complete result.
        !! @dimension n = size(y0)
        !! @require n >= 0
        !! @dimension m = size(times)
        !! @require m >= 0
        !! @dimension r = size(rtol)
        !! @require r >= 0
        !! @dimension a = size(atol)
        !! @require a >= 0
        !! @dimension q = size(tcrit)
        !! @require q >= 0
        procedure(rhs_fun) :: fun !! native RHS; adapter receives (t,y)
        procedure(jac_fun) :: jac !! dense or packed native Jacobian when has_jac=1
        real(dp), intent(in) :: y0(:) !! shape (n); initial state
        real(dp), intent(in) :: times(:) !! shape (m); monotone requested times, repeats allowed
        real(dp), intent(in) :: rtol(:) !! shape (r); empty omits, singleton broadcasts, otherwise native vector
        real(dp), intent(in) :: atol(:) !! shape (a); empty omits, singleton broadcasts, otherwise native vector
        real(dp), intent(in) :: tcrit(:) !! shape (q); critical times when has_tcrit=1
        integer, intent(in) :: tfirst !! 1 calls native odeint_tfirst; 0 calls native odeint
        integer, intent(in) :: has_jac !! 1 supplies Jacobian; 0 omits
        integer, intent(in) :: col_deriv !! 1 transposes caller Jacobian before native use
        integer, intent(in) :: has_ml !! 1 supplies lower bandwidth
        integer, intent(in) :: ml !! lower LSODA bandwidth
        integer, intent(in) :: has_mu !! 1 supplies upper bandwidth
        integer, intent(in) :: mu !! upper LSODA bandwidth
        integer, intent(in) :: mxstep !! accepted-step cap per output; zero means 500
        integer, intent(in) :: has_tcrit !! 1 supplies critical times, including empty
        integer, intent(in) :: mxordn !! Adams order cap; zero means native default
        integer, intent(in) :: mxords !! BDF order cap; zero means native default
        integer, intent(in) :: full_output !! 1 collects per-output diagnostics
        integer, intent(in) :: ixpr !! 1 prints method-switch messages
        integer, intent(in) :: mxhnil !! too-small-step message cap; zero means native default
        integer, intent(in) :: printmessg !! 1 prints final integration message
        real(dp), intent(in) :: h0 !! initial step magnitude; zero selects automatically
        real(dp), intent(in) :: hmax !! maximum step magnitude; zero means unlimited
        real(dp), intent(in) :: hmin !! minimum retry step magnitude, nonnegative
        type(c_ptr), intent(out) :: handle !! new owning result; null on transport failure
        integer, intent(out) :: &
            status !! 0 result created; 1 shape; 2 option; 6 allocation; numerical status is in result
        type(ode_box), pointer :: box
        integer :: info
        integer, allocatable :: lower_band, upper_band
        real(dp), allocatable :: rel(:), absolute(:), critical(:)
        procedure(jac_fun), pointer :: jac_ptr
        procedure(jac_yfirst), pointer :: jac_y_ptr
        procedure(rhs_fun), pointer :: rhs_callback
        rhs_callback=>fun
        handle=c_null_ptr
        status=2
        if (tfirst/=0 .and. tfirst/=1) return
        if (has_jac/=0 .and. has_jac/=1) return
        if (col_deriv/=0 .and. col_deriv/=1) return
        if (has_ml/=0 .and. has_ml/=1) return
        if (has_mu/=0 .and. has_mu/=1) return
        if (has_tcrit/=0 .and. has_tcrit/=1) return
        if (full_output/=0 .and. full_output/=1) return
        if (ixpr/=0 .and. ixpr/=1) return
        if (printmessg/=0 .and. printmessg/=1) return
        call tolerances(rtol,size(y0),rel)
        call tolerances(atol,size(y0),absolute)
        if (has_ml==1) allocate(lower_band,source=ml)
        if (has_mu==1) allocate(upper_band,source=mu)
        if (has_tcrit==1) allocate(critical,source=tcrit)
        nullify(jac_ptr,jac_y_ptr)
        if (has_jac==1) then
            jac_ptr=>jac
            jac_y_ptr=>jac_adapter
        end if
        allocate(box,stat=info)
        status=6
        if (info/=0) return
        box%family=2
        box%times=times
        if (tfirst==1) then
            box%legacy=odeint_tfirst(fun,y0,times,rtol=rel,atol=absolute,dfun=jac_ptr, &
                col_deriv=col_deriv==1,ml=lower_band,mu=upper_band,h0=h0,hmax=hmax,hmin=hmin, &
                mxstep=mxstep,tcrit=critical,mxordn=mxordn,mxords=mxords,full_output=full_output==1, &
                ixpr=ixpr==1,mxhnil=mxhnil,printmessg=printmessg==1)
        else
            box%legacy=odeint(rhs_adapter,y0,times,rtol=rel,atol=absolute,dfun=jac_y_ptr, &
                col_deriv=col_deriv==1,ml=lower_band,mu=upper_band,h0=h0,hmax=hmax,hmin=hmin, &
                mxstep=mxstep,tcrit=critical,mxordn=mxordn,mxords=mxords,full_output=full_output==1, &
                ixpr=ixpr==1,mxhnil=mxhnil,printmessg=printmessg==1)
        end if
        handle=c_loc(box)
        status=0
        contains
            recursive subroutine rhs_adapter(y,t,values)
                !! n=size(y)=size(y0)>=0.
                real(dp), intent(in) :: y(:) !! shape (n); state
                real(dp), intent(in) :: t !! independent variable
                real(dp), intent(out) :: values(:) !! shape (n); derivatives
                call rhs_callback(t,y,values)
            end subroutine
            recursive subroutine jac_adapter(y,t,values)
                !! n=size(y)=size(y0); r=size(values,1); c=size(values,2), set by native Jacobian controls.
                real(dp), intent(in) :: y(:) !! shape (n); state
                real(dp), intent(in) :: t !! independent variable
                real(dp), intent(out) :: values(:,:) !! shape (r,c); solver-requested dense/packed Jacobian
                call jac_ptr(t,y,values)
            end subroutine
    end subroutine

    recursive subroutine ode_destroy( &
        handle, status)
        !! Destroy an owned ODE result; null is harmless.
        type(c_ptr), intent(inout) :: handle !! owning result slot; null after destruction
        integer, intent(out) :: &
            status !! 0 released or already null
        type(ode_box), pointer :: box
        if (c_associated(handle)) then
            call c_f_pointer(handle,box)
            deallocate(box)
            handle=c_null_ptr
        end if
        status=0
    end subroutine

    recursive subroutine ode_info( &
        handle, family, n, m, e, k, &
        d, message_size, native_status, success, dense, nfev, &
        njev, nlu, nsteps, naccepted, nrejected, imxer, &
        lenrw, leniw, status)
        !! Query native solver metadata and exact output lengths.
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        integer, intent(out) :: family !! 1 solve_ivp; 2 odeint
        integer, intent(out) :: n !! state row count
        integer, intent(out) :: m !! stored output point count
        integer, intent(out) :: e !! flat event count
        integer, intent(out) :: k !! event-function count
        integer, intent(out) :: d !! diagnostic output count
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
        integer, intent(out) :: imxer !! legacy error-component index; -1 when unavailable
        integer, intent(out) :: lenrw !! legacy required real workspace length
        integer, intent(out) :: leniw !! legacy required integer workspace length
        integer, intent(out) :: &
            status !! 0 success; 5 null handle
        type(ode_box), pointer :: box
        family=0
        n=0
        m=0
        e=0
        k=0
        d=0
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
        imxer=0
        lenrw=0
        leniw=0
        imxer=-1
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,d,message_size)
        family=box%family
        if (family==1) then
            native_status=box%ivp%status
            success=merge(1,0,box%ivp%success)
            if (allocated(box%ivp%sol%t)) dense=1
            nfev=box%ivp%nfev
            njev=box%ivp%njev
            nlu=box%ivp%nlu
            nsteps=box%ivp%nsteps
            naccepted=box%ivp%naccepted
            nrejected=box%ivp%nrejected
        else
            native_status=box%legacy%status
            success=merge(1,0,box%legacy%success)
            nfev=box%legacy%nfev
            njev=box%legacy%njev
            nlu=box%legacy%nlu
            nsteps=box%legacy%nsteps
            naccepted=box%legacy%naccepted
            nrejected=box%legacy%nrejected
            imxer=box%legacy%imxer
            lenrw=box%legacy%lenrw
            leniw=box%legacy%leniw
        end if
        status=0
    end subroutine

    recursive subroutine ode_arrays( &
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
        real(dp), intent(out) :: states(:,:) !! shape (n,m); state columns; n,m from ode_info
        real(dp), intent(out) :: event_times(:) !! shape (e); native flat event times
        real(dp), intent(out) :: event_states(:,:) !! shape (n,e); native flat event state columns
        integer, intent(out) :: event_indices(:) !! shape (e); one-based native event-function indices
        integer, intent(out) :: event_counts(:) !! shape (k); event occurrence counts
        integer, intent(out) :: &
            status !! 0 success; 1 output shape; 5 null handle
        type(ode_box), pointer :: box
        integer :: n,m,e,k,d,l
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,d,l)
        status=1
        if (size(times)/=m .or. any(shape(states)/=[n,m])) return
        if (size(event_times)/=e .or. any(shape(event_states)/=[n,e])) return
        if (size(event_indices)/=e .or. size(event_counts)/=k) return
        if (box%family==1) then
            if (allocated(box%ivp%t)) times=box%ivp%t
            if (allocated(box%ivp%y)) states=box%ivp%y
            if (allocated(box%ivp%t_events)) event_times=box%ivp%t_events
            if (allocated(box%ivp%y_events)) event_states=box%ivp%y_events
            if (allocated(box%ivp%event_indices)) event_indices=box%ivp%event_indices
            if (allocated(box%ivp%event_counts)) event_counts=box%ivp%event_counts
        else
            if (size(box%times)<m) return
            times=box%times(:m)
            states=transpose(box%legacy%y)
        end if
        status=0
    end subroutine

    recursive subroutine ode_message( &
        handle, codes, status)
        !! Copy a native message as portable integer ASCII codes.
        !! @dimension l = size(codes)
        !! @require l >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        integer, intent(out) :: codes(:) !! shape (l); native message ASCII codes, without terminator
        integer, intent(out) :: &
            status !! 0 success; 1 message length; 5 null handle
        type(ode_box), pointer :: box
        integer :: n,m,e,k,d,l,i
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,d,l)
        status=1
        if (size(codes)/=l) return
        do i=1,l
            if (box%family==1) then
                codes(i)=iachar(box%ivp%message(i:i))
            else
                codes(i)=iachar(box%legacy%message(i:i))
            end if
        end do
        status=0
    end subroutine

    recursive subroutine ode_diagnostics( &
        handle, real_info, integer_info, status)
        !! Copy exact-size native LSODA diagnostic tables.
        !! @dimension rr = size(real_info,1)
        !! @require rr >= 0
        !! @dimension d = size(real_info,2)
        !! @require d >= 0
        !! @dimension ir = size(integer_info,1)
        !! @require ir >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        real(dp), intent(out) :: real_info(:,:) !! shape (rr,d); rows hu,tcur,tolsf,tsw; rr=4
        integer, intent(out) :: integer_info(:,:) !! shape (ir,d); rows nst,nfe,nje,nqu,mused; ir=5
        integer, intent(out) :: &
            status !! 0 success; 1 diagnostic shape; 5 null handle
        type(ode_box), pointer :: box
        integer :: n,m,e,k,d,l
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,d,l)
        status=1
        if (any(shape(real_info)/=[4,d]) .or. any(shape(integer_info)/=[5,d])) return
        if (box%family==1) then
            real_info(1,:)=box%ivp%lsoda_hu
            real_info(2,:)=box%ivp%lsoda_tcur
            real_info(3,:)=box%ivp%lsoda_tolsf
            real_info(4,:)=box%ivp%lsoda_tsw
            integer_info(1,:)=box%ivp%lsoda_nst
            integer_info(2,:)=box%ivp%lsoda_nfe
            integer_info(3,:)=box%ivp%lsoda_nje
            integer_info(4,:)=box%ivp%lsoda_nqu
            integer_info(5,:)=box%ivp%lsoda_mused
        else
            real_info(1,:)=box%legacy%hu
            real_info(2,:)=box%legacy%tcur
            real_info(3,:)=box%legacy%tolsf
            real_info(4,:)=box%legacy%tsw
            integer_info(1,:)=box%legacy%nst
            integer_info(2,:)=box%legacy%nfe
            integer_info(3,:)=box%legacy%nje
            integer_info(4,:)=box%legacy%nqu
            integer_info(5,:)=box%legacy%mused
        end if
        status=0
    end subroutine

    recursive subroutine ode_dense( &
        handle, times, states, status)
        !! Evaluate retained native dense output; preserve native query statuses.
        !! @dimension p = size(times)
        !! @require p >= 0
        !! @dimension n = size(states,1)
        !! @require n >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        real(dp), intent(in) :: times(:) !! shape (p); dense-output query points
        real(dp), intent(out) :: states(:,:) !! shape (n,p); interpolated state columns
        integer, intent(out) :: &
            status !! 0 success; 1 output shape; 2 no dense solution; 5 null; negative native query status
        type(ode_box), pointer :: box
        real(dp), allocatable :: values(:,:)
        integer :: n,m,e,k,d,l
        states=quiet_nan(0.0_dp)
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call box_sizes(box,n,m,e,k,d,l)
        status=1
        if (any(shape(states)/=[n,size(times)])) return
        status=2
        if (box%family/=1) return
        if (.not. allocated(box%ivp%sol%t)) return
        call box%ivp%sol%evaluate(times,values,status)
        if (all(shape(values)==shape(states))) states=values
    end subroutine

    recursive subroutine ode_event( &
        handle, event_index, times, states, status)
        !! Call native grouped-event methods; invalid indices give empty groups.
        !! @dimension p = size(times)
        !! @require p >= 0
        !! @dimension n = size(states,1)
        !! @require n >= 0
        type(c_ptr), intent(in) :: handle !! live owned result; null returns 5
        integer, intent(in) :: event_index !! one-based native event-function index
        real(dp), intent(out) :: times(:) !! shape (p); grouped native event times
        real(dp), intent(out) :: states(:,:) !! shape (n,p); grouped native event state columns
        integer, intent(out) :: &
            status !! 0 success; 1 output shape; 2 wrong result family; 5 null handle
        type(ode_box), pointer :: box
        real(dp), allocatable :: values(:,:),points(:)
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        status=2
        if (box%family/=1) return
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
    subroutine box_sizes(box,n,m,e,k,d,l)
        type(ode_box), intent(in) :: box !! native result storage
        integer, intent(out) :: n !! state component count
        integer, intent(out) :: m !! stored output point count
        integer, intent(out) :: e !! flat event count
        integer, intent(out) :: k !! event-function count
        integer, intent(out) :: d !! LSODA diagnostic count
        integer, intent(out) :: l !! native message length
        n=0
        m=0
        e=0
        k=0
        d=0
        l=0
        if (box%family==1) then
            if (allocated(box%ivp%y)) then
                n=size(box%ivp%y,1)
                m=size(box%ivp%y,2)
            end if
            if (allocated(box%ivp%t_events)) e=size(box%ivp%t_events)
            k=box%ivp%n_event_functions
            if (allocated(box%ivp%lsoda_hu)) d=size(box%ivp%lsoda_hu)
            if (allocated(box%ivp%message)) l=len(box%ivp%message)
        else
            n=size(box%legacy%y,2)
            m=size(box%legacy%y,1)
            d=size(box%legacy%hu)
            if (allocated(box%legacy%message)) l=len(box%legacy%message)
        end if
    end subroutine

    recursive subroutine ode_csc_make(nrows,ncols,indptr,indices,data,handle,status)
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
        real(dp), intent(in) :: data(:) !! shape (z); unvalidated matrix values
        type(c_ptr), intent(out) :: handle !! newly owned CSC record, independent of input buffers
        integer, intent(out) :: status !! 0 created; 6 outer record allocation failure
        type(ode_csc_box), pointer :: box
        integer :: allocation_status
        handle=c_null_ptr
        allocate(box,stat=allocation_status)
        status=6
        if (allocation_status/=0) return
        box%matrix=ivp_csc_matrix(nrows,ncols,indptr,indices,data)
        handle=c_loc(box)
        status=0
    end subroutine
    recursive subroutine ode_csc_release(handle,status)
        !! Release an owned CSC record; null is harmless.
        type(c_ptr), intent(inout) :: handle !! owner slot; null after release
        integer, intent(out) :: status !! 0 released or already null
        type(ode_csc_box), pointer :: box
        if (c_associated(handle)) then
            call c_f_pointer(handle,box)
            deallocate(box)
            handle=c_null_ptr
        end if
        status=0
    end subroutine
    recursive subroutine ode_csc_info(handle,nrows,ncols,pointer_count,index_count,data_count,valid,status)
        !! Query candidate dimensions and native structural/finite-value validity.
        type(c_ptr), intent(in) :: handle !! live CSC record; null returns 5
        integer, intent(out) :: nrows !! candidate row count
        integer, intent(out) :: ncols !! candidate column count
        integer, intent(out) :: pointer_count !! column-pointer buffer length
        integer, intent(out) :: index_count !! row-index buffer length
        integer, intent(out) :: data_count !! matrix-value buffer length
        integer, intent(out) :: valid !! 1 native-valid CSC matrix; 0 invalid candidate
        integer, intent(out) :: status !! 0 success; 5 null handle
        type(ode_csc_box), pointer :: box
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
    recursive subroutine ode_csc_arrays(handle,indptr,indices,data,status)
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
        real(dp), intent(out) :: data(:) !! shape (z); matrix values; z from csc_info
        integer, intent(out) :: status !! 0 success; 1 length mismatch; 5 null handle
        type(ode_csc_box), pointer :: box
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
