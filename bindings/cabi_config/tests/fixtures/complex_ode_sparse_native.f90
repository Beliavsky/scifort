! SPDX-License-Identifier: MIT
program complex_ode_sparse_native_agreement
    use iso_c_binding, only : c_int,c_double,c_ptr,c_null_ptr,c_funloc,c_associated,c_loc
    use scifort_kinds, only : dp
    use scifort_integrate_ivp_complex, only : solve_ivp_complex,solve_ivp_complex_result
    use scifort_c_api_generated_complex_ode
    use scifort_integrate_sparse_jacobian, only : ivp_complex_sparse_matrix,ivp_csc_matrix
    implicit none
    character(len=6), parameter :: methods(0:3)=[character(len=6) :: 'RK23','RK45','DOP853','BDF']
    real(dp) :: span(2)=[0.0_dp,2.0_dp],output_times(3)=[0.0_dp,.3_dp,1.0_dp]
    complex(dp) :: initial(2)=[(1.0_dp,0.0_dp),(2.0_dp,1.0_dp)]
    real(c_double) :: initial_pairs(2,2),relative(1)=1e-8_dp,absolute(1)=1e-11_dp
    real(c_double) :: direction(1)=0,empty_matrix(2,0,0),empty_complex(2,0)
    integer(c_int) :: terminal(1)=0,limits(1)=0,empty_integer(0),empty_integer_matrix(0,0)
    integer(c_int), target :: failure=1
    integer(c_int) :: status,method,n,m,e,k,l,native_status,success,dense,nfev,njev,nlu
    integer(c_int) :: nsteps,naccepted,nrejected
    type(c_ptr) :: handle,old
    type(solve_ivp_complex_result) :: expected
    real(c_double), allocatable :: times(:),states(:,:,:),event_times(:),event_states(:,:,:)
    integer(c_int), allocatable :: event_indices(:),event_counts(:),codes(:)
    real(c_double) :: query(2)=[.1_dp,1.4_dp],interpolated(2,2,2)
    complex(dp), allocatable :: native_values(:,:),grouped_states(:,:)
    real(dp), allocatable :: grouped_times(:)
    real(c_double), allocatable :: group_times(:),group_states(:,:,:)
    integer :: i
    initial_pairs(1,:)=real(initial,dp)
    initial_pairs(2,:)=aimag(initial)
    do method=3,3
        expected=solve_ivp_complex(rhs,span,initial,method=trim(methods(method)), &
            t_eval=output_times,rtol=relative(1),atol=absolute(1),max_step=.2_dp, &
            max_steps=100000,dense_output=.true.,events=event,event_terminal=.false., &
            event_direction=0.0_dp,event_max_occurrences=0,jac_sparse=native_sparse)
        handle=c_null_ptr
        call construct(method,c_null_ptr)
        if (status/=0 .or. .not. c_associated(handle)) error stop 1
        call info()
        if (status/=0 .or. native_status/=expected%status) error stop 2
        if (success/=merge(1,0,expected%success) .or. dense/=1) error stop 3
        if (nfev/=expected%nfev .or. njev/=expected%njev .or. nlu/=expected%nlu) error stop 4
        if (nsteps/=expected%nsteps .or. naccepted/=expected%naccepted) error stop 5
        if (nrejected/=expected%nrejected) error stop 6
        if (n/=2 .or. m/=3 .or. e/=size(expected%t_events) .or. k/=1) error stop 7
        allocate(times(m),states(2,n,m),event_times(e),event_states(2,n,e),event_indices(e),event_counts(k),codes(l))
        call scifort_complex_ode_arrays_f64(m,n,e,k,handle,times,states,event_times,event_states, &
            event_indices,event_counts,status)
        if (status/=0 .or. any(times/=expected%t)) error stop 8
        if (any(cmplx(states(1,:,:),states(2,:,:),kind=dp)/=expected%y)) error stop 9
        if (any(event_times/=expected%t_events) .or. any(event_indices/=expected%event_indices)) error stop 10
        if (any(cmplx(event_states(1,:,:),event_states(2,:,:),kind=dp)/=expected%y_events)) error stop 11
        if (any(event_counts/=expected%event_counts)) error stop 12
        call scifort_complex_ode_message_f64(l,handle,codes,status)
        if (status/=0 .or. l/=len(expected%message)) error stop 13
        do i=1,l
            if (codes(i)/=iachar(expected%message(i:i))) error stop 14
        end do
        call expected%sol%evaluate(query,native_values)
        call scifort_complex_ode_dense_f64(2_c_int,n,handle,query,interpolated,status)
        if (status/=0) error stop 15
        if (any(cmplx(interpolated(1,:,:),interpolated(2,:,:),kind=dp)/=native_values)) error stop 16
        grouped_times=expected%event_times_for(1)
        grouped_states=expected%event_states_for(1)
        allocate(group_times(e),group_states(2,n,e))
        call scifort_complex_ode_event_f64(e,n,handle,1_c_int,group_times,group_states,status)
        if (status/=0 .or. any(group_times/=grouped_times)) error stop 17
        if (any(cmplx(group_states(1,:,:),group_states(2,:,:),kind=dp)/=grouped_states)) error stop 18
        old=handle
        call construct(method,c_loc(failure))
        if (status/=8 .or. .not. c_associated(handle,old)) error stop 19
        call scifort_complex_ode_destroy_f64(handle,status)
        if (status/=0 .or. c_associated(handle)) error stop 20
        call scifort_complex_ode_destroy_f64(handle,status)
        if (status/=0) error stop 21
        call info()
        if (status/=5) error stop 22
        deallocate(times,states,event_times,event_states,event_indices,event_counts,codes,group_times,group_states)
    end do
    print *, 'complex sparse ODE native/C exact agreement passed'
contains
    subroutine construct(method,context)
        integer(c_int), intent(in) :: method !! reviewed complex method code, 0..3
        type(c_ptr), intent(in) :: context !! borrowed failure switch, or null for success
        call scifort_complex_ode_solve_sparse_f64( &
            s=2_c_int, &
            n=2_c_int, &
            p=3_c_int, &
            r=1_c_int, &
            a=1_c_int, &
            k=1_c_int, &
            jrow=0_c_int, &
            jcol=0_c_int, &
            prow=0_c_int, &
            pcol=0_c_int, &
            c=0_c_int, &
            z=0_c_int, &
            fun=c_funloc(c_rhs), &
            context=context, &
            jac=c_funloc(c_jac), &
            jac_context=c_null_ptr, &
            vectorized_fun=c_funloc(c_columns), &
            vectorized_context=c_null_ptr, &
            events_fun=c_funloc(c_event), &
            events_context=c_null_ptr, &
        sparse_fun=c_funloc(c_sparse), &
        sparse_context=c_null_ptr, &
            t_span=span, &
            y0=initial_pairs, &
            t_eval=output_times, &
            rtol=relative, &
            atol=absolute, &
            event_terminal=terminal, &
            event_direction=direction, &
            event_limit=limits, &
            jac_matrix=empty_matrix, &
            jac_pattern=empty_integer_matrix, &
            indptr=empty_integer, &
            indices=empty_integer, &
            data=empty_complex, &
            method=method, &
            has_t_eval=1_c_int, &
            dense_output=1_c_int, &
            vectorized=0_c_int, &
            event_mode=1_c_int, &
            jac_mode=4_c_int, &
            has_pattern=0_c_int, &
            has_first_step=0_c_int, &
            max_steps=100000_c_int, &
            first_step=0.0_c_double, &
            max_step=.2_c_double, &
            handle=handle, &
            status=status)
    end subroutine
    subroutine info()
        call scifort_complex_ode_info_f64(handle,n,m,e,k,l,native_status,success,dense, &
            nfev,njev,nlu,nsteps,naccepted,nrejected,status)
    end subroutine
    subroutine rhs(t,y,dy)
        !! n=size(y)>=1; derivative length equals the state length.
        real(dp), intent(in) :: t !! independent variable
        complex(dp), intent(in) :: y(:) !! shape (n); state
        complex(dp), intent(out) :: dy(:) !! shape (n); derivative
        dy=cmplx(-aimag(y),real(y,dp),kind=dp)
    end subroutine
    function event(t,y) result(value)
        !! n=size(y)>=1.
        real(dp), intent(in) :: t !! independent variable
        complex(dp), intent(in) :: y(:) !! shape (n); state
        real(dp) :: value
        value=real(y(1),dp)
    end function
    function c_rhs(t,n,y,m,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable
        integer(c_int), value, intent(in) :: n !! logical state length
        real(c_double), intent(in) :: y(*) !! borrowed real/imaginary state pairs; first 2*n entries
        integer(c_int), value, intent(in) :: m !! logical derivative length
        real(c_double), intent(out) :: values(*) !! derivative component pairs; first 2*m entries
        type(c_ptr), value, intent(in) :: context !! nonnull requests callback failure
        integer(c_int) :: code
        integer :: i
        code=1
        if (n/=m) return
        if (c_associated(context)) return
        do i=1,n
            values(2*i-1)=-y(2*i)
            values(2*i)=y(2*i-1)
        end do
        code=0
    end function
    function c_jac(t,n,y,nr,nc,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable, unused
        integer(c_int), value, intent(in) :: n !! logical state length
        real(c_double), intent(in) :: y(*) !! borrowed state component pairs; first 2*n entries
        integer(c_int), value, intent(in) :: nr !! output rows
        integer(c_int), value, intent(in) :: nc !! output columns
        real(c_double), intent(out) :: values(*) !! unused output component pairs
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        code=1
    end function
    function c_columns(t,nr,nc,y,mr,mc,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable, unused
        integer(c_int), value, intent(in) :: nr !! input rows
        integer(c_int), value, intent(in) :: nc !! input columns
        real(c_double), intent(in) :: y(*) !! borrowed state component pairs
        integer(c_int), value, intent(in) :: mr !! output rows
        integer(c_int), value, intent(in) :: mc !! output columns
        real(c_double), intent(out) :: values(*) !! unused derivative component pairs
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        code=1
    end function
    function c_event(t,n,y,m,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable, unused
        integer(c_int), value, intent(in) :: n !! logical state length
        real(c_double), intent(in) :: y(*) !! borrowed state component pairs
        integer(c_int), value, intent(in) :: m !! number of real event values
        real(c_double), intent(out) :: values(*) !! real event values
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        code=1
        if (n<1 .or. m/=1) return
        values(1)=y(1)
        code=0
    end function
    subroutine native_sparse(t,y,matrix)
        !! n=size(y)=2; this fixture supplies a diagonal n by n matrix.
        real(dp), intent(in) :: t !! independent variable, unused
        complex(dp), intent(in) :: y(:) !! shape (n); state, unused
        type(ivp_complex_sparse_matrix), intent(out) :: matrix !! independent diagonal Jacobian
        matrix=ivp_csc_matrix(2,2,[1,2,3],[1,2],[(0.0_dp,1.0_dp),(0.0_dp,1.0_dp)])
    end subroutine
    function c_sparse(t,n,y,owner,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable, unused
        integer(c_int), value, intent(in) :: n !! logical state length, 2
        real(c_double), intent(in) :: y(*) !! borrowed state components, unused
        type(c_ptr), intent(inout) :: owner !! initially null owning result slot
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        real(c_double) :: data(2,2)
        if (n/=2 .or. c_associated(owner)) error stop 31
        data(1,:)=0
        data(2,:)=1
        call scifort_complex_ode_csc_make_f64(3_c_int,2_c_int,2_c_int,2_c_int,2_c_int, &
            [1_c_int,2_c_int,3_c_int],[1_c_int,2_c_int],data,owner,code)
    end function
end program
