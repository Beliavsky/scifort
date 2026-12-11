! SPDX-License-Identifier: MIT
program ode_native_comparison
    use, intrinsic :: iso_c_binding, only : c_int,c_double,c_ptr,c_null_ptr,c_funloc,c_associated
    use scifort_kinds, only : dp
    use scifort_integrate_ivp, only : solve_ivp,solve_ivp_result
    use scifort_integrate_odeint, only : odeint,odeint_tfirst,odeint_result
    use scifort_c_api_generated_ode
    implicit none
    character(len=6), parameter :: methods(0:5) = &
        [character(len=6) :: 'RK23','RK45','DOP853','Radau','BDF','LSODA']
    real(dp) :: span(2)=[0.0_dp,1.0_dp],initial(2)=[1.0_dp,2.0_dp]
    real(dp) :: output_times(4)=[0.0_dp,.1_dp,.3_dp,1.0_dp]
    real(dp) :: rel(2)=1e-7_dp,absolute(2)=1e-10_dp
    real(dp) :: empty(0),empty_matrix(0,0)
    integer(c_int) :: empty_integer(0),empty_integer_matrix(0,0),status
    type(c_ptr) :: handle
    type(solve_ivp_result) :: expected
    type(odeint_result) :: legacy
    integer :: method,order
    do method=0,5
        expected=solve_ivp(rhs,span,initial,method=trim(methods(method)),t_eval=output_times, &
            rtol=rel,atol=absolute,dense_output=.true.,events=event, &
            event_terminal=.false.,event_direction=0.0_dp,event_max_occurrences=0)
    call scifort_ode_solve_f64( &
        s=2_c_int, &
        n=2_c_int, &
        p=4_c_int, &
        r=2_c_int, &
        a=2_c_int, &
        k=1_c_int, &
        jrow=0_c_int, &
        jcol=0_c_int, &
        prow=0_c_int, &
        pcol=0_c_int, &
        c=0_c_int, &
        z=0_c_int, &
        q=0_c_int, &
        fun=c_funloc(c_rhs), &
        context=c_null_ptr, &
        jac=c_funloc(c_jac), &
        jac_context=c_null_ptr, &
        vectorized_fun=c_funloc(c_columns), &
        vectorized_context=c_null_ptr, &
        events_fun=c_funloc(c_events), &
        events_context=c_null_ptr, &
        t_span=span, &
        y0=initial, &
        t_eval=output_times, &
        rtol=rel, &
        atol=absolute, &
        event_terminal=[0_c_int], &
        event_direction=[0.0_dp], &
        event_limit=[0_c_int], &
        jac_matrix=empty_matrix, &
        jac_pattern=empty_integer_matrix, &
        indptr=empty_integer, &
        indices=empty_integer, &
        data=empty, &
        tcrit=empty, &
        method=int(method,c_int), &
        has_t_eval=1_c_int, &
        dense_output=1_c_int, &
        vectorized=0_c_int, &
        event_mode=1_c_int, &
        jac_mode=0_c_int, &
        has_pattern=0_c_int, &
        has_first_step=0_c_int, &
        has_lband=0_c_int, &
        lband=0_c_int, &
        has_uband=0_c_int, &
        uband=0_c_int, &
        max_steps=100000_c_int, &
        has_tcrit=0_c_int, &
        has_lsoda_controls=0_c_int, &
        max_order_adams=12_c_int, &
        max_order_bdf=5_c_int, &
        print_switches=0_c_int, &
        max_hnil=0_c_int, &
        has_output_limit=0_c_int, &
        output_limit=1_c_int, &
        collect_output=0_c_int, &
        first_step=0.0_dp, &
        max_step=huge(1.0_dp), &
        min_step=0.0_dp, &
        handle=handle, &
        status=status)

        if (status/=0 .or. .not.c_associated(handle)) error stop 1
        call compare_ivp(expected)
        call scifort_ode_destroy_f64(handle,status)
        if (status/=0 .or. c_associated(handle)) error stop 2
        call scifort_ode_destroy_f64(handle,status)
        if (status/=0) error stop 3
    end do
    do order=0,1
        if (order==0) then
            legacy=odeint(rhs_yt,initial,output_times,rtol=rel,atol=absolute,full_output=.true.)
        else
            legacy=odeint_tfirst(rhs,initial,output_times,rtol=rel,atol=absolute,full_output=.true.)
        end if
    call scifort_ode_odeint_f64( &
        n=2_c_int, &
        m=4_c_int, &
        r=2_c_int, &
        a=2_c_int, &
        q=0_c_int, &
        fun=c_funloc(c_rhs), &
        context=c_null_ptr, &
        jac=c_funloc(c_jac), &
        jac_context=c_null_ptr, &
        y0=initial, &
        times=output_times, &
        rtol=rel, &
        atol=absolute, &
        tcrit=empty, &
        tfirst=int(order,c_int), &
        has_jac=0_c_int, &
        col_deriv=0_c_int, &
        has_ml=0_c_int, &
        ml=0_c_int, &
        has_mu=0_c_int, &
        mu=0_c_int, &
        mxstep=0_c_int, &
        has_tcrit=0_c_int, &
        mxordn=0_c_int, &
        mxords=0_c_int, &
        full_output=1_c_int, &
        ixpr=0_c_int, &
        mxhnil=0_c_int, &
        printmessg=0_c_int, &
        h0=0.0_dp, &
        hmax=0.0_dp, &
        hmin=0.0_dp, &
        handle=handle, &
        status=status)

        if (status/=0 .or. .not.c_associated(handle)) error stop 4
        call compare_legacy(legacy)
        call scifort_ode_destroy_f64(handle,status)
        if (status/=0 .or. c_associated(handle)) error stop 5
    end do
    print '(a)', 'ODE native/C exact agreement: PASS'
contains
    subroutine metadata(family,n,m,e,k,d,l,native_status,success,dense,nfev,njev,nlu, &
            nsteps,naccepted,nrejected,imxer,lenrw,leniw)
        integer(c_int), intent(out) :: family !! native result family
        integer(c_int), intent(out) :: n !! state dimension
        integer(c_int), intent(out) :: m !! output count
        integer(c_int), intent(out) :: e !! flat event count
        integer(c_int), intent(out) :: k !! event-function count
        integer(c_int), intent(out) :: d !! diagnostic count
        integer(c_int), intent(out) :: l !! message length
        integer(c_int), intent(out) :: native_status !! solver status
        integer(c_int), intent(out) :: success !! native success flag
        integer(c_int), intent(out) :: dense !! dense storage flag
        integer(c_int), intent(out) :: nfev !! RHS count
        integer(c_int), intent(out) :: njev !! Jacobian count
        integer(c_int), intent(out) :: nlu !! factorization count
        integer(c_int), intent(out) :: nsteps !! attempt count
        integer(c_int), intent(out) :: naccepted !! accepted steps
        integer(c_int), intent(out) :: nrejected !! rejected steps
        integer(c_int), intent(out) :: imxer !! native diagnostic
        integer(c_int), intent(out) :: lenrw !! native real workspace
        integer(c_int), intent(out) :: leniw !! native integer workspace
        call scifort_ode_info_f64(handle,family,n,m,e,k,d,l,native_status,success,dense, &
            nfev,njev,nlu,nsteps,naccepted,nrejected,imxer,lenrw,leniw,status)
        if (status/=0) error stop 6
    end subroutine
    subroutine message_matches(text,l)
        character(len=*), intent(in) :: text !! expected native message
        integer(c_int), intent(in) :: l !! queried message length
        integer(c_int), allocatable :: codes(:)
        integer :: i
        if (l/=len(text)) error stop 7
        allocate(codes(l))
        call scifort_ode_message_f64(l,handle,codes,status)
        if (status/=0) error stop 8
        do i=1,l
            if (codes(i)/=iachar(text(i:i))) error stop 9
        end do
    end subroutine
    subroutine compare_ivp(ref)
        type(solve_ivp_result), intent(in) :: ref !! direct native result
        integer(c_int) :: family,n,m,e,k,d,l,native_status,success,dense
        integer(c_int) :: nfev,njev,nlu,nsteps,naccepted,nrejected,imxer,lenrw,leniw
        real(dp), allocatable :: times(:),states(:,:),et(:),ey(:,:),dr(:,:),gy(:,:),gt(:),ny(:,:)
        integer(c_int), allocatable :: ei(:),ec(:),di(:,:)
        real(dp) :: query(2)=[.123_dp,.456_dp],dense_values(2,2)
        call metadata(family,n,m,e,k,d,l,native_status,success,dense,nfev,njev,nlu, &
            nsteps,naccepted,nrejected,imxer,lenrw,leniw)
        if (family/=1 .or. native_status/=ref%status .or. success/=merge(1,0,ref%success)) error stop 10
        if (nfev/=ref%nfev .or. njev/=ref%njev .or. nlu/=ref%nlu) error stop 11
        if (nsteps/=ref%nsteps .or. naccepted/=ref%naccepted .or. nrejected/=ref%nrejected) error stop 12
        if (n/=size(ref%y,1) .or. m/=size(ref%t) .or. e/=size(ref%t_events)) error stop 13
        if (k/=ref%n_event_functions .or. d/=size(ref%lsoda_hu) .or. dense/=1) error stop 14
        allocate(times(m),states(n,m),et(e),ey(n,e),ei(e),ec(k),dr(4,d),di(5,d))
        call scifort_ode_arrays_f64(m,n,e,k,handle,times,states,et,ey,ei,ec,status)
        if (status/=0 .or. any(times/=ref%t) .or. any(states/=ref%y)) error stop 15
        if (any(et/=ref%t_events) .or. any(ey/=ref%y_events)) error stop 16
        if (any(ei/=ref%event_indices) .or. any(ec/=ref%event_counts)) error stop 17
        call message_matches(ref%message,l)
        call scifort_ode_diagnostics_f64(4_c_int,d,5_c_int,handle,dr,di,status)
        if (status/=0) error stop 18
        call ref%sol%evaluate(query,ny)
        call scifort_ode_dense_f64(2_c_int,n,handle,query,dense_values,status)
        if (status/=0 .or. any(dense_values/=ny)) error stop 19
        gt=ref%event_times_for(1)
        gy=ref%event_states_for(1)
        call scifort_ode_event_f64(int(size(gt),c_int),n,handle,1_c_int,et,ey,status)
        if (status/=0 .or. any(et/=gt) .or. any(ey/=gy)) error stop 20
    end subroutine
    subroutine compare_legacy(ref)
        type(odeint_result), intent(in) :: ref !! direct native legacy result
        integer(c_int) :: family,n,m,e,k,d,l,native_status,success,dense
        integer(c_int) :: nfev,njev,nlu,nsteps,naccepted,nrejected,imxer,lenrw,leniw
        real(dp), allocatable :: times(:),states(:,:),et(:),ey(:,:),dr(:,:)
        integer(c_int), allocatable :: ei(:),ec(:),di(:,:)
        call metadata(family,n,m,e,k,d,l,native_status,success,dense,nfev,njev,nlu, &
            nsteps,naccepted,nrejected,imxer,lenrw,leniw)
        if (family/=2 .or. native_status/=ref%status .or. success/=merge(1,0,ref%success)) error stop 21
        if (nfev/=ref%nfev .or. njev/=ref%njev .or. nlu/=ref%nlu) error stop 22
        if (nsteps/=ref%nsteps .or. naccepted/=ref%naccepted .or. nrejected/=ref%nrejected) error stop 23
        if (imxer/=ref%imxer .or. lenrw/=ref%lenrw .or. leniw/=ref%leniw) error stop 24
        if (n/=size(ref%y,2) .or. m/=size(ref%y,1) .or. e/=0 .or. k/=0) error stop 25
        if (d/=size(ref%hu) .or. dense/=0) error stop 26
        allocate(times(m),states(n,m),et(e),ey(n,e),ei(e),ec(k),dr(4,d),di(5,d))
        call scifort_ode_arrays_f64(m,n,e,k,handle,times,states,et,ey,ei,ec,status)
        if (status/=0 .or. any(times/=output_times) .or. any(states/=transpose(ref%y))) error stop 27
        call message_matches(ref%message,l)
        call scifort_ode_diagnostics_f64(4_c_int,d,5_c_int,handle,dr,di,status)
        if (status/=0) error stop 28
        if (any(dr(1,:)/=ref%hu) .or. any(dr(2,:)/=ref%tcur)) error stop 29
        if (any(dr(3,:)/=ref%tolsf) .or. any(dr(4,:)/=ref%tsw)) error stop 30
        if (any(di(1,:)/=ref%nst) .or. any(di(2,:)/=ref%nfe)) error stop 31
        if (any(di(3,:)/=ref%nje) .or. any(di(4,:)/=ref%nqu) .or. any(di(5,:)/=ref%mused)) error stop 32
    end subroutine
    subroutine rhs(t,y,dy)
        !! n=size(y)>=1.
        real(dp), intent(in) :: t !! independent variable
        real(dp), intent(in) :: y(:) !! shape (n); state
        real(dp), intent(out) :: dy(:) !! shape (n); derivative
        dy=-2.0_dp*y
    end subroutine
    subroutine rhs_yt(y,t,dy)
        !! n=size(y)>=1.
        real(dp), intent(in) :: y(:) !! shape (n); state
        real(dp), intent(in) :: t !! independent variable
        real(dp), intent(out) :: dy(:) !! shape (n); derivative
        call rhs(t,y,dy)
    end subroutine
    function event(t,y) result(value)
        !! n=size(y)>=1.
        real(dp), intent(in) :: t !! independent variable
        real(dp), intent(in) :: y(:) !! shape (n); state
        real(dp) :: value
        value=y(1)-.5_dp
    end function
    function c_rhs(t,n,y,m,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable
        integer(c_int), value, intent(in) :: n !! input state length
        real(c_double), intent(in) :: y(n) !! state
        integer(c_int), value, intent(in) :: m !! derivative length
        real(c_double), intent(out) :: values(m) !! derivative values
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        code=1
        if (n/=m) return
        call rhs(t,y,values)
        code=0
    end function
    function c_jac(t,n,y,nr,nc,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable
        integer(c_int), value, intent(in) :: n !! state length
        real(c_double), intent(in) :: y(n) !! state
        integer(c_int), value, intent(in) :: nr !! Jacobian row count
        integer(c_int), value, intent(in) :: nc !! Jacobian column count
        real(c_double), intent(out) :: values(nr,nc) !! Jacobian values
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        values=0.0_dp
        code=0
    end function
    function c_columns(t,nr,nc,y,mr,mc,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable
        integer(c_int), value, intent(in) :: nr !! state rows
        integer(c_int), value, intent(in) :: nc !! state columns
        real(c_double), intent(in) :: y(nr,nc) !! state columns
        integer(c_int), value, intent(in) :: mr !! derivative rows
        integer(c_int), value, intent(in) :: mc !! derivative columns
        real(c_double), intent(out) :: values(mr,mc) !! derivative columns
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        code=1
        if (nr/=mr .or. nc/=mc) return
        values=-2.0_dp*y
        code=0
    end function
    function c_events(t,n,y,m,values,context) result(code) bind(c)
        real(c_double), value, intent(in) :: t !! independent variable
        integer(c_int), value, intent(in) :: n !! state length
        real(c_double), intent(in) :: y(n) !! state
        integer(c_int), value, intent(in) :: m !! event count
        real(c_double), intent(out) :: values(m) !! event values
        type(c_ptr), value, intent(in) :: context !! borrowed context, unused
        integer(c_int) :: code
        code=1
        if (m/=1 .or. n<1) return
        values(1)=event(t,y)
        code=0
    end function
end program
