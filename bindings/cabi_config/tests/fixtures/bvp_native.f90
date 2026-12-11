! SPDX-License-Identifier: MIT
program bvp_native_agreement
    use iso_c_binding, only : c_int,c_double,c_ptr,c_null_ptr,c_funloc,c_associated
    use scifort_kinds, only : dp
    use scifort_integrate_bvp, only : solve_bvp,solve_bvp_result,solve_bvp_complex_result
    use scifort_c_api_generated_bvp
    use scifort_c_api_generated_complex_bvp
    implicit none
    real(dp) :: mesh(5)=[0.0_dp,.25_dp,.5_dp,.75_dp,1.0_dp]
    real(dp) :: initial(1,5)=1.0_dp,parameter(1)=[.7_dp]
    complex(dp) :: zinitial(1,5)=(1.0_dp,0.0_dp),zparameter(1)=[(.2_dp,.9_dp)]
    real(c_double) :: initial_pairs(2,1,5),parameter_pairs(2,1),empty(0,0),zempty(2,0,0)
    type(solve_bvp_result) :: real_result
    type(solve_bvp_complex_result) :: complex_result
    integer(c_int) :: status,n,m,k,d,r,b,l,native_status,success,dense,niter,nfev,njev
    real(c_double) :: tolerance
    integer :: analytic,order,i
    type(c_ptr) :: handle
    real(c_double), allocatable :: x(:),y(:,:),yp(:,:),p(:),rms(:),boundary(:),queries(:),values(:,:)
    real(c_double), allocatable :: zy(:,:,:),zyp(:,:,:),zp(:,:),zboundary(:,:),zvalues(:,:,:)
    real(dp), allocatable :: native_values(:,:)
    complex(dp), allocatable :: znative_values(:,:)
    integer(c_int), allocatable :: codes(:)
    procedure(real_fun_jac), pointer :: rj
    procedure(real_bc_jac), pointer :: rbj
    procedure(complex_fun_jac), pointer :: zj
    procedure(complex_bc_jac), pointer :: zbj
    initial_pairs(1,:,:)=real(zinitial,dp)
    initial_pairs(2,:,:)=aimag(zinitial)
    parameter_pairs(1,:)=real(zparameter,dp)
    parameter_pairs(2,:)=aimag(zparameter)
    queries=[.1_dp,.3_dp,.8_dp]
    do analytic=0,1
        nullify(rj,rbj,zj,zbj)
        if (analytic==1) then
            rj=>real_fun_jac
            rbj=>real_bc_jac
            zj=>complex_fun_jac
            zbj=>complex_bc_jac
        end if
        call solve_bvp(real_fun,real_bc,mesh,initial,real_result,p=parameter, &
            fun_jac=rj,bc_jac=rbj,tol=1e-7_dp)
        if (.not. real_result%success) error stop 1
        handle=c_null_ptr
        call scifort_bvp_solve_f64( &
            m=5_c_int, &
            n=1_c_int, &
            v=5_c_int, &
            k=1_c_int, &
            sr=0_c_int, &
            sc=0_c_int, &
            fun=c_funloc(c_real_fun), &
            fun_context=c_null_ptr, &
            bc=c_funloc(c_real_bc), &
            bc_context=c_null_ptr, &
            fun_jac=c_funloc(c_real_fun_jac), &
            fun_jac_context=c_null_ptr, &
            bc_jac=c_funloc(c_real_bc_jac), &
            bc_jac_context=c_null_ptr, &
            x=mesh, &
            y=initial, &
            p=parameter, &
            s=empty, &
            has_p=1_c_int, &
            has_s=0_c_int, &
            has_fun_jac=int(analytic,c_int), &
            has_bc_jac=int(analytic,c_int), &
            has_bc_tol=0_c_int, &
            tol=1e-7_dp, &
            bc_tol=1e-7_dp, &
            max_nodes=1000_c_int, &
            handle=handle, &
            status=status)
        if (status/=0 .or. .not. c_associated(handle)) error stop 2
        call scifort_bvp_info_f64(handle,n,m,k,d,r,b,l,native_status,success,dense, &
            niter,nfev,njev,tolerance,status)
        if (status/=0 .or. native_status/=real_result%status .or. success/=1 .or. dense/=1) error stop 3
        if (niter/=real_result%niter .or. nfev/=real_result%nfev .or. njev/=real_result%njev) error stop 4
        if (tolerance/=real_result%tol .or. m/=size(real_result%x) .or. n/=1 .or. k/=1) error stop 5
        allocate(x(m),y(n,m),yp(n,d),p(k),rms(r),boundary(b),codes(l))
        call scifort_bvp_arrays_f64(m,n,d,k,r,b,handle,x,y,yp,p,rms,boundary,status)
        if (status/=0 .or. any(x/=real_result%x) .or. any(rms/=real_result%rms_residuals)) error stop 6
        if (any(y/=real_result%y)) error stop 7
        if (any(yp/=real_result%yp)) error stop 7
        if (any(p/=real_result%p)) error stop 7
        if (any(boundary/=real_result%bc_residuals)) error stop 7
        call scifort_bvp_message_f64(l,handle,codes,status)
        if (status/=0 .or. l/=len(real_result%message)) error stop 8
        do i=1,l
            if (codes(i)/=iachar(real_result%message(i:i))) error stop 9
        end do
        do order=0,4
            allocate(native_values(n,3))
            call real_result%sol%evaluate(queries,native_values, &
                status,nu=order)
            allocate(values(n,3))
            call scifort_bvp_dense_f64(3_c_int,n,handle,queries,values, &
                int(order,c_int),1_c_int,status)
            if (status/=0 .or. any(values/=native_values)) error stop 10
            deallocate(values,native_values)
        end do
        call scifort_bvp_destroy_f64(handle,status)
        if (status/=0 .or. c_associated(handle)) error stop 11
        deallocate(x,y,yp,p,rms,boundary,codes)
        call solve_bvp(complex_fun,complex_bc,mesh,zinitial,complex_result,p=zparameter, &
            fun_jac=zj,bc_jac=zbj,tol=1e-7_dp)
        if (.not. complex_result%success) error stop 1
        handle=c_null_ptr
        call scifort_complex_bvp_solve_f64( &
            m=5_c_int, &
            n=1_c_int, &
            v=5_c_int, &
            k=1_c_int, &
            sr=0_c_int, &
            sc=0_c_int, &
            fun=c_funloc(c_complex_fun), &
            fun_context=c_null_ptr, &
            bc=c_funloc(c_complex_bc), &
            bc_context=c_null_ptr, &
            fun_jac=c_funloc(c_complex_fun_jac), &
            fun_jac_context=c_null_ptr, &
            bc_jac=c_funloc(c_complex_bc_jac), &
            bc_jac_context=c_null_ptr, &
            x=mesh, &
            y=initial_pairs, &
            p=parameter_pairs, &
            s=zempty, &
            has_p=1_c_int, &
            has_s=0_c_int, &
            has_fun_jac=int(analytic,c_int), &
            has_bc_jac=int(analytic,c_int), &
            has_bc_tol=0_c_int, &
            tol=1e-7_dp, &
            bc_tol=1e-7_dp, &
            max_nodes=1000_c_int, &
            handle=handle, &
            status=status)
        if (status/=0 .or. .not. c_associated(handle)) error stop 2
        call scifort_complex_bvp_info_f64(handle,n,m,k,d,r,b,l,native_status,success,dense, &
            niter,nfev,njev,tolerance,status)
        if (status/=0 .or. native_status/=complex_result%status .or. success/=1 .or. dense/=1) error stop 3
        if (niter/=complex_result%niter .or. nfev/=complex_result%nfev .or. njev/=complex_result%njev) error stop 4
        if (tolerance/=complex_result%tol .or. m/=size(complex_result%x) .or. n/=1 .or. k/=1) error stop 5
        allocate(x(m),zy(2,n,m),zyp(2,n,d),zp(2,k),rms(r),zboundary(2,b),codes(l))
        call scifort_complex_bvp_arrays_f64(m,n,d,k,r,b,handle,x,zy,zyp,zp,rms,zboundary,status)
        if (status/=0 .or. any(x/=complex_result%x) .or. any(rms/=complex_result%rms_residuals)) error stop 6
        if (any(cmplx(zy(1,:,:),zy(2,:,:),kind=dp)/=complex_result%y)) error stop 7
        if (any(cmplx(zyp(1,:,:),zyp(2,:,:),kind=dp)/=complex_result%yp)) error stop 7
        if (any(cmplx(zp(1,:),zp(2,:),kind=dp)/=complex_result%p)) error stop 7
        if (any(cmplx(zboundary(1,:),zboundary(2,:),kind=dp)/=complex_result%bc_residuals)) error stop 7
        call scifort_complex_bvp_message_f64(l,handle,codes,status)
        if (status/=0 .or. l/=len(complex_result%message)) error stop 8
        do i=1,l
            if (codes(i)/=iachar(complex_result%message(i:i))) error stop 9
        end do
        do order=0,4
            allocate(znative_values(n,3))
            call complex_result%sol%evaluate(queries,znative_values, &
                status,nu=order)
            allocate(zvalues(2,n,3))
            call scifort_complex_bvp_dense_f64(3_c_int,n,handle,queries,zvalues, &
                int(order,c_int),1_c_int,status)
            if (status/=0 .or. any(cmplx(zvalues(1,:,:),zvalues(2,:,:),kind=dp)/=znative_values)) error stop 10
            deallocate(zvalues,znative_values)
        end do
        call scifort_complex_bvp_destroy_f64(handle,status)
        if (status/=0 .or. c_associated(handle)) error stop 11
        deallocate(x,zy,zyp,zp,rms,zboundary,codes)
    end do
    print *, 'BVP native/C exact agreement passed'
contains
    subroutine real_fun(x,y,p,f)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        real(dp), intent(in) :: x(:) !! shape (m); mesh coordinates
        real(dp), intent(in) :: y(:,:) !! shape (n,m); state columns
        real(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        real(dp), intent(out) :: f(:,:) !! shape (n,m); derivative columns
        f=p(1)*y
    end subroutine
    function c_real_fun( &
        n1_1, &
        x, &
        n2_1, &
        n2_2, &
        y, &
        n3_1, &
        p, &
        n4_1, &
        n4_2, &
        f, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: x(n1_1) !! mesh coordinates
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        integer(c_int), value, intent(in) :: n2_2 !! logical extent
        real(c_double), intent(in) :: y(n2_1,n2_2) !! state columns
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        integer(c_int), value, intent(in) :: n4_2 !! logical extent
        real(c_double), intent(out) :: f(n4_1,n4_2) !! derivative columns
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        call real_fun( &
            x, &
            y, &
            p, &
            f)
        code=0
    end function
    subroutine real_bc(ya,yb,p,residual)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        real(dp), intent(in) :: ya(:) !! shape (n); left state
        real(dp), intent(in) :: yb(:) !! shape (n); right state
        real(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        real(dp), intent(out) :: residual(:) !! shape (n+k); boundary equations
        residual=[ya(1)-1.0_dp,yb(1)-exp(1.0_dp)]
    end subroutine
    function c_real_bc( &
        n1_1, &
        ya, &
        n2_1, &
        yb, &
        n3_1, &
        p, &
        n4_1, &
        residual, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: ya(n1_1) !! left state
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        real(c_double), intent(in) :: yb(n2_1) !! right state
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        real(c_double), intent(out) :: residual(n4_1) !! boundary equations
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        call real_bc( &
            ya, &
            yb, &
            p, &
            residual)
        code=0
    end function
    subroutine real_fun_jac(x,y,p,df_dy,df_dp)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        real(dp), intent(in) :: x(:) !! shape (m); mesh coordinates
        real(dp), intent(in) :: y(:,:) !! shape (n,m); state columns
        real(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        real(dp), intent(out) :: df_dy(:,:,:) !! shape (n,n,m); state derivatives
        real(dp), intent(out) :: df_dp(:,:,:) !! shape (n,k,m); parameter derivatives
        df_dy=p(1)
        df_dp(:,1,:)=y
    end subroutine
    function c_real_fun_jac( &
        n1_1, &
        x, &
        n2_1, &
        n2_2, &
        y, &
        n3_1, &
        p, &
        n4_1, &
        n4_2, &
        n4_3, &
        df_dy, &
        n5_1, &
        n5_2, &
        n5_3, &
        df_dp, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: x(n1_1) !! mesh coordinates
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        integer(c_int), value, intent(in) :: n2_2 !! logical extent
        real(c_double), intent(in) :: y(n2_1,n2_2) !! state columns
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        integer(c_int), value, intent(in) :: n4_2 !! logical extent
        integer(c_int), value, intent(in) :: n4_3 !! logical extent
        real(c_double), intent(out) :: df_dy(n4_1,n4_2,n4_3) !! state derivatives
        integer(c_int), value, intent(in) :: n5_1 !! logical extent
        integer(c_int), value, intent(in) :: n5_2 !! logical extent
        integer(c_int), value, intent(in) :: n5_3 !! logical extent
        real(c_double), intent(out) :: df_dp(n5_1,n5_2,n5_3) !! parameter derivatives
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        call real_fun_jac( &
            x, &
            y, &
            p, &
            df_dy, &
            df_dp)
        code=0
    end function
    subroutine real_bc_jac(ya,yb,p,dya,dyb,dp_bc)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        real(dp), intent(in) :: ya(:) !! shape (n); left state
        real(dp), intent(in) :: yb(:) !! shape (n); right state
        real(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        real(dp), intent(out) :: dya(:,:) !! shape (n+k,n); left derivatives
        real(dp), intent(out) :: dyb(:,:) !! shape (n+k,n); right derivatives
        real(dp), intent(out) :: dp_bc(:,:) !! shape (n+k,k); parameter derivatives
        dya=0
        dyb=0
        dp_bc=0
        dya(1,1)=1
        dyb(2,1)=1
    end subroutine
    function c_real_bc_jac( &
        n1_1, &
        ya, &
        n2_1, &
        yb, &
        n3_1, &
        p, &
        n4_1, &
        n4_2, &
        dya, &
        n5_1, &
        n5_2, &
        dyb, &
        n6_1, &
        n6_2, &
        dp_bc, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: ya(n1_1) !! left state
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        real(c_double), intent(in) :: yb(n2_1) !! right state
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        integer(c_int), value, intent(in) :: n4_2 !! logical extent
        real(c_double), intent(out) :: dya(n4_1,n4_2) !! left derivatives
        integer(c_int), value, intent(in) :: n5_1 !! logical extent
        integer(c_int), value, intent(in) :: n5_2 !! logical extent
        real(c_double), intent(out) :: dyb(n5_1,n5_2) !! right derivatives
        integer(c_int), value, intent(in) :: n6_1 !! logical extent
        integer(c_int), value, intent(in) :: n6_2 !! logical extent
        real(c_double), intent(out) :: dp_bc(n6_1,n6_2) !! parameter derivatives
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        call real_bc_jac( &
            ya, &
            yb, &
            p, &
            dya, &
            dyb, &
            dp_bc)
        code=0
    end function
    subroutine complex_fun(x,y,p,f)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        real(dp), intent(in) :: x(:) !! shape (m); mesh coordinates
        complex(dp), intent(in) :: y(:,:) !! shape (n,m); state columns
        complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        complex(dp), intent(out) :: f(:,:) !! shape (n,m); derivative columns
        f=p(1)*y
    end subroutine
    function c_complex_fun( &
        n1_1, &
        x, &
        n2_1, &
        n2_2, &
        y, &
        n3_1, &
        p, &
        n4_1, &
        n4_2, &
        f, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: x(n1_1) !! mesh coordinates
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        integer(c_int), value, intent(in) :: n2_2 !! logical extent
        real(c_double), intent(in) :: y(2,n2_1,n2_2) !! state columns
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(2,n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        integer(c_int), value, intent(in) :: n4_2 !! logical extent
        real(c_double), intent(out) :: f(2,n4_1,n4_2) !! derivative columns
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        complex(dp) :: z_f(n4_1,n4_2)
        call complex_fun( &
            x, &
            cmplx(y(1,:,:),y(2,:,:),kind=dp), &
            cmplx(p(1,:),p(2,:),kind=dp), &
            z_f)
        f(1,:,:)=real(z_f,dp)
        f(2,:,:)=aimag(z_f)
        code=0
    end function
    subroutine complex_bc(ya,yb,p,residual)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        complex(dp), intent(in) :: ya(:) !! shape (n); left state
        complex(dp), intent(in) :: yb(:) !! shape (n); right state
        complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        complex(dp), intent(out) :: residual(:) !! shape (n+k); boundary equations
        residual=[ya(1)-1.0_dp,yb(1)-exp(cmplx(0.0_dp,1.0_dp,kind=dp))]
    end subroutine
    function c_complex_bc( &
        n1_1, &
        ya, &
        n2_1, &
        yb, &
        n3_1, &
        p, &
        n4_1, &
        residual, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: ya(2,n1_1) !! left state
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        real(c_double), intent(in) :: yb(2,n2_1) !! right state
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(2,n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        real(c_double), intent(out) :: residual(2,n4_1) !! boundary equations
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        complex(dp) :: z_residual(n4_1)
        call complex_bc( &
            cmplx(ya(1,:),ya(2,:),kind=dp), &
            cmplx(yb(1,:),yb(2,:),kind=dp), &
            cmplx(p(1,:),p(2,:),kind=dp), &
            z_residual)
        residual(1,:)=real(z_residual,dp)
        residual(2,:)=aimag(z_residual)
        code=0
    end function
    subroutine complex_fun_jac(x,y,p,df_dy,df_dp)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        real(dp), intent(in) :: x(:) !! shape (m); mesh coordinates
        complex(dp), intent(in) :: y(:,:) !! shape (n,m); state columns
        complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        complex(dp), intent(out) :: df_dy(:,:,:) !! shape (n,n,m); state derivatives
        complex(dp), intent(out) :: df_dp(:,:,:) !! shape (n,k,m); parameter derivatives
        df_dy=p(1)
        df_dp(:,1,:)=y
    end subroutine
    function c_complex_fun_jac( &
        n1_1, &
        x, &
        n2_1, &
        n2_2, &
        y, &
        n3_1, &
        p, &
        n4_1, &
        n4_2, &
        n4_3, &
        df_dy, &
        n5_1, &
        n5_2, &
        n5_3, &
        df_dp, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: x(n1_1) !! mesh coordinates
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        integer(c_int), value, intent(in) :: n2_2 !! logical extent
        real(c_double), intent(in) :: y(2,n2_1,n2_2) !! state columns
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(2,n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        integer(c_int), value, intent(in) :: n4_2 !! logical extent
        integer(c_int), value, intent(in) :: n4_3 !! logical extent
        real(c_double), intent(out) :: df_dy(2,n4_1,n4_2,n4_3) !! state derivatives
        integer(c_int), value, intent(in) :: n5_1 !! logical extent
        integer(c_int), value, intent(in) :: n5_2 !! logical extent
        integer(c_int), value, intent(in) :: n5_3 !! logical extent
        real(c_double), intent(out) :: df_dp(2,n5_1,n5_2,n5_3) !! parameter derivatives
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        complex(dp) :: z_df_dy(n4_1,n4_2,n4_3)
        complex(dp) :: z_df_dp(n5_1,n5_2,n5_3)
        call complex_fun_jac( &
            x, &
            cmplx(y(1,:,:),y(2,:,:),kind=dp), &
            cmplx(p(1,:),p(2,:),kind=dp), &
            z_df_dy, &
            z_df_dp)
        df_dy(1,:,:,:)=real(z_df_dy,dp)
        df_dy(2,:,:,:)=aimag(z_df_dy)
        df_dp(1,:,:,:)=real(z_df_dp,dp)
        df_dp(2,:,:,:)=aimag(z_df_dp)
        code=0
    end function
    subroutine complex_bc_jac(ya,yb,p,dya,dyb,dp_bc)
        !! n=size of endpoint/state rows=1; m=mesh length>=1; k=parameter count=1.
        complex(dp), intent(in) :: ya(:) !! shape (n); left state
        complex(dp), intent(in) :: yb(:) !! shape (n); right state
        complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
        complex(dp), intent(out) :: dya(:,:) !! shape (n+k,n); left derivatives
        complex(dp), intent(out) :: dyb(:,:) !! shape (n+k,n); right derivatives
        complex(dp), intent(out) :: dp_bc(:,:) !! shape (n+k,k); parameter derivatives
        dya=0
        dyb=0
        dp_bc=0
        dya(1,1)=1
        dyb(2,1)=1
    end subroutine
    function c_complex_bc_jac( &
        n1_1, &
        ya, &
        n2_1, &
        yb, &
        n3_1, &
        p, &
        n4_1, &
        n4_2, &
        dya, &
        n5_1, &
        n5_2, &
        dyb, &
        n6_1, &
        n6_2, &
        dp_bc, &
        context) result(code) bind(c)
        integer(c_int), value, intent(in) :: n1_1 !! logical extent
        real(c_double), intent(in) :: ya(2,n1_1) !! left state
        integer(c_int), value, intent(in) :: n2_1 !! logical extent
        real(c_double), intent(in) :: yb(2,n2_1) !! right state
        integer(c_int), value, intent(in) :: n3_1 !! logical extent
        real(c_double), intent(in) :: p(2,n3_1) !! unknown parameters
        integer(c_int), value, intent(in) :: n4_1 !! logical extent
        integer(c_int), value, intent(in) :: n4_2 !! logical extent
        real(c_double), intent(out) :: dya(2,n4_1,n4_2) !! left derivatives
        integer(c_int), value, intent(in) :: n5_1 !! logical extent
        integer(c_int), value, intent(in) :: n5_2 !! logical extent
        real(c_double), intent(out) :: dyb(2,n5_1,n5_2) !! right derivatives
        integer(c_int), value, intent(in) :: n6_1 !! logical extent
        integer(c_int), value, intent(in) :: n6_2 !! logical extent
        real(c_double), intent(out) :: dp_bc(2,n6_1,n6_2) !! parameter derivatives
        type(c_ptr), value, intent(in) :: context !! borrowed, unused
        integer(c_int) :: code
        complex(dp) :: z_dya(n4_1,n4_2)
        complex(dp) :: z_dyb(n5_1,n5_2)
        complex(dp) :: z_dp_bc(n6_1,n6_2)
        call complex_bc_jac( &
            cmplx(ya(1,:),ya(2,:),kind=dp), &
            cmplx(yb(1,:),yb(2,:),kind=dp), &
            cmplx(p(1,:),p(2,:),kind=dp), &
            z_dya, &
            z_dyb, &
            z_dp_bc)
        dya(1,:,:)=real(z_dya,dp)
        dya(2,:,:)=aimag(z_dya)
        dyb(1,:,:)=real(z_dyb,dp)
        dyb(2,:,:)=aimag(z_dyb)
        dp_bc(1,:,:)=real(z_dp_bc,dp)
        dp_bc(2,:,:)=aimag(z_dp_bc)
        code=0
    end function
end program
