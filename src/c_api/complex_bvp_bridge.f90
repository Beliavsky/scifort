! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_bvp_bridge
    use, intrinsic :: iso_c_binding, only : c_ptr,c_null_ptr,c_associated,c_loc,c_f_pointer
    use scifort_kinds, only : dp
    use scifort_integrate_bvp, only : solve_bvp,solve_bvp_complex_result
    implicit none
    private
    public :: complex_bvp_solve,complex_bvp_destroy,complex_bvp_info,complex_bvp_arrays,complex_bvp_message,complex_bvp_dense
    type :: solution_box
        type(solve_bvp_complex_result) :: solution
    end type
    abstract interface
        subroutine fun_interface(x,y,p,f)
            !! n=state dimension>=1; m=mesh size>=1; k=parameter count>=0.
            import dp
            implicit none
            real(dp), intent(in) :: x(:) !! shape (m); mesh coordinates
            complex(dp), intent(in) :: y(:,:) !! shape (n,m); state columns
            complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
            complex(dp), intent(out) :: f(:,:) !! shape (n,m); derivative columns
        end subroutine
        subroutine bc_interface(ya,yb,p,residual)
            !! n=state dimension>=1; m=mesh size>=1; k=parameter count>=0.
            import dp
            implicit none
            complex(dp), intent(in) :: ya(:) !! shape (n); left state
            complex(dp), intent(in) :: yb(:) !! shape (n); right state
            complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
            complex(dp), intent(out) :: residual(:) !! shape (n+k); boundary equations
        end subroutine
        subroutine fun_jac_interface(x,y,p,df_dy,df_dp)
            !! n=state dimension>=1; m=mesh size>=1; k=parameter count>=0.
            import dp
            implicit none
            real(dp), intent(in) :: x(:) !! shape (m); mesh coordinates
            complex(dp), intent(in) :: y(:,:) !! shape (n,m); state columns
            complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
            complex(dp), intent(out) :: df_dy(:,:,:) !! shape (n,n,m); state derivatives
            complex(dp), intent(out) :: df_dp(:,:,:) !! shape (n,k,m); parameter derivatives
        end subroutine
        subroutine bc_jac_interface(ya,yb,p,dya,dyb,dp_bc)
            !! n=state dimension>=1; m=mesh size>=1; k=parameter count>=0.
            import dp
            implicit none
            complex(dp), intent(in) :: ya(:) !! shape (n); left state
            complex(dp), intent(in) :: yb(:) !! shape (n); right state
            complex(dp), intent(in) :: p(:) !! shape (k); unknown parameters
            complex(dp), intent(out) :: dya(:,:) !! shape (n+k,n); left derivatives
            complex(dp), intent(out) :: dyb(:,:) !! shape (n+k,n); right derivatives
            complex(dp), intent(out) :: dp_bc(:,:) !! shape (n+k,k); parameter derivatives
        end subroutine
    end interface
contains
    recursive subroutine complex_bvp_solve(fun,bc,fun_jac,bc_jac,x,y,p,s, &
            has_p,has_s,has_fun_jac,has_bc_jac,has_bc_tol,tol,bc_tol,max_nodes,handle,status)
        !! Solve a native boundary-value problem and own its complete result.
        !! @dimension m = size(x,1)
        !! @require m >= 0
        !! @dimension n = size(y,1)
        !! @require n >= 0
        !! @dimension v = size(y,2)
        !! @require v >= 0
        !! @dimension k = size(p,1)
        !! @require k >= 0
        !! @dimension sr = size(s,1)
        !! @require sr >= 0
        !! @dimension sc = size(s,2)
        !! @require sc >= 0
        procedure(fun_interface) :: fun !! synchronous native fun callback
        procedure(bc_interface) :: bc !! synchronous native bc callback
        procedure(fun_jac_interface) :: fun_jac !! synchronous native fun_jac callback
        procedure(bc_jac_interface) :: bc_jac !! synchronous native bc_jac callback
        real(dp), intent(in) :: x(:) !! shape (m); initial mesh; native solver checks increasing order and m>=2
        complex(dp), intent(in) :: y(:,:) !! shape (n,v); initial guess; native requires v=m and n>=1
        complex(dp), intent(in) :: p(:) !! shape (k); initial parameter guess; ignored when absent
        complex(dp), intent(in) :: s(:,:) !! shape (sr,sc); singular term; native requires (n,n) when present
        integer, intent(in) :: has_p !! 1 include parameter guess; 0 absent
        integer, intent(in) :: has_s !! 1 include singular term; 0 absent
        integer, intent(in) :: has_fun_jac !! 1 use ODE Jacobian; 0 finite differences
        integer, intent(in) :: has_bc_jac !! 1 use boundary Jacobian; 0 finite differences
        integer, intent(in) :: has_bc_tol !! 1 include boundary tolerance; 0 native default
        integer, intent(in) :: max_nodes !! mesh budget; native default 1000
        real(dp), intent(in) :: tol !! positive RMS tolerance; native default 1e-3
        real(dp), intent(in) :: bc_tol !! positive boundary tolerance when present
        type(c_ptr), intent(out) :: handle !! newly owned solver result
        integer, intent(out) :: status !! 0 created; 2 invalid flag; 6 outer allocation failure
        type(solution_box), pointer :: box
        complex(dp), allocatable :: parameters(:),singular(:,:)
        real(dp), allocatable :: boundary_tolerance
        procedure(fun_jac_interface), pointer :: jacobian
        procedure(bc_jac_interface), pointer :: boundary_jacobian
        integer :: allocation_status
        handle=c_null_ptr
        status=2
        if (has_p<0 .or. has_p>1 .or. has_s<0 .or. has_s>1) return
        if (has_fun_jac<0 .or. has_fun_jac>1 .or. has_bc_jac<0 .or. has_bc_jac>1) return
        if (has_bc_tol<0 .or. has_bc_tol>1) return
        if (has_p==1) allocate(parameters,source=p)
        if (has_s==1) allocate(singular,source=s)
        if (has_bc_tol==1) allocate(boundary_tolerance,source=bc_tol)
        nullify(jacobian,boundary_jacobian)
        if (has_fun_jac==1) jacobian=>fun_jac
        if (has_bc_jac==1) boundary_jacobian=>bc_jac
        allocate(box,stat=allocation_status)
        status=6
        if (allocation_status/=0) return
        call solve_bvp(fun,bc,x,y,box%solution,p=parameters,s=singular,fun_jac=jacobian, &
            bc_jac=boundary_jacobian,tol=tol,max_nodes=max_nodes,bc_tol=boundary_tolerance)
        handle=c_loc(box)
        status=0
    end subroutine
    recursive subroutine complex_bvp_destroy(handle,status)
        !! Release an owned solver result; null is harmless.
        type(c_ptr), intent(inout) :: handle !! owner slot; null after release
        integer, intent(out) :: status !! 0 released or already null
        type(solution_box), pointer :: box
        if (c_associated(handle)) then
            call c_f_pointer(handle,box)
            deallocate(box)
            handle=c_null_ptr
        end if
        status=0
    end subroutine
    recursive subroutine complex_bvp_info(handle,n,m,k,d,r,b,l,native_status,success,dense,niter,nfev,njev,tol,status)
        !! Query native convergence diagnostics and exact output buffer lengths.
        type(c_ptr), intent(in) :: handle !! live solver result; null returns 5
        integer, intent(out) :: n !! state row count
        integer, intent(out) :: m !! final mesh length
        integer, intent(out) :: k !! fitted parameter count
        integer, intent(out) :: d !! stored derivative column count
        integer, intent(out) :: r !! RMS residual count
        integer, intent(out) :: b !! boundary residual count
        integer, intent(out) :: l !! ASCII message length
        integer, intent(out) :: native_status !! native numerical status
        integer, intent(out) :: success !! 1 converged; 0 unsuccessful
        integer, intent(out) :: dense !! 1 retained dense solution; 0 unavailable
        integer, intent(out) :: niter !! native iteration count
        integer, intent(out) :: nfev !! native RHS call count
        integer, intent(out) :: njev !! native Jacobian evaluation count
        real(dp), intent(out) :: tol !! effective native RMS tolerance
        integer, intent(out) :: status !! 0 success; 5 null result
        type(solution_box), pointer :: box
        n=0
        m=0
        k=0
        d=0
        r=0
        b=0
        l=0
        native_status=-1
        success=0
        dense=0
        niter=0
        nfev=0
        njev=0
        tol=0
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call sizes(box,n,m,k,d,r,b,l)
        native_status=box%solution%status
        success=merge(1,0,box%solution%success)
        dense=merge(1,0,d>0)
        niter=box%solution%niter
        nfev=box%solution%nfev
        njev=box%solution%njev
        tol=box%solution%tol
        status=0
    end subroutine
    recursive subroutine complex_bvp_arrays(handle,x,y,yp,p,rms,boundary,status)
        !! Copy the exact result buffers reported by info; empty fields are allowed.
        !! @dimension m = size(y,2)
        !! @require m >= 0
        !! @dimension n = size(yp,1)
        !! @require n >= 0
        !! @dimension d = size(yp,2)
        !! @require d >= 0
        !! @dimension k = size(p,1)
        !! @require k >= 0
        !! @dimension r = size(rms,1)
        !! @require r >= 0
        !! @dimension b = size(boundary,1)
        !! @require b >= 0
        type(c_ptr), intent(in) :: handle !! live solver result; null returns 5
        real(dp), intent(out) :: x(:) !! shape (m); copied native x
        complex(dp), intent(out) :: y(:,:) !! shape (n,m); copied native y
        complex(dp), intent(out) :: yp(:,:) !! shape (n,d); copied native yp
        complex(dp), intent(out) :: p(:) !! shape (k); copied native p
        real(dp), intent(out) :: rms(:) !! shape (r); copied native rms_residuals
        complex(dp), intent(out) :: boundary(:) !! shape (b); copied native bc_residuals
        integer, intent(out) :: status !! 0 success; 1 length mismatch; 5 null result
        type(solution_box), pointer :: box
        integer :: n,m,k,d,r,b,l
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        call sizes(box,n,m,k,d,r,b,l)
        status=1
        if (size(x)/=m .or. any(shape(y)/=[n,m]) .or. any(shape(yp)/=[n,d])) return
        if (size(p)/=k .or. size(rms)/=r .or. size(boundary)/=b) return
        if (allocated(box%solution%x)) x=box%solution%x
        if (allocated(box%solution%y)) y=box%solution%y
        if (allocated(box%solution%yp)) yp=box%solution%yp
        if (allocated(box%solution%p)) p=box%solution%p
        if (allocated(box%solution%rms_residuals)) rms=box%solution%rms_residuals
        if (allocated(box%solution%bc_residuals)) boundary=box%solution%bc_residuals
        status=0
    end subroutine
    recursive subroutine complex_bvp_message(handle,codes,status)
        !! Copy a native message as portable integer ASCII codes.
        !! @dimension l = size(codes,1)
        !! @require l >= 0
        type(c_ptr), intent(in) :: handle !! live solver result; null returns 5
        integer, intent(out) :: codes(:) !! shape (l); exact message length from info
        integer, intent(out) :: status !! 0 success; 1 length mismatch; 5 null result
        type(solution_box), pointer :: box
        integer :: i,length
        status=5
        if (.not. c_associated(handle)) return
        call c_f_pointer(handle,box)
        length=0
        if (allocated(box%solution%message)) length=len(box%solution%message)
        status=1
        if (size(codes)/=length) return
        do i=1,length
            codes(i)=iachar(box%solution%message(i:i))
        end do
        status=0
    end subroutine
    recursive subroutine complex_bvp_dense(handle,x,values,nu,extrapolate,status)
        !! Evaluate retained native solution cubics or their derivatives.
        !! @dimension q = size(x,1)
        !! @require q >= 0
        !! @dimension n = size(values,1)
        !! @require n >= 0
        type(c_ptr), intent(in) :: handle !! live solver result; null returns 5
        real(dp), intent(in) :: x(:) !! shape (q); query coordinates, including empty
        complex(dp), intent(out) :: values(:,:) !! shape (n,q); native state or derivatives
        integer, intent(in) :: nu !! nonnegative derivative order; >3 gives zero
        integer, intent(in) :: extrapolate !! 1 extend endpoint cubics; 0 stay inside mesh
        integer, intent(out) :: status !! 0 success; -1 native invalid query; 2 invalid flag; 5 null result
        type(solution_box), pointer :: box
        status=5
        if (.not. c_associated(handle)) return
        status=2
        if (extrapolate<0 .or. extrapolate>1) return
        call c_f_pointer(handle,box)
        call box%solution%sol%evaluate(x,values,status,nu,extrapolate==1)
    end subroutine
    recursive subroutine sizes(box,n,m,k,d,r,b,l)
        !! Return independent lengths, including unallocated native result fields.
        type(solution_box), intent(in) :: box !! owned native result
        integer, intent(out) :: n !! state row count
        integer, intent(out) :: m !! final mesh length
        integer, intent(out) :: k !! fitted parameter count
        integer, intent(out) :: d !! stored derivative column count
        integer, intent(out) :: r !! RMS residual count
        integer, intent(out) :: b !! boundary residual count
        integer, intent(out) :: l !! ASCII message length
        n=0
        m=0
        k=0
        d=0
        r=0
        b=0
        l=0
        if (allocated(box%solution%y)) n=size(box%solution%y,1)
        if (allocated(box%solution%x)) m=size(box%solution%x)
        if (allocated(box%solution%p)) k=size(box%solution%p)
        if (allocated(box%solution%yp)) d=size(box%solution%yp,2)
        if (allocated(box%solution%rms_residuals)) r=size(box%solution%rms_residuals)
        if (allocated(box%solution%bc_residuals)) b=size(box%solution%bc_residuals)
        if (allocated(box%solution%message)) l=len(box%solution%message)
    end subroutine
end module
