! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
!
! Dependency-free FITPACK TCK compatibility layer: spline representation,
! Interpolation, native scalar/parametric smoothing, fixed-knot LSQ and calculus.
module scifort_interpolate_fitpack_compat
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    use scifort_interpolate_curfit_core, only : fitpack_smooth_curve,fitpack_smooth_parametric, &
        fitpack_work_type,fitpack_periodic_curve,fitpack_periodic_parametric
    use scifort_interpolate_periodic_lsq, only: periodic_lsq
    use scifort_interpolate_generate_knots, only: generate_knots,knot_generator_type
    use scifort_interpolate_fixed_smoothing, only: fixed_knots_valid,fixed_smoothing
    use scifort_interpolate_bspline, only : bspline_interpolator_type, bspline, &
        interpolated_univariate_spline, lsq_univariate_spline,make_interp_spline, &
        bspline_status_success,bspline_array_interpolator_type
    implicit none
    private

    integer, parameter, public :: fitpack_tck_success = 0
    integer, parameter, public :: fitpack_tck_invalid_input = 1
    integer, parameter, public :: fitpack_tck_unsupported_smoothing = 2
    integer, parameter, public :: fitpack_tck_singular = 3
    integer, parameter, public :: fitpack_tck_out_of_bounds = 4

    type, public :: fitpack_tck_type
        ! FITPACK/SciPy-style (t,c,k), where splrep pads c to the length of t.
        real(dp), allocatable :: t(:)
        real(dp), allocatable :: c(:)
        integer :: k = -1
    contains
        procedure :: valid => tck_valid
        procedure :: ncoeff => tck_ncoeff
    end type

    ! A parametric FITPACK tuple keeps the independent parameter values and a
    ! shared knot vector for the coordinate channels.  Unlike splrep, SciPy's
    ! splprep stores *unpadded* coefficients for each coordinate.
    type, public :: fitpack_parametric_tck_type
        real(dp), allocatable :: t(:)
        real(dp), allocatable :: c(:,:)  ! (number_of_B_spline_coefficients, coordinates)
        real(dp), allocatable :: u(:)    ! input parameter, estimated if absent
        integer :: k = -1
    contains
        procedure :: valid => parametric_tck_valid
        procedure :: channels => parametric_tck_channels
    end type fitpack_parametric_tck_type

    type, public :: fitpack_continuation_type
        private
        logical :: ready=.false.,scalar=.false.,periodic=.false.
        integer :: k=-1
        real(dp) :: bounds(2)=0.0_dp
        real(dp), allocatable :: u(:),x(:,:),w(:)
        type(fitpack_work_type) :: work
    contains
        procedure :: valid => continuation_valid
        procedure :: reset => continuation_reset
    end type fitpack_continuation_type

    public :: splrep, splprep, splev, splint, splder, splantider, spalde
    public :: make_splrep,make_splprep
    interface splev
        module procedure splev_scalar, splev_array
        module procedure splev_parametric_scalar, splev_parametric_array
    end interface

contains

    recursive logical function continuation_valid(self) result(ok)
        class(fitpack_continuation_type), intent(in) :: self !! Caller-owned fitting history.
        ok=self%ready .and. self%work%valid()
    end function continuation_valid

    recursive subroutine continuation_reset(self)
        class(fitpack_continuation_type), intent(inout) :: self !! State to release and invalidate.
        type(fitpack_work_type) :: empty
        self%ready=.false.
        self%work=empty
        if (allocated(self%u)) deallocate(self%u)
        if (allocated(self%x)) deallocate(self%x)
        if (allocated(self%w)) deallocate(self%w)
        self%k=-1
    end subroutine continuation_reset

    recursive logical function continuation_matches(state,u,x,w,k,bounds,periodic,scalar) result(ok)
        !! n = size(u) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5.
        !! active = n-1 for periodic fits, otherwise n; r = size(x,1) >= active.
        !! nw = size(w) >= active when present; bounds contain two finite endpoints.
        type(fitpack_continuation_type), intent(in) :: state !! Previously committed successful fit.
        real(dp), intent(in) :: u(:) !! shape (n); increasing physical parameter sites
        real(dp), intent(in) :: x(:,:) !! shape (r,d); first active sample rows are used
        real(dp), intent(in), optional :: w(:) !! shape (nw); positive residual weights, default one
        integer, intent(in) :: k !! Requested degree.
        real(dp), intent(in) :: bounds(2) !! Requested physical domain.
        logical, intent(in) :: periodic !! Requested periodic constraint mode.
        logical, intent(in) :: scalar !! Whether the scalar tuple API is being used.
        integer :: active
        ok=.false.
        if (.not.state%valid()) return
        if (state%k/=k .or. (state%periodic.neqv.periodic)) return
        if (state%scalar.neqv.scalar) return
        if (any(state%bounds/=bounds)) return
        if (size(state%u)/=size(u) .or. size(state%x,2)/=size(x,2)) return
        if (any(state%u/=u)) return
        active=size(u)
        if (periodic) active=active-1
        if (any(state%x/=x(:active,:))) return
        if (present(w)) then
            if (any(state%w/=w(:active))) return
        else
            if (any(state%w/=1.0_dp)) return
        end if
        ok=.true.
    end function continuation_matches

    recursive subroutine commit_continuation(state,u,x,w,k,bounds,periodic,scalar,work)
        !! n = size(u) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5.
        !! active = n-1 for periodic fits, otherwise n; r = size(x,1) >= active.
        !! nw = size(w) >= active when present; bounds contain two finite endpoints.
        type(fitpack_continuation_type), intent(inout) :: state !! State committed only after success.
        real(dp), intent(in) :: u(:) !! shape (n); increasing physical parameter sites
        real(dp), intent(in) :: x(:,:) !! shape (r,d); first active sample rows are used
        real(dp), intent(in), optional :: w(:) !! shape (nw); positive residual weights, default one
        integer, intent(in) :: k !! Degree of the successful fit.
        real(dp), intent(in) :: bounds(2) !! Physical support bounds.
        logical, intent(in) :: periodic !! Periodic fitting mode.
        logical, intent(in) :: scalar !! Whether the scalar tuple API was used.
        type(fitpack_work_type), intent(in) :: work !! Validated normalized numerical history.
        integer :: active
        active=size(u)
        if (periodic) active=active-1
        state%u=u
        state%x=x(:active,:)
        state%w=spread(1.0_dp,1,active)
        if (present(w)) state%w=w(:active)
        state%k=k
        state%bounds=bounds
        state%scalar=scalar
        state%periodic=periodic
        state%work=work
        state%ready=.true.
    end subroutine commit_continuation

    recursive function make_splprep(x,w,u,ub,ue,k,s,t,nest,status,parameters,bc_type) result(fit)
        !! n = size(x,1) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5 (default 3).
        !! Coordinates and increasing optional u are finite; weights are positive and finite.
        !! nt = size(t); when supplied, full knots satisfy the native fixed-knot conditions.
        !! Nonperiodic 2*(k+1) <= nt <= n+k+1; periodic nt <= n+2*k.
        !! At s=0, weights, knots and nest must be absent; periodic curves must close.
        real(dp), intent(in) :: x(:,:) !! shape (n,d); finite observation coordinates
        real(dp), intent(in), optional :: w(:) !! shape (n); positive residual weights, default one
        real(dp), intent(in), optional :: u(:) !! shape (n); increasing parameter sites, default normalized chords
        real(dp), intent(in), optional :: ub !! Left enclosing bound, default first parameter.
        real(dp), intent(in), optional :: ue !! Right enclosing bound, default last parameter.
        integer, intent(in), optional :: k !! Degree one through five, default three.
        real(dp), intent(in), optional :: s !! Nonnegative total residual target, default zero.
        real(dp), intent(in), optional :: t(:) !! shape (nt); optional full spline knots for positive s
        integer, intent(in), optional :: nest !! Knot-count target; positive s only; excludes t.
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 unsupported, 3 numerical.
        real(dp), allocatable, intent(out), optional :: parameters(:) !! shape (n) on success; allocated selected parameter sites
        character(*), intent(in), optional :: bc_type !! 'not-a-knot' default or 'periodic'.
        type(bspline_array_interpolator_type) :: fit
        real(dp), allocatable :: param(:),delta(:),knots(:),coeff(:,:)
        real(dp) :: target,bounds(2),scale,length,span
        integer :: degree,m,ndim,code,local_code,j,nt
        logical :: periodic
        code=fitpack_tck_invalid_input
        m=size(x,1)
        ndim=size(x,2)
        degree=3
        if (present(k)) degree=k
        if (degree<1 .or. degree>5) goto 900
        if (m<=degree .or. ndim<1) goto 900
        if (.not.all(ieee_is_finite(x))) goto 900
        periodic=.false.
        if (present(bc_type)) then
            periodic=trim(bc_type)=='periodic'
            if (.not.periodic .and. trim(bc_type)/='not-a-knot') goto 900
        end if
        target=0.0_dp
        if (present(s)) target=s
        if (.not.ieee_is_finite(target)) goto 900
        if (target<0.0_dp) goto 900
        if (target==0.0_dp) then
            if (present(w) .or. present(t) .or. present(nest)) goto 900
        end if
        if (present(w)) then
            if (size(w)/=m) goto 900
            if (.not.all(ieee_is_finite(w))) goto 900
            if (any(w<=0.0_dp)) goto 900
        end if
        if (periodic) then
            if (.not.all(closed_endpoint(x(1,:),x(m,:)))) goto 900
        end if
        allocate(param(m),delta(ndim),stat=local_code)
        if (local_code/=0) then
            code=fitpack_tck_singular
            goto 900
        end if
        if (present(u)) then
            if (size(u)/=m) goto 900
            if (.not.all(ieee_is_finite(u))) goto 900
            param=u
        else
            scale=maxval(abs(x))
            if (scale==0.0_dp) goto 900
            param(1)=0.0_dp
            do j=2,m
                delta=chord_difference(x(j,:),x(j-1,:),scale)
                length=maxval(abs(delta))
                if (length==0.0_dp) then
                    if (any(x(j,:)/=x(j-1,:))) code=fitpack_tck_singular
                    goto 900
                end if
                param(j)=param(j-1)+length*sqrt(sum((delta/length)**2))
            end do
            param=param/param(m)
        end if
        if (any(param(2:)<=param(:m-1))) goto 900
        bounds=[param(1),param(m)]
        if (present(ub)) bounds(1)=ub
        if (present(ue)) bounds(2)=ue
        if (.not.all(ieee_is_finite(bounds))) goto 900
        if (bounds(1)>param(1) .or. bounds(2)<param(m)) goto 900
        if (periodic) then
            if (any(bounds/=[param(1),param(m)])) goto 900
            if (present(t)) then
                if (present(nest)) goto 900
                if (.not.fixed_knots_valid(t,degree,m,bounds,.true.)) goto 900
            end if
        end if
        if (target==0.0_dp) then
            if (any(bounds/=[param(1),param(m)])) goto 900
            ! Keep the existing interpolator's midpoint and elimination arithmetic in range.
            code=fitpack_tck_singular
            if (maxval(abs(param))>huge(1.0_dp)/4.0_dp) goto 900
            span=param(m)-param(1)
            if (span<tiny(1.0_dp)) goto 900
            if (minval(param(2:)-param(:m-1))<tiny(1.0_dp)) goto 900
            if (minval((param(2:)-param(:m-1))/span) < &
                tiny(1.0_dp)**(1.0_dp/real(4*(degree+1),dp))) goto 900
            if (maxval(abs(x))>huge(1.0_dp)/(4.0_dp*real(m,dp)*real(degree+1,dp))) goto 900
            if (periodic) then
                call periodic_interpolation(param,x,degree,knots,coeff,code)
                if (code/=0) goto 900
                fit=bspline(knots,coeff,degree,status=local_code,periodic=degree>1)
            else
                fit=make_interp_spline(param,x,k=degree,status=local_code)
            end if
            code=fitpack_tck_success
            if (local_code/=0) code=fitpack_tck_singular
        else
            if (periodic) then
                if (present(nest)) then
                    if (nest<2*(degree+1) .or. nest>m+2*degree) goto 900
                end if
                if (present(t)) then
                    call supplied_fit(param,x,w,degree,target,t,bounds,.true.,knots,coeff,code)
                else
                    call automatic_fit(param,x,w,degree,target,bounds,.true.,nest, &
                        knots,coeff,code)
                end if
                if (code/=0) goto 900
                fit=bspline(knots,coeff,degree,status=local_code)
                if (local_code/=0) code=fitpack_tck_singular
                if (code==0 .and. present(parameters)) call move_alloc(param,parameters)
                goto 900
            end if
            if (present(t) .and. present(nest)) goto 900
            if (present(nest)) then
                if (nest<2*(degree+1) .or. nest>m+degree+1) goto 900
            end if
            if (present(t)) then
                nt=size(t)
                if (nt<2*(degree+1) .or. nt>m+degree+1) goto 900
                if (.not.all(ieee_is_finite(t))) goto 900
                if (.not.fixed_knots_valid(t,degree,m,bounds,.false.)) goto 900
            end if
            if (present(t)) then
                call supplied_fit(param,x,w,degree,target,t,bounds,.false.,knots,coeff,code)
            else
                call automatic_fit(param,x,w,degree,target,bounds,.false.,nest,knots,coeff,code)
            end if
            if (code/=0) goto 900
            fit=bspline(knots,coeff,degree,status=local_code)
            if (local_code/=0) code=fitpack_tck_singular
        end if
        if (code==0 .and. present(parameters)) call move_alloc(param,parameters)
900     if (present(status)) status=code
    end function make_splprep

    recursive function make_splrep(x,y,w,xb,xe,k,s,t,nest,status,bc_type) result(fit)
        !! n = size(x) >= k+1; 1 <= k <= 5 (default 3); x is finite and strictly increasing.
        !! Weights are finite and positive; periodic endpoint ordinates must agree.
        !! nt = size(t); supplied full knots obey native fixed-knot conditions.
        !! Nonperiodic 2*(k+1) <= nt <= n+k+1; periodic nt <= n+2*k.
        !! At s=0, weights, knots and nest must be absent.
        real(dp), intent(in) :: x(:) !! shape (n); finite increasing sample abscissae
        real(dp), intent(in) :: y(:) !! shape (n); finite observations
        real(dp), intent(in), optional :: w(:) !! shape (n); positive residual weights, default one
        real(dp), intent(in), optional :: xb !! Left enclosing bound, default x(1).
        real(dp), intent(in), optional :: xe !! Right enclosing bound, default x(m).
        integer, intent(in), optional :: k !! Degree one through five, default three.
        real(dp), intent(in), optional :: s !! Nonnegative squared-residual target, default zero.
        real(dp), intent(in), optional :: t(:) !! shape (nt); optional full spline knots for positive s
        integer, intent(in), optional :: nest !! Knot-count target; positive s only; excludes t.
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 unsupported, 3 numerical
        character(*), intent(in), optional :: bc_type !! 'not-a-knot' default or 'periodic'.
        type(bspline_interpolator_type) :: fit
        real(dp), allocatable :: knots(:),coeff(:),periodic_coeff(:,:)
        real(dp) :: target,bounds(2)
        integer :: degree,code,local_code,m,nt
        logical :: periodic
        code=fitpack_tck_invalid_input
        m=size(x)
        degree=3
        if (present(k)) degree=k
        if (degree<1 .or. degree>5) goto 900
        if (m<=degree .or. size(y)/=m) goto 900
        if (.not.all(ieee_is_finite(x))) goto 900
        if (.not.all(ieee_is_finite(y))) goto 900
        if (any(x(2:)<=x(:m-1))) goto 900
        periodic=.false.
        if (present(bc_type)) then
            periodic=trim(bc_type)=='periodic'
            if (.not.periodic .and. trim(bc_type)/='not-a-knot') goto 900
        end if
        if (periodic) then
            if (.not.closed_endpoint(y(1),y(m))) goto 900
        end if
        target=0.0_dp
        if (present(s)) target=s
        if (.not.ieee_is_finite(target)) goto 900
        if (target<0.0_dp) goto 900
        bounds=[x(1),x(m)]
        if (present(xb)) bounds(1)=xb
        if (present(xe)) bounds(2)=xe
        if (.not.all(ieee_is_finite(bounds))) goto 900
        if (bounds(1)>x(1) .or. bounds(2)<x(m)) goto 900
        if (periodic) then
            if (any(bounds/=[x(1),x(m)])) goto 900
            if (present(t)) then
                if (present(nest)) goto 900
                if (.not.fixed_knots_valid(t,degree,m,bounds,.true.)) goto 900
            end if
        end if
        if (target==0.0_dp) then
            if (present(w) .or. present(t) .or. present(nest)) goto 900
            if (any(bounds/=[x(1),x(m)])) goto 900
            if (periodic) then
                call periodic_interpolation(x,reshape(y,[m,1]),degree,knots,periodic_coeff,code)
                if (code/=0) goto 900
                fit=bspline(knots,periodic_coeff(:,1),degree,status=local_code,periodic=degree>1)
            else
                fit=make_interp_spline(x,y,k=degree,status=local_code)
            end if
            code=fitpack_tck_success
            if (local_code/=0) code=fitpack_tck_singular
            goto 900
        end if
        if (present(w)) then
            if (size(w)/=m) goto 900
            if (.not.all(ieee_is_finite(w))) goto 900
            if (any(w<=0.0_dp)) goto 900
        end if
        if (periodic) then
            if (present(nest)) then
                if (nest<2*(degree+1) .or. nest>m+2*degree) goto 900
            end if
            if (present(t)) then
                call supplied_fit(x,reshape(y,[m,1]),w,degree,target,t,bounds,.true., &
                    knots,periodic_coeff,code,scalar=.true.)
                if (code==0) coeff=periodic_coeff(:,1)
            else
                call automatic_fit(x,reshape(y,[m,1]),w,degree,target,bounds,.true.,nest, &
                    knots,periodic_coeff,code,scalar=.true.)
                if (code==0) coeff=periodic_coeff(:,1)
            end if
            if (code/=0) goto 900
            fit=bspline(knots,coeff,degree,status=local_code)
            if (local_code/=0) code=fitpack_tck_singular
            goto 900
        end if
        if (present(t) .and. present(nest)) goto 900
        if (present(nest)) then
            if (nest<2*(degree+1) .or. nest>m+degree+1) goto 900
        end if
        if (present(t)) then
            nt=size(t)
            if (nt<2*(degree+1) .or. nt>m+degree+1) goto 900
            if (.not.all(ieee_is_finite(t))) goto 900
            if (.not.fixed_knots_valid(t,degree,m,bounds,.false.)) goto 900
        end if
        if (present(t)) then
            call supplied_fit(x,reshape(y,[m,1]),w,degree,target,t,bounds,.false., &
                knots,periodic_coeff,code,scalar=.true.)
            if (code==0) coeff=periodic_coeff(:,1)
        else
            call automatic_fit(x,reshape(y,[m,1]),w,degree,target,bounds,.false.,nest, &
                knots,periodic_coeff,code,scalar=.true.)
            if (code==0) coeff=periodic_coeff(:,1)
        end if
        if (code/=0) goto 900
        fit=bspline(knots,coeff,degree,status=local_code)
        if (local_code/=0) code=fitpack_tck_singular
900     if (present(status)) status=code
    end function make_splrep

    recursive subroutine automatic_fit(u,x,w,k,s,bounds,periodic,nest,knots,coeff,code,scalar)
        !! n = size(u) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5.
        !! Sites are finite and strictly increasing; coordinates are finite; periodic data are closed.
        !! nt is the selected full-knot count; p=nt-k-1 except in the scalar large-input fallback.
        !! In scalar mode private callers supply d=1; for n>10000 the fallback pads p to nt.
        real(dp), intent(in) :: u(:) !! shape (n); increasing physical parameter sites
        real(dp), intent(in) :: x(:,:) !! shape (n,d); observation coordinates by channel
        real(dp), intent(in), optional :: w(:) !! shape (n); positive residual weights, default one
        integer, intent(in) :: k !! Degree, one through five.
        real(dp), intent(in) :: s !! Positive shared squared-residual bound.
        real(dp), intent(in) :: bounds(2) !! Physical enclosing interval endpoints.
        logical, intent(in) :: periodic !! Match endpoint derivatives through order k-1.
        integer, intent(in), optional :: nest !! Soft modern count; legacy capacity for large inputs.
        real(dp), allocatable, intent(out) :: knots(:) !! shape (nt) on success; allocated full physical knots
        real(dp), allocatable, intent(out) :: coeff(:,:) !! shape (p,d) on success; spline coefficients
        integer, intent(out) :: code !! Zero success; one invalid; three range/size/infeasible.
        logical, intent(in), optional :: scalar !! Select scalar smoothing arithmetic, default false.
        type(knot_generator_type) :: gen
        real(dp), allocatable :: candidate(:),selected(:),c(:)
        real(dp) :: selected_bounds(2)
        logical :: done,is_scalar
        character(10) :: boundary
        is_scalar=.false.
        if (present(scalar)) is_scalar=scalar
        ! Retain the established banded large-input contract beyond generator limits.
        if (size(u)>10000 .or. size(x,2)>256) then
            if (periodic) then
                if (is_scalar) then
                    call fitpack_periodic_curve(u,x(:,1),w,k,s,knots,c,code,knot_capacity=nest)
                else
                    call fitpack_periodic_parametric(u,x,w,k,s,knots,coeff,code,knot_capacity=nest)
                end if
            else
                if (is_scalar) then
                    call fitpack_smooth_curve(u,x(:,1),w,k,s,bounds,knots,c,code, &
                        knot_capacity=nest,shift_origin=.true.)
                else
                    call fitpack_smooth_parametric(u,x,w,k,s,bounds,knots,coeff,code, &
                        knot_capacity=nest)
                end if
            end if
            if (code==0 .and. is_scalar) coeff=reshape(c,[size(c),1])
            return
        end if
        boundary='not-a-knot'
        if (periodic) boundary='periodic'
        gen=generate_knots(u,x,w=w,xb=bounds(1),xe=bounds(2),k=k,s=s,nest=nest, &
            bc_type=boundary,status=code)
        if (code/=0) return
        do
            call gen%next(candidate,done,code)
            if (code/=0) return
            if (done) exit
            call move_alloc(candidate,selected)
        end do
        code=3
        if (.not.allocated(selected)) return
        ! Interpolation-limit knots use the actual sites, including for enclosing bounds.
        selected_bounds=[selected(k+1),selected(size(selected)-k)]
        call supplied_fit(u,x,w,k,s,selected,selected_bounds,periodic,knots,coeff,code,scalar)
    end subroutine automatic_fit

    recursive subroutine supplied_fit(u,x,w,k,s,t,bounds,periodic,knots,coeff,code,scalar)
        !! n = size(u) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5.
        !! Sites are finite and strictly increasing; coordinates are finite; periodic data are closed.
        !! nt is the selected full-knot count; coefficients have nt-k-1 rows on success.
        !! Private callers supply d=1 when selecting scalar kernel arithmetic.
        !! nt = size(t) >= 2*(k+1); supplied knots satisfy native fixed-knot constraints.
        real(dp), intent(in) :: u(:) !! shape (n); increasing physical parameter sites
        real(dp), intent(in) :: x(:,:) !! shape (n,d); observation coordinates by channel
        real(dp), intent(in), optional :: w(:) !! shape (n); positive residual weights, default one
        integer, intent(in) :: k !! Degree, one through five.
        real(dp), intent(in) :: s !! Positive shared squared-residual bound.
        real(dp), intent(in) :: t(:) !! shape (nt); validated full supplied knots
        real(dp), intent(in) :: bounds(2) !! Physical base interval endpoints.
        logical, intent(in) :: periodic !! Match endpoint derivatives through order k-1.
        real(dp), allocatable, intent(out) :: knots(:) !! shape (nt) on success; allocated full physical knots
        real(dp), allocatable, intent(out) :: coeff(:,:) !! shape (nt-k-1,d) on success; allocated unpadded coefficients
        integer, intent(out) :: code !! Zero success; three numerical failure.
        logical, intent(in), optional :: scalar !! Select the scalar kernel, default false.
        real(dp), allocatable :: c(:)
        logical :: classic,is_scalar
        integer :: nt
        nt=size(t)
        is_scalar=.false.
        if (present(scalar)) is_scalar=scalar
        if (periodic) then
            classic=periodic_knots_valid(t,k,size(u),bounds)
        else
            classic=all(t(:k+1)==bounds(1)) .and. all(t(nt-k:)==bounds(2))
        end if
        classic=classic .and. all(t(k+2:nt-k)>t(k+1:nt-k-1))
        code=3
        if (classic) then
            if (periodic) then
                if (is_scalar) then
                    call fitpack_periodic_curve(u,x(:,1),w,k,s,knots,c,code,full_knots=t)
                else
                    call fitpack_periodic_parametric(u,x,w,k,s,knots,coeff,code,full_knots=t)
                end if
            else
                if (is_scalar) then
                    call fitpack_smooth_curve(u,x(:,1),w,k,s,bounds,knots,c,code, &
                        full_knots=t,shift_origin=.true.)
                else
                    call fitpack_smooth_parametric(u,x,w,k,s,bounds,knots,coeff,code,full_knots=t)
                end if
            end if
            if (code==0 .and. is_scalar) coeff=reshape(c(:nt-k-1),[nt-k-1,1])
        end if
        if (code==0) return
        call fixed_smoothing(u,x,w,k,s,t,bounds,periodic,coeff,code)
        if (code==0) knots=t
    end subroutine supplied_fit

    recursive logical function periodic_knots_valid(t,k,m,bounds) result(ok)
        !! nt = size(t); 1 <= k <= 5; m >= k+1 includes the closing site.
        !! A valid vector has 2*(k+1) <= nt <= m+2*k and strictly increasing finite knots.
        real(dp), intent(in) :: t(:) !! shape (nt); full periodic knots, with base endpoints at bounds
        integer, intent(in) :: k !! Degree one through five.
        integer, intent(in) :: m !! Sample count including the closing endpoint.
        real(dp), intent(in) :: bounds(2) !! First and final parameter sites.
        real(dp), allocatable :: normalized(:)
        real(dp) :: span
        integer :: n,independent,info
        ok=.false.
        n=size(t)
        if (n<2*(k+1) .or. n>m+2*k) return
        if (.not.all(ieee_is_finite(t))) return
        if (any(t(2:)<=t(:n-1))) return
        if (t(k+1)/=bounds(1) .or. t(n-k)/=bounds(2)) return
        if (maxval(abs(t))>huge(1.0_dp)/real(4*(k+1),dp)) return
        span=bounds(2)-bounds(1)
        if (span<tiny(1.0_dp)) return
        allocate(normalized(n),stat=info)
        if (info/=0) return
        normalized=t-bounds(1)
        if (span<1.0_dp) then
            if (maxval(abs(normalized))>huge(1.0_dp)*span) return
        end if
        normalized=normalized/span
        if (maxval(abs(normalized))>real(k+2,dp)) return
        independent=n-2*k-1
        if (any(abs(normalized(independent+1:)-normalized(:n-independent)-1.0_dp) > &
            64*epsilon(1.0_dp))) return
        ok=.true.
    end function periodic_knots_valid

    recursive subroutine periodic_interpolation(u,x,k,knots,coeff,code)
        !! n = size(u) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5.
        !! Sites are finite and strictly increasing; coordinates are finite; periodic data are closed.
        !! nt is the selected full-knot count; coefficients have nt-k-1 rows on success.
        real(dp), intent(in) :: u(:) !! shape (n); increasing physical parameter sites
        real(dp), intent(in) :: x(:,:) !! shape (n,d); observation coordinates by channel
        integer, intent(in) :: k !! Degree one through five.
        real(dp), allocatable, intent(out) :: knots(:) !! shape (nt) on success; allocated full physical knots
        real(dp), allocatable, intent(out) :: coeff(:,:) !! shape (nt-k-1,d) on success; allocated unpadded coefficients
        integer, intent(out) :: code !! Zero success, three numerical failure.
        type(bspline_array_interpolator_type) :: normalized,physical
        real(dp), allocatable :: uu(:),t(:),c(:,:),prediction(:,:)
        real(dp) :: span,scale
        integer :: m,local_code
        code=fitpack_tck_singular
        m=size(u)
        if (maxval(abs(u))>huge(1.0_dp)/real(4*(k+1),dp)) return
        span=u(m)-u(1)
        if (span<tiny(1.0_dp)) return
        uu=(u-u(1))/span
        if (minval(uu(2:)-uu(:m-1)) < &
            tiny(1.0_dp)**(1.0_dp/real(4*(k+1),dp))) return
        scale=maxval(abs(x))
        if (scale==0.0_dp) scale=1.0_dp
        if (any(x/=0.0_dp .and. x/scale==0.0_dp)) return
        normalized=make_interp_spline(uu,x/scale,k=k,bc_type='periodic',status=local_code)
        if (local_code/=0) return
        t=normalized%knots()
        c=normalized%coefficients()
        if (scale>1.0_dp) then
            if (maxval(abs(c))>huge(1.0_dp)/scale) return
        end if
        t=u(1)+t*span
        t(k+1)=u(1)
        t(size(t)-k)=u(m)
        if (.not.all(ieee_is_finite(t))) return
        if (any(t(2:)<t(:size(t)-1))) return
        if (k>1) then
            if (any(t(2:)<=t(:size(t)-1))) return
        end if
        if (any(t(2:)>t(:size(t)-1) .and. &
            t(2:)-t(:size(t)-1)<tiny(1.0_dp))) return
        physical=bspline(t,c*scale,k,status=local_code)
        if (local_code/=0) return
        prediction=physical%evaluate(u(:m-1))
        if (maxval(abs(prediction/scale-x(:m-1,:)/scale))>512*epsilon(1.0_dp)) return
        call move_alloc(t,knots)
        coeff=c*scale
        code=fitpack_tck_success
    end subroutine periodic_interpolation

    pure elemental logical function closed_endpoint(a,b) result(matches)
        real(dp), intent(in) :: a !! Finite first ordinate or coordinate component.
        real(dp), intent(in) :: b !! Finite final ordinate or coordinate component.
        real(dp) :: scale
        scale=max(1.0_dp,abs(a),abs(b))
        matches=abs(chord_difference(a,b,scale))<=1e-12_dp
    end function closed_endpoint

    recursive pure logical function parametric_tck_valid(self) result(ok)
        class(fitpack_parametric_tck_type), intent(in) :: self !! parametric spline
        integer :: nc
        ok = allocated(self%t) .and. allocated(self%c) .and. allocated(self%u)
        if (.not. ok) return
        if (self%k < 1 .or. self%k > 5) then
            ok = .false.
            return
        end if
        nc = size(self%t)-self%k-1
        ok = nc >= self%k+1 .and. size(self%c,1) == nc .and. &
             size(self%c,2) >= 1 .and. size(self%u) >= self%k+1
        if (.not. ok) return
        ok = all(ieee_is_finite(self%t)) .and. all(ieee_is_finite(self%c)) .and. &
             all(ieee_is_finite(self%u))
        if (.not. ok) return
        ok = all(self%t(2:) >= self%t(:size(self%t)-1)) .and. &
             all(self%u(2:) > self%u(:size(self%u)-1))
        if (.not. ok) return
        ok = self%t(self%k+1) < self%t(nc+1)
    end function parametric_tck_valid

    recursive pure integer function parametric_tck_channels(self) result(n)
        class(fitpack_parametric_tck_type), intent(in) :: self !! parametric spline
        n = 0
        if (self%valid()) n = size(self%c,2)
    end function parametric_tck_channels

    pure elemental function chord_difference(a,b,scale) result(delta)
        real(dp), intent(in) :: a !! Finite current coordinate component.
        real(dp), intent(in) :: b !! Finite preceding coordinate component.
        real(dp), intent(in) :: scale !! Common positive finite coordinate scale.
        real(dp) :: delta
        ! Subtract first for nearby large values; divide first only to avoid overflow.
        if (a>=0.0_dp .and. b<0.0_dp) then
            if (a>huge(a)+b) then
                delta=a/scale-b/scale
                return
            end if
        else if (a<0.0_dp .and. b>=0.0_dp) then
            if (b>huge(a)+a) then
                delta=a/scale-b/scale
                return
            end if
        end if
        delta=(a-b)/scale
    end function chord_difference

    ! SciPy splprep: interpolation (s=0), automatic-knot smoothing (s>0),
    ! or supplied full knot vector (task=-1).
    ! Input ordinates are transposed relative to scipy.splprep's sequence:
    ! coordinates(sample,dimension), with up to arbitrary coordinate count.
    recursive function splprep(x,u,w,k,s,task,t,ub,ue,per,status,state) result(tck)
        !! n = size(x,1) >= k+1; d = size(x,2) >= 1; 1 <= k <= 5 (default 3).
        !! Optional u is finite and strictly increasing; active coordinates/positive weights are finite.
        !! A periodic closing row is ignored for fitting. nt = size(t) when supplied.
        !! For task=-1, t is full knots when nonperiodic, and interior knots when periodic.
        !! Task=1 requires matching explicit continuation state; task=-1 forbids state.
        real(dp), intent(in) :: x(:,:) !! shape (n,d); sample coordinates by channel
        real(dp), intent(in), optional :: u(:) !! shape (n); increasing parameter sites, default normalized chords
        real(dp), intent(in), optional :: w(:) !! shape (n); positive residual weights, default one
        integer, intent(in), optional :: k !! degree 1:5 (default 3)
        real(dp), intent(in), optional :: s !! total weighted squared-residual target, default zero
        integer, intent(in), optional :: task !! task 0=fresh (default), 1=continue, -1=fixed knots
        real(dp), intent(in), optional :: t(:) !! shape (nt); fixed-fit knots, full if nonperiodic and interior if periodic
        real(dp), intent(in), optional :: ub !! left parameter domain bound
        real(dp), intent(in), optional :: ue !! right parameter domain bound
        logical, intent(in), optional :: per !! Closed periodic curve, default false.
        integer, intent(out), optional :: status !! 0=success, 1=invalid, 2=unsupported, 3=singular
        type(fitpack_continuation_type), intent(inout), optional :: state !! Explicit task 0/1 history.
        type(fitpack_work_type), allocatable :: work
        type(fitpack_parametric_tck_type) :: tck
        type(bspline_interpolator_type) :: fit
        real(dp), allocatable :: param(:),distances(:),coefficients(:),knots(:),interior(:)
        real(dp), allocatable :: delta(:)
        real(dp) :: left, right, total, target, coordinate_scale
        integer :: n, ndim, deg, mode, code, fitcode, j, nc, used
        logical :: periodic,scaled_chords
        code = fitpack_tck_invalid_input
        n = size(x,1)
        ndim = size(x,2)
        periodic=.false.
        if (present(per)) periodic=per
        deg = 3
        if (present(k)) deg = k
        mode = 0
        if (present(task)) mode = task
        if (mode==1) then
            if (.not.present(state)) goto 900
            if (.not.state%valid()) goto 900
        end if
        if (mode==-1 .and. present(state)) goto 900
        target = 0.0_dp
        if (present(s)) target = s
        if (deg < 1 .or. deg > 5 .or. n <= deg .or. ndim < 1) goto 900
        if (mode /= 0 .and. mode /= -1 .and. mode /= 1) goto 900
        used=n
        if (periodic) used=n-1
        if (.not. all(ieee_is_finite(x(:used,:)))) goto 900
        if (.not. ieee_is_finite(target)) goto 900
        if (target < 0.0_dp) goto 900
        if (present(w)) then
            if (size(w) /= n) goto 900
            if (.not. all(ieee_is_finite(w(:used)))) goto 900
            if (any(w(:used) <= 0.0_dp)) goto 900
        end if
        allocate(param(n),stat=fitcode)
        if (fitcode /= 0) then
            code=fitpack_tck_singular
            goto 900
        end if
        if (present(u)) then
            if (size(u) /= n) goto 900
            if (.not. all(ieee_is_finite(u))) goto 900
            param = u
            if (any(param(2:) <= param(:n-1))) goto 900
        else
            allocate(distances(n),delta(ndim),stat=fitcode)
            if (fitcode /= 0) then
                code=fitpack_tck_singular
                goto 900
            end if
            coordinate_scale=1.0_dp
            scaled_chords=periodic .or. (mode>=0 .and. (target>0.0_dp .or. present(state)))
            if (scaled_chords) then
                coordinate_scale=maxval(abs(x(:used,:)))
                if (coordinate_scale == 0.0_dp) goto 900
            end if
            distances(1) = 0.0_dp
            do j=2,n
                ! Common scaling preserves Euclidean chord lengths up to a constant
                ! while preventing overflow before subtracting large coordinates.
                if (periodic .and. j==n) then
                    delta=chord_difference(x(1,:),x(n-1,:),coordinate_scale)
                else if (scaled_chords) then
                    delta=chord_difference(x(j,:),x(j-1,:),coordinate_scale)
                else
                    delta=x(j,:)-x(j-1,:)
                end if
                total = maxval(abs(delta))
                if (total == 0.0_dp) then
                    if (periodic .and. j==n) then
                        if (any(x(1,:)/=x(n-1,:))) code=fitpack_tck_singular
                    else
                        if (any(x(j,:)/=x(j-1,:))) code=fitpack_tck_singular
                    end if
                    goto 900
                end if
                if (total <= 0.0_dp .or. .not. ieee_is_finite(total)) goto 900
                distances(j)=distances(j-1)+total*sqrt(sum((delta/total)**2))
            end do
            total = distances(n)
            if (total <= 0.0_dp .or. .not. ieee_is_finite(total)) goto 900
            param = distances/total
        end if
        left = param(1)
        right = param(n)
        if (present(ub)) left = ub
        if (present(ue)) right = ue
        if (.not. ieee_is_finite(left) .or. .not. ieee_is_finite(right)) goto 900
        if (left > param(1) .or. right < param(n) .or. left >= right) goto 900
        if (target==0.0_dp .and. mode>=0) then
            if (left/=param(1) .or. right/=param(n)) goto 900
        end if
        if (present(state)) then
            allocate(work)
            if (mode==1) then
                if (.not.continuation_matches(state,param,x, w,deg,[left,right],periodic,.false.)) goto 900
                work=state%work
            end if
        end if
        if (periodic) then
            if (left/=param(1) .or. right/=param(n)) goto 900
            if (mode==-1) then
                if (.not.present(t)) goto 900
                if (size(t)<2*deg+3 .or. size(t)>n+2*deg) goto 900
                if (.not.all(ieee_is_finite(t))) goto 900
                call periodic_lsq(param,x,w,deg,t(deg+2:size(t)-deg-1),tck%t,tck%c,code)
            else
                if (present(t)) goto 900
                call fitpack_periodic_parametric(param,x,w,deg,target,tck%t,tck%c,code,work=work)
            end if
            if (code==0) then
                call move_alloc(param,tck%u)
                tck%k=deg
                if (.not.tck%valid()) code=fitpack_tck_singular
            end if
            goto 900
        end if
        if (mode == 0 .or. mode == 1) then
            if (present(t)) goto 900
            if (target > 0.0_dp .or. present(state)) then
                call fitpack_smooth_parametric(param,x,w,deg,target,[left,right], &
                    tck%t,tck%c,code,work=work)
                if (code == 0) then
                    call move_alloc(param,tck%u)
                    tck%k=deg
                    if (.not.tck%valid()) code=fitpack_tck_singular
                end if
                goto 900
            end if
            if (left /= param(1) .or. right /= param(n)) then
                code = fitpack_tck_invalid_input
                goto 900
            end if
        else
            if (.not. present(t)) goto 900
            if (size(t) < 2*deg+2) goto 900
            if (.not. all(ieee_is_finite(t))) goto 900
            if (any(t(2:) < t(:size(t)-1))) goto 900
            if (any(t(:deg+1) /= left)) goto 900
            if (any(t(size(t)-deg:) /= right)) goto 900
            if (any(t(deg+2:size(t)-deg-1) <= left) .or. &
                any(t(deg+2:size(t)-deg-1) >= right)) goto 900
            interior = t(deg+2:size(t)-deg-1)
        end if
        do j=1,ndim
            if (mode == 0 .or. mode == 1) then
                fit = interpolated_univariate_spline(param,x(:,j),k=deg,status=fitcode)
            else
                fit = lsq_univariate_spline(param,x(:,j),interior,w=w,k=deg, &
                    bbox=[left,right],status=fitcode)
            end if
            if (fitcode /= bspline_status_success .or. .not. fit%valid()) then
                code = fitpack_tck_singular
                goto 900
            end if
            if (j == 1) then
                knots = fit%knots()
                nc = size(knots)-deg-1
                allocate(tck%c(nc,ndim))
            end if
            coefficients = fit%coefficients()
            if (size(coefficients) /= nc) then
                code = fitpack_tck_singular
                goto 900
            end if
            tck%c(:,j) = coefficients
        end do
        tck%t = knots
        tck%u = param
        tck%k = deg
        if (.not. tck%valid()) then
            code = fitpack_tck_singular
            goto 900
        end if
        code = fitpack_tck_success
900     if (code /= fitpack_tck_success) then
            if (allocated(tck%c)) deallocate(tck%c)
            if (allocated(tck%t)) deallocate(tck%t)
            if (allocated(tck%u)) deallocate(tck%u)
            tck%k = -1
        end if
        if (code==0 .and. present(state)) then
            call commit_continuation(state,tck%u,x,w,deg,[left,right],periodic,.false.,work)
        end if
        if (present(status)) status = code
    end function splprep

    recursive function splev_parametric_scalar(x,tck,der,ext,status) result(v)
        real(dp), intent(in) :: x !! parameter at which to evaluate curve
        type(fitpack_parametric_tck_type), intent(in) :: tck !! parametric spline
        integer, intent(in), optional :: der !! order 0..stored degree, default 0
        integer, intent(in), optional :: ext !! outside-domain policy 0:3, default 0
        integer, intent(out), optional :: status !! evaluation status
        real(dp), allocatable :: v(:)
        real(dp), allocatable :: matrix(:,:)
        integer :: code
        matrix = splev_parametric_array([x],tck,der,ext,code)
        v = matrix(1,:)
        if (present(status)) status = code
    end function splev_parametric_scalar

    recursive function splev_parametric_array(x,tck,der,ext,status) result(v)
        !! q = size(x) >= 0; empty query arrays are permitted.
        !! Query coordinates must be finite; ext selects the native outside-domain policy.
        real(dp), intent(in) :: x(:) !! shape (q); parameter evaluation sites
        type(fitpack_parametric_tck_type), intent(in) :: tck !! parametric spline
        integer, intent(in), optional :: der !! order 0..stored degree, default 0
        integer, intent(in), optional :: ext !! outside-domain policy 0:3, default 0
        integer, intent(out), optional :: status !! success, invalid or out-of-bounds
        real(dp), allocatable :: v(:,:) !! (evaluations, dimensions)
        type(fitpack_tck_type) :: single
        integer :: j, code
        if (.not. tck%valid()) then
            allocate(v(size(x),0))
            if (present(status)) status = fitpack_tck_invalid_input
            return
        end if
        allocate(v(size(x),size(tck%c,2)))
        single%t = tck%t
        single%k = tck%k
        do j=1,size(tck%c,2)
            single%c = tck%c(:,j)
            v(:,j) = splev_array(x,single,der,ext,code)
            if (code /= fitpack_tck_success) exit
        end do
        if (code /= fitpack_tck_success) v = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = code
    end function splev_parametric_array

    recursive pure logical function tck_valid(self) result(ok)
        class(fitpack_tck_type), intent(in) :: self !! tuple to validate
        integer :: nc
        ok = allocated(self%t) .and. allocated(self%c) .and. self%k >= 0
        if (.not. ok) return
        ! Reject impossible degrees before evaluating k+1 or knot indices.
        ok = self%k < size(self%t)
        if (.not. ok) return
        nc = size(self%t)-self%k-1
        ok = nc >= self%k+1 .and. size(self%c) >= nc
        if (.not. ok) return
        ok = all(ieee_is_finite(self%t)) .and. all(ieee_is_finite(self%c(:nc)))
        if (.not. ok) return
        ok = all(self%t(2:) >= self%t(:size(self%t)-1))
        if (.not. ok) return
        ok = self%t(self%k+1) < self%t(nc+1)
    end function tck_valid

    recursive pure integer function tck_ncoeff(self) result(nc)
        class(fitpack_tck_type), intent(in) :: self !! tuple to query
        nc = 0
        if (self%valid()) nc = size(self%t)-self%k-1
    end function tck_ncoeff

    recursive function pack_tck(s) result(tck)
        type(bspline_interpolator_type), intent(in) :: s !! fitted B-spline
        type(fitpack_tck_type) :: tck
        real(dp), allocatable :: values(:)
        if (.not. s%valid()) return
        tck%t = s%knots()
        values = s%coefficients()
        tck%c = [values,spread(0.0_dp,1,s%degree()+1)]
        tck%k = s%degree()
    end function pack_tck

    ! Task 0: interpolation at s=0 or automatic-knot smoothing at s>0.
    ! Task -1: specified knots and LSQ.
    recursive function splrep(x,y,w,k,s,task,t,bbox,status,per,state) result(tck)
        !! n = size(x) >= k+1; 1 <= k <= 5 (default 3); x is finite and strictly increasing.
        !! Active ordinates and positive residual weights are finite; periodic closing values are ignored.
        !! nt = size(t); task=-1 uses interior knots; nt may be zero only when nonperiodic.
        !! Task=1 requires matching explicit continuation state; task=-1 forbids state.
        real(dp), intent(in) :: x(:) !! shape (n); increasing sample abscissae
        real(dp), intent(in) :: y(:) !! shape (n); scalar observations
        real(dp), intent(in), optional :: w(:) !! shape (n); positive residual weights, default one
        integer, intent(in), optional :: k !! spline degree 1..5 (default 3)
        real(dp), intent(in), optional :: s !! nonnegative residual target, default 0 (interpolation)
        integer, intent(in), optional :: task !! task 0=fresh (default), 1=continue, -1=fixed knots LSQ
        real(dp), intent(in), optional :: t(:) !! shape (nt); optional supplied fixed-fit knots
        real(dp), intent(in), optional :: bbox(:) !! shape (2); finite enclosing bounds, default [x(1),x(n)]
        integer, intent(out), optional :: status !! success, invalid, unsupported, singular
        logical, intent(in), optional :: per !! Periodic fit over x(1):x(m), default false.
        type(fitpack_continuation_type), intent(inout), optional :: state !! Explicit task 0/1 history.
        type(fitpack_work_type), allocatable :: work
        type(fitpack_tck_type) :: tck
        type(bspline_interpolator_type) :: fit
        real(dp) :: target, bounds(2)
        real(dp), allocatable :: periodic_coeff(:,:)
        integer :: deg, mode, code, used
        logical :: periodic
        periodic=.false.
        if (present(per)) periodic=per
        deg = 3
        if (present(k)) deg = k
        code = fitpack_tck_invalid_input
        mode = 0
        if (present(task)) mode = task
        if (mode==1) then
            if (.not.present(state)) goto 900
            if (.not.state%valid()) goto 900
        end if
        if (mode==-1 .and. present(state)) goto 900
        if (deg < 1 .or. deg > 5) goto 900
        if (size(x)<deg+1 .or. size(y)/=size(x)) goto 900
        used=size(x)
        if (periodic) used=used-1
        if (.not.all(ieee_is_finite(x))) goto 900
        if (.not.all(ieee_is_finite(y(:used)))) goto 900
        if (any(x(2:) <= x(:size(x)-1))) goto 900
        if (present(w)) then
            if (size(w) /= size(x)) goto 900
            if (.not. all(ieee_is_finite(w(:used)))) goto 900
            if (any(w(:used) <= 0.0_dp)) goto 900
        end if
        target = 0.0_dp
        if (present(s)) target = s
        if (.not. ieee_is_finite(target)) goto 900
        if (target < 0.0_dp) goto 900
        bounds = [x(1),x(size(x))]
        if (present(bbox)) then
            if (size(bbox) /= 2) goto 900
            if (.not. all(ieee_is_finite(bbox))) goto 900
            if (bbox(1) > x(1) .or. bbox(2) < x(size(x))) goto 900
            bounds = bbox
        end if
        if (target==0.0_dp .and. mode>=0) then
            if (any(bounds/=[x(1),x(size(x))])) goto 900
        end if
        if (present(state)) then
            allocate(work)
            if (mode==1) then
                if (.not.continuation_matches(state,x,reshape(y,[size(x),1]),w,deg,bounds,periodic,.true.)) goto 900
                work=state%work
            end if
        end if
        if (periodic) then
            if (any(bounds/=[x(1),x(size(x))])) goto 900
            if (mode==-1) then
                if (.not.present(t)) goto 900
                call periodic_lsq(x,reshape(y,[size(x),1]),w,deg,t, &
                    tck%t,periodic_coeff,code)
                if (code==0) tck%c=[periodic_coeff(:,1),spread(0.0_dp,1,deg+1)]
            else if (mode==0 .or. mode==1) then
                if (present(t)) goto 900
                call fitpack_periodic_curve(x,y,w,deg,target,tck%t,tck%c,code,work=work)
            else
                goto 900
            end if
            if (code==0) tck%k=deg
            goto 900
        end if
        if (mode == 0 .or. mode == 1) then
            if (present(t)) goto 900
            if (target > 0.0_dp .or. present(state)) then
                call fitpack_smooth_curve(x,y,w,deg,target,bounds,tck%t,tck%c,code,work=work)
                if (code == 0) tck%k = deg
                goto 900
            end if
            if (present(bbox)) then
                if (size(bbox) /= 2) goto 900
                ! Exact interpolation with enlarged support is not supported.
                if (any(abs(bbox-[x(1),x(size(x))]) > 0.0_dp)) goto 900
            end if
            fit = interpolated_univariate_spline(x,y,k=deg,status=code)
        else if (mode == -1) then
            if (.not. present(t)) goto 900
            fit = lsq_univariate_spline(x,y,t,w=w,k=deg,bbox=bbox,status=code)
        else
            goto 900
        end if
        if (code == bspline_status_success) then
            tck = pack_tck(fit)
            code = fitpack_tck_success
        else if (code /= fitpack_tck_invalid_input) then
            code = fitpack_tck_singular
        end if
900     if (code/=0) then
            if (allocated(tck%t)) deallocate(tck%t)
            if (allocated(tck%c)) deallocate(tck%c)
            tck%k=-1
        end if
        if (code==0 .and. present(state)) then
            call commit_continuation(state,x,reshape(y,[size(x),1]),w,deg,bounds,periodic,.true.,work)
        end if
        if (present(status)) status = code
    end function splrep

    recursive function make_spline(tck,code) result(s)
        type(fitpack_tck_type), intent(in) :: tck !! SciPy tuple
        integer, intent(out) :: code !! construction status
        type(bspline_interpolator_type) :: s
        code = fitpack_tck_invalid_input
        if (.not. tck%valid()) return
        s = bspline(tck%t,tck%c,tck%k,status=code)
    end function make_spline

    recursive function splev_scalar(x,tck,der,ext,status) result(v)
        real(dp), intent(in) :: x !! evaluation coordinate
        type(fitpack_tck_type), intent(in) :: tck !! tuple
        integer, intent(in), optional :: der !! order 0..stored degree, default 0
        integer, intent(in), optional :: ext !! 0 extrapolate,1 zero,2 error,3 clip; default 0
        integer, intent(out), optional :: status !! evaluation status
        real(dp) :: v
        real(dp) :: tmp(1)
        integer :: code
        tmp = splev_array([x],tck,der,ext,code)
        v = tmp(1)
        if (present(status)) status=code
    end function splev_scalar

    recursive function splev_array(x,tck,der,ext,status) result(v)
        !! q = size(x) >= 0; empty query arrays are permitted.
        !! Query coordinates must be finite; ext selects the native outside-domain policy.
        real(dp), intent(in) :: x(:) !! shape (q); parameter evaluation sites
        type(fitpack_tck_type), intent(in) :: tck !! tuple
        integer, intent(in), optional :: der !! order 0..stored degree, default 0
        integer, intent(in), optional :: ext !! outside-domain policy 0:3, default 0
        integer, intent(out), optional :: status !! success or invalid/out-of-bounds
        real(dp) :: v(size(x))
        type(bspline_interpolator_type) :: spline_obj
        integer :: code, order, policy, i
        real(dp) :: lo, hi, xi
        v = ieee_value(0.0_dp,ieee_quiet_nan)
        code = fitpack_tck_invalid_input
        order = 0
        if (present(der)) order = der
        policy = 0
        if (present(ext)) policy=ext
        if (order < 0 .or. order > tck%k) goto 900
        if (policy < 0 .or. policy > 3) goto 900
        if (.not. all(ieee_is_finite(x))) goto 900
        spline_obj = make_spline(tck,code)
        if (code /= fitpack_tck_success) goto 900
        lo = tck%t(tck%k+1)
        hi = tck%t(tck%ncoeff()+1)
        if (policy == 2) then
            if (any(x < lo) .or. any(x > hi)) then
                code = fitpack_tck_out_of_bounds
                goto 900
            end if
        end if
        do i=1,size(x)
            xi = x(i)
            if (xi < lo .or. xi > hi) then
                select case(policy)
                case(1)
                    v(i) = 0.0_dp
                    cycle
                case(3)
                    xi = min(max(xi,lo),hi)
                end select
            end if
            if (order == 0) then
                v(i) = spline_obj%evaluate(xi)
            else
                v(i) = spline_obj%derivative(xi,nu=order)
            end if
        end do
900     if (present(status)) status=code
    end function splev_array

    recursive function splint(a,b,tck,status) result(v)
        real(dp), intent(in) :: a !! lower bound
        real(dp), intent(in) :: b !! upper bound
        type(fitpack_tck_type), intent(in) :: tck !! tuple
        integer, intent(out), optional :: status !! success or invalid
        real(dp) :: v,lo,hi,aa,bb
        integer :: code
        type(bspline_interpolator_type) :: spline_obj
        v=ieee_value(0.0_dp,ieee_quiet_nan)
        spline_obj=make_spline(tck,code)
        if (code /= fitpack_tck_success) goto 900
        if (.not. ieee_is_finite(a) .or. .not. ieee_is_finite(b)) then
            code = fitpack_tck_invalid_input
            goto 900
        end if
        lo=tck%t(tck%k+1)
        hi=tck%t(tck%ncoeff()+1)
        aa=max(lo,min(hi,a))
        bb=max(lo,min(hi,b))
        v = spline_obj%integrate(aa,bb)
900     if (present(status)) status=code
    end function splint

    recursive function splder(tck,n,status) result(out)
        type(fitpack_tck_type), intent(in) :: tck !! input tuple
        integer, intent(in), optional :: n !! order 0..stored degree, default 1
        integer, intent(out), optional :: status !! status code
        type(fitpack_tck_type) :: out
        type(bspline_interpolator_type) :: a,b
        integer :: code,order
        order = 1
        if (present(n)) order=n
        a=make_spline(tck,code)
        if (code /= fitpack_tck_success) goto 900
        b=a%derivative_spline(nu=order,status=code)
        if (code == bspline_status_success) out=pack_tck(b)
900     if (present(status)) status=code
    end function splder

    recursive function splantider(tck,n,status) result(out)
        type(fitpack_tck_type), intent(in) :: tck !! input tuple
        integer, intent(in), optional :: n !! nonnegative integration order, default 1
        integer, intent(out), optional :: status !! status code
        type(fitpack_tck_type) :: out
        type(bspline_interpolator_type) :: a,b
        integer :: code,order
        order = 1
        if (present(n)) order=n
        a=make_spline(tck,code)
        if (code /= fitpack_tck_success) goto 900
        b=a%antiderivative(nu=order,status=code)
        if (code == bspline_status_success) out=pack_tck(b)
900     if (present(status)) status=code
    end function splantider

    recursive function spalde(x,tck,status) result(v)
        real(dp), intent(in) :: x !! evaluation coordinate, within domain
        type(fitpack_tck_type), intent(in) :: tck !! tuple
        integer, intent(out), optional :: status !! result status
        real(dp), allocatable :: v(:)
        integer :: i,code
        allocate(v(0))
        code=fitpack_tck_invalid_input
        if (.not. tck%valid()) goto 900
        if (.not. ieee_is_finite(x)) goto 900
        if (x < tck%t(tck%k+1) .or. x > tck%t(tck%ncoeff()+1)) then
            code=fitpack_tck_out_of_bounds
            goto 900
        end if
        deallocate(v)
        allocate(v(0:tck%k))
        do i=0,tck%k
            v(i)=splev_scalar(x,tck,der=i,status=code)
            if (code /= fitpack_tck_success) exit
        end do
900     if (present(status)) status=code
    end function spalde
end module scifort_interpolate_fitpack_compat
