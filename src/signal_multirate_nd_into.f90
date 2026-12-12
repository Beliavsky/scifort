! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
!
! Rank-independent, caller-allocated multirate transforms.  A single lane
! traversal applies the established one-dimensional kernels along any axis.
! Entire output is committed only after all lanes succeed.
module scifort_signal_multirate_nd_into
    use scifort_kinds, only : dp
    use scifort_signal_resample, only : upfirdn, resample_poly, decimate, &
        resample_status_success, resample_status_invalid_input
    use scifort_signal_fourier_resample, only : resample, &
        fourier_resample_status_success, fourier_resample_status_invalid_input, &
        real_frequency_window_callback, complex_frequency_window_callback, &
        evaluate_real_frequency_window, evaluate_complex_frequency_window
    implicit none
    private
    public :: resample_into, resample_poly_into, upfirdn_into, decimate_into

    ! Immutable job arguments replace nested callbacks. This permits native
    ! module procedures without compiler-generated executable-stack trampolines.
    type :: multirate_job
        integer :: method = 0
        integer :: num = 0
        integer :: up = 1
        integer :: down = 1
        integer, allocatable :: n
        real(dp), allocatable :: beta, window_parameter, window_parameter2
        real(dp), allocatable :: window_coefficients(:)
        complex(dp) :: cval = cmplx(0.0_dp,0.0_dp,dp)
        logical :: has_cval = .false.
        real(dp), allocatable :: taps_real(:)
        real(dp), allocatable :: sos_real(:,:)
        complex(dp), allocatable :: sos_complex(:,:)
        complex(dp), allocatable :: taps_complex(:)
        complex(dp), allocatable :: numerator(:), denominator(:)
        real(dp), allocatable :: frequency_window(:)
        complex(dp), allocatable :: complex_window(:)
        logical :: real_input = .false.
        real(dp), allocatable :: t(:)
        character(:), allocatable :: window, padtype, mode, ftype, domain
        logical, allocatable :: zero_phase
    end type multirate_job

    interface resample_into
        module procedure resample_into_real, resample_into_complex
    end interface
    interface resample_poly_into
        module procedure poly_into_rr, poly_into_cc, poly_into_rc, poly_into_cr
    end interface
    interface upfirdn_into
        module procedure upfirdn_into_rr, upfirdn_into_rc, upfirdn_into_cr, upfirdn_into_cc
    end interface
    interface decimate_into
        module procedure decimate_into_real, decimate_into_complex
        module procedure decimate_into_real_complex_tf
        module procedure decimate_into_complex_sos, decimate_into_real_complex_sos
    end interface

contains

    recursive subroutine check_shapes(x, y, axis, default_axis, a, status)
        !! r = size(x) = size(y), 1 <= r <= 15; all extents are positive.
        !! Only the processed axis may change extent; axes are normalized from 1..r or -r..-1.
        integer, intent(in) :: default_axis !! 1 for resample, -1 for filter/decimate
        ! Validate extent vectors before any lane is processed.
        integer, intent(in) :: x(:) !! shape (r); input extent vector
        integer, intent(in) :: y(:) !! shape (r); output extent vector
        integer, intent(in), optional :: axis !! one-based or negative axis
        integer, intent(out) :: a !! normalized processing axis
        integer, intent(out) :: status !! zero if shapes are compatible
        integer :: j, ndim
        ndim = size(x)
        a = default_axis
        status = resample_status_invalid_input
        if (ndim < 1 .or. ndim > 15 .or. size(y) /= ndim) return
        if (any(x <= 0) .or. any(y <= 0)) return
        if (present(axis)) a = axis
        if (a < 0) a = a + ndim + 1
        if (a < 1 .or. a > ndim) return
        do j = 1, ndim
            if (j /= a .and. x(j) /= y(j)) return
        end do
        status = resample_status_success
    end subroutine check_shapes

    recursive function run_lane(v, job, status) result(w)
        !! n = size(v) >= 1; result length is selected by the immutable job arguments.
        complex(dp), intent(in) :: v(:) !! shape (n); one input channel
        type(multirate_job), intent(in) :: job !! fixed processing parameters
        integer, intent(out) :: status !! zero on success
        complex(dp), allocatable :: w(:)
        integer :: array_mask
        ! Omit absent allocatable arrays at allocated-result call boundaries.
        ! A descriptor for an unallocated job field need not have defined extents.
        select case (job%method)
        case (1) ! Periodic Fourier resampling.
            array_mask = 0
            if (allocated(job%t)) array_mask = ibset(array_mask,0)
            if (allocated(job%frequency_window)) array_mask = ibset(array_mask,1)
            if (allocated(job%complex_window)) array_mask = ibset(array_mask,2)
            if (allocated(job%window_coefficients)) array_mask = ibset(array_mask,3)
            select case (array_mask)
            case (0)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2)
            case (1)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t)
            case (2)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    frequency_window=job%frequency_window)
            case (3)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    frequency_window=job%frequency_window)
            case (4)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    complex_window=job%complex_window)
            case (5)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    complex_window=job%complex_window)
            case (6)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    frequency_window=job%frequency_window, &
                    complex_window=job%complex_window)
            case (7)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    frequency_window=job%frequency_window, &
                    complex_window=job%complex_window)
            case (8)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    window_coefficients=job%window_coefficients)
            case (9)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    window_coefficients=job%window_coefficients)
            case (10)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    frequency_window=job%frequency_window, &
                    window_coefficients=job%window_coefficients)
            case (11)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    frequency_window=job%frequency_window, &
                    window_coefficients=job%window_coefficients)
            case (12)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    complex_window=job%complex_window, &
                    window_coefficients=job%window_coefficients)
            case (13)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    complex_window=job%complex_window, &
                    window_coefficients=job%window_coefficients)
            case (14)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    frequency_window=job%frequency_window, &
                    complex_window=job%complex_window, &
                    window_coefficients=job%window_coefficients)
            case (15)
                w = resample( &
                    x=v, &
                    num=job%num, &
                    window=job%window, &
                    domain=job%domain, &
                    status=status, &
                    real_input=job%real_input, &
                    window_parameter=job%window_parameter, &
                    window_parameter2=job%window_parameter2, &
                    t=job%t, &
                    frequency_window=job%frequency_window, &
                    complex_window=job%complex_window, &
                    window_coefficients=job%window_coefficients)
            end select
        case (2) ! Polyphase resampling.
            if (job%has_cval) then
                if (allocated(job%taps_complex)) then
                    array_mask = 0
                    if (allocated(job%window_coefficients)) array_mask = ibset(array_mask,0)
                    select case (array_mask)
                    case (0)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            cval=job%cval, &
                            taps=job%taps_complex)
                    case (1)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            cval=job%cval, &
                            taps=job%taps_complex, &
                            window_coefficients=job%window_coefficients)
                    end select
                else
                    array_mask = 0
                    if (allocated(job%taps_real)) array_mask = ibset(array_mask,0)
                    if (allocated(job%window_coefficients)) array_mask = ibset(array_mask,1)
                    select case (array_mask)
                    case (0)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            cval=job%cval)
                    case (1)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            cval=job%cval, &
                            taps=job%taps_real)
                    case (2)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            cval=job%cval, &
                            window_coefficients=job%window_coefficients)
                    case (3)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            cval=job%cval, &
                            taps=job%taps_real, &
                            window_coefficients=job%window_coefficients)
                    end select
                end if
            else
                if (allocated(job%taps_complex)) then
                    array_mask = 0
                    if (allocated(job%window_coefficients)) array_mask = ibset(array_mask,0)
                    select case (array_mask)
                    case (0)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            taps=job%taps_complex)
                    case (1)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            taps=job%taps_complex, &
                            window_coefficients=job%window_coefficients)
                    end select
                else
                    array_mask = 0
                    if (allocated(job%taps_real)) array_mask = ibset(array_mask,0)
                    if (allocated(job%window_coefficients)) array_mask = ibset(array_mask,1)
                    select case (array_mask)
                    case (0)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2)
                    case (1)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            taps=job%taps_real)
                    case (2)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            window_coefficients=job%window_coefficients)
                    case (3)
                        w = resample_poly( &
                            x=v, &
                            up=job%up, &
                            down=job%down, &
                            window=job%window, &
                            beta=job%beta, &
                            padtype=job%padtype, &
                            status=status, &
                            window_parameter=job%window_parameter, &
                            window_parameter2=job%window_parameter2, &
                            taps=job%taps_real, &
                            window_coefficients=job%window_coefficients)
                    end select
                end if
            end if
        case (3) ! FIR interpolation and decimation.
            if (allocated(job%taps_complex)) then
                w = upfirdn(job%taps_complex,v,job%up,job%down,job%mode,job%cval,status=status)
            else
                w = upfirdn(job%taps_real,v,job%up,job%down,job%mode,job%cval,status=status)
            end if
        case (4) ! FIR or IIR decimation.
            if (allocated(job%sos_complex)) then
                w = decimate(v,job%down,sos=job%sos_complex, &
                    zero_phase=job%zero_phase,status=status)
            else
                array_mask = 0
                if (allocated(job%taps_real)) array_mask = ibset(array_mask,0)
                if (allocated(job%sos_real)) array_mask = ibset(array_mask,1)
                if (allocated(job%numerator)) array_mask = ibset(array_mask,2)
                if (allocated(job%denominator)) array_mask = ibset(array_mask,3)
                select case (array_mask)
                case (0)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status)
                case (1)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real)
                case (2)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        sos=job%sos_real)
                case (3)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        sos=job%sos_real)
                case (4)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        b=job%numerator)
                case (5)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        b=job%numerator)
                case (6)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        sos=job%sos_real, &
                        b=job%numerator)
                case (7)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        sos=job%sos_real, &
                        b=job%numerator)
                case (8)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        a=job%denominator)
                case (9)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        a=job%denominator)
                case (10)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        sos=job%sos_real, &
                        a=job%denominator)
                case (11)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        sos=job%sos_real, &
                        a=job%denominator)
                case (12)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        b=job%numerator, &
                        a=job%denominator)
                case (13)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        b=job%numerator, &
                        a=job%denominator)
                case (14)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        sos=job%sos_real, &
                        b=job%numerator, &
                        a=job%denominator)
                case (15)
                    w = decimate( &
                        x=v, &
                        q=job%down, &
                        n=job%n, &
                        ftype=job%ftype, &
                        zero_phase=job%zero_phase, &
                        status=status, &
                        taps=job%taps_real, &
                        sos=job%sos_real, &
                        b=job%numerator, &
                        a=job%denominator)
                end select
            end if
        case default
            status = resample_status_invalid_input
            allocate(w(0))
        end select
    end function run_lane

    recursive subroutine map_lanes(src, dst, dims, a, job, status)
        !! r = size(dims), 1 <= r <= 15; dims are positive and 1 <= a <= r.
        !! nin = product(dims); channels = product(dims excluding a).
        !! nout = channels*ny, where ny >= 1 must match the selected kernel output length.
        complex(dp), intent(in) :: src(:) !! shape (nin); column-major input samples
        complex(dp), intent(out) :: dst(:) !! shape (nout); staged column-major output
        integer, intent(in) :: dims(:) !! shape (r); input extents
        integer, intent(in) :: a !! positive processing axis
        type(multirate_job), intent(in) :: job !! transform arguments
        integer, intent(out) :: status !! zero only if every lane succeeds
        integer :: inner, outer, nx, ny, i, j, k, st
        integer :: il, io
        complex(dp), allocatable :: v(:), w(:)
        status = resample_status_invalid_input
        inner = product(dims(:a-1))
        outer = product(dims(a+1:))
        nx = dims(a)
        if (inner <= 0 .or. outer <= 0 .or. nx <= 0) return
        if (mod(size(src), inner*outer) /= 0) return
        if (mod(size(dst), inner*outer) /= 0) return
        ny = size(dst)/(inner*outer)
        if (ny <= 0) return
        allocate(v(nx))
        do k = 0, outer-1
            do i = 0, inner-1
                do j = 0, nx-1
                    il = k*inner*nx + j*inner + i + 1
                    v(j+1) = src(il)
                end do
                w = run_lane(v, job, st)
                if (st /= resample_status_success) return
                if (size(w) /= ny) return
                do j = 0, ny-1
                    io = k*inner*ny + j*inner + i + 1
                    dst(io) = w(j+1)
                end do
            end do
        end do
        status = resample_status_success
    end subroutine map_lanes

    recursive subroutine flatten_real(x, v)
        !! dims = shape(x); 1 <= rank(x) <= 15; zero extents are permitted.
        !! n = size(x); the allocated result is a column-major copy on supported ranks.
        real(dp), intent(in) :: x(..) !! shape (dims); input tensor
        complex(dp), allocatable, intent(out) :: v(:) !! shape (n); allocated flattened samples
        select rank(x)
        ! BEGIN GENERATED FLATTEN REAL
        rank (1)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (2)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (3)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (4)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (5)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (6)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (7)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (8)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (9)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (10)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (11)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (12)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (13)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (14)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
        rank (15)
            v = cmplx(reshape(x,[size(x)]),0.0_dp,dp)
                ! END GENERATED FLATTEN REAL
        rank default
            allocate(v(0))
        end select
    end subroutine flatten_real

    recursive subroutine flatten_complex(x, v)
        !! dims = shape(x); 1 <= rank(x) <= 15; zero extents are permitted.
        !! n = size(x); the allocated result is a column-major copy on supported ranks.
        complex(dp), intent(in) :: x(..) !! shape (dims); input tensor
        complex(dp), allocatable, intent(out) :: v(:) !! shape (n); allocated flattened samples
        select rank(x)
        ! BEGIN GENERATED FLATTEN COMPLEX
        rank (1)
            v = reshape(x,[size(x)])
        rank (2)
            v = reshape(x,[size(x)])
        rank (3)
            v = reshape(x,[size(x)])
        rank (4)
            v = reshape(x,[size(x)])
        rank (5)
            v = reshape(x,[size(x)])
        rank (6)
            v = reshape(x,[size(x)])
        rank (7)
            v = reshape(x,[size(x)])
        rank (8)
            v = reshape(x,[size(x)])
        rank (9)
            v = reshape(x,[size(x)])
        rank (10)
            v = reshape(x,[size(x)])
        rank (11)
            v = reshape(x,[size(x)])
        rank (12)
            v = reshape(x,[size(x)])
        rank (13)
            v = reshape(x,[size(x)])
        rank (14)
            v = reshape(x,[size(x)])
        rank (15)
            v = reshape(x,[size(x)])
                ! END GENERATED FLATTEN COMPLEX
        rank default
            allocate(v(0))
        end select
    end subroutine flatten_complex

    recursive subroutine scatter_real(y, v)
        !! dims = shape(y); 1 <= rank(y) <= 15; zero extents are permitted.
        !! n = size(y); the flat input must contain exactly n column-major samples.
        real(dp), intent(inout) :: y(..) !! shape (dims); destination tensor
        complex(dp), intent(in) :: v(:) !! shape (n); staged samples
        select rank(y)
        ! BEGIN GENERATED SCATTER REAL
        rank (1)
            y = reshape(real(v,dp),shape(y))
        rank (2)
            y = reshape(real(v,dp),shape(y))
        rank (3)
            y = reshape(real(v,dp),shape(y))
        rank (4)
            y = reshape(real(v,dp),shape(y))
        rank (5)
            y = reshape(real(v,dp),shape(y))
        rank (6)
            y = reshape(real(v,dp),shape(y))
        rank (7)
            y = reshape(real(v,dp),shape(y))
        rank (8)
            y = reshape(real(v,dp),shape(y))
        rank (9)
            y = reshape(real(v,dp),shape(y))
        rank (10)
            y = reshape(real(v,dp),shape(y))
        rank (11)
            y = reshape(real(v,dp),shape(y))
        rank (12)
            y = reshape(real(v,dp),shape(y))
        rank (13)
            y = reshape(real(v,dp),shape(y))
        rank (14)
            y = reshape(real(v,dp),shape(y))
        rank (15)
            y = reshape(real(v,dp),shape(y))
                ! END GENERATED SCATTER REAL
        rank default
            return
        end select
    end subroutine scatter_real

    recursive subroutine scatter_complex(y, v)
        !! dims = shape(y); 1 <= rank(y) <= 15; zero extents are permitted.
        !! n = size(y); the flat input must contain exactly n column-major samples.
        complex(dp), intent(inout) :: y(..) !! shape (dims); destination tensor
        complex(dp), intent(in) :: v(:) !! shape (n); staged samples
        select rank(y)
        ! BEGIN GENERATED SCATTER COMPLEX
        rank (1)
            y = reshape(v,shape(y))
        rank (2)
            y = reshape(v,shape(y))
        rank (3)
            y = reshape(v,shape(y))
        rank (4)
            y = reshape(v,shape(y))
        rank (5)
            y = reshape(v,shape(y))
        rank (6)
            y = reshape(v,shape(y))
        rank (7)
            y = reshape(v,shape(y))
        rank (8)
            y = reshape(v,shape(y))
        rank (9)
            y = reshape(v,shape(y))
        rank (10)
            y = reshape(v,shape(y))
        rank (11)
            y = reshape(v,shape(y))
        rank (12)
            y = reshape(v,shape(y))
        rank (13)
            y = reshape(v,shape(y))
        rank (14)
            y = reshape(v,shape(y))
        rank (15)
            y = reshape(v,shape(y))
                ! END GENERATED SCATTER COMPLEX
        rank default
            return
        end select
    end subroutine scatter_complex

    recursive subroutine apply_rr(x, y, axis, default_axis, job, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        real(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: axis !! one-based or negative transform axis
        integer, intent(in) :: default_axis !! default processing axis
        type(multirate_job), intent(in) :: job !! transform arguments
        integer, intent(out) :: status !! zero on success
        complex(dp), allocatable :: src(:), dst(:)
        integer :: a
        call check_shapes(shape(x),shape(y),axis,default_axis,a,status)
        if (status /= resample_status_success) return
        call flatten_real(x,src)
        allocate(dst(size(y)))
        call map_lanes(src,dst,shape(x),a,job,status)
        if (status == resample_status_success) call scatter_real(y,dst)
    end subroutine apply_rr

    recursive subroutine apply_rc(x, y, axis, default_axis, job, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: axis !! processing axis
        integer, intent(in) :: default_axis !! default processing axis
        type(multirate_job), intent(in) :: job !! transform arguments
        integer, intent(out) :: status !! zero on success
        complex(dp), allocatable :: src(:), dst(:)
        integer :: a
        call check_shapes(shape(x),shape(y),axis,default_axis,a,status)
        if (status /= resample_status_success) return
        call flatten_real(x,src)
        allocate(dst(size(y)))
        call map_lanes(src,dst,shape(x),a,job,status)
        if (status == resample_status_success) call scatter_complex(y,dst)
    end subroutine apply_rc

    recursive subroutine apply_cc(x, y, axis, default_axis, job, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: axis !! processing axis
        integer, intent(in) :: default_axis !! default processing axis
        type(multirate_job), intent(in) :: job !! transform arguments
        integer, intent(out) :: status !! zero on success
        complex(dp), allocatable :: src(:), dst(:)
        integer :: a
        call check_shapes(shape(x),shape(y),axis,default_axis,a,status)
        if (status /= resample_status_success) return
        call flatten_complex(x,src)
        allocate(dst(size(y)))
        call map_lanes(src,dst,shape(x),a,job,status)
        if (status == resample_status_success) call scatter_complex(y,dst)
    end subroutine apply_cc

    recursive subroutine resample_into_real(x, y, num, window, t, output_times, axis, status, frequency_window, window_function, &
            window_parameter, window_parameter2, window_coefficients)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or 1 when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nx = dims(ax); supplied FFT-bin weights contain nx entries.
        !! ncoeff = size(window_coefficients) >= 1 when supplied.
        !! nt = size(t) >= 2 when supplied; only its first two time coordinates are used.
        !! ntimes = num when t is present, otherwise zero, on successful completion.
        !! num is positive; ny = num.
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        real(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: num !! desired output length along axis
        character(*), intent(in), optional :: window !! spectral taper
        real(dp), intent(in), optional :: t(:) !! shape (nt); original sample-time coordinates
        real(dp), allocatable, intent(out), optional :: output_times(:) !! shape (ntimes); allocated resampled time coordinates
        integer, intent(in), optional :: axis !! one-based or negative axis; default 1
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: frequency_window(:) !! shape (nx); FFT-bin multipliers
        procedure(real_frequency_window_callback), optional :: window_function !! map FFT frequencies to window weights
        real(dp), intent(in), optional :: window_parameter !! first named window shape parameter
        real(dp), intent(in), optional :: window_parameter2 !! second named window shape parameter
        real(dp), intent(in), optional :: window_coefficients(:) !! shape (ncoeff); general-cosine window weights
        type(multirate_job) :: job
        integer :: st, a
        job%method = 1
        job%real_input = .true.
        job%num = num
        if (present(window)) job%window = window
        if (present(window_parameter)) job%window_parameter = window_parameter
        if (present(window_parameter2)) job%window_parameter2 = window_parameter2
        if (present(window_coefficients)) job%window_coefficients = window_coefficients
        if (present(t)) job%t = t
        if (present(frequency_window)) job%frequency_window = frequency_window
        call check_shapes(shape(x),shape(y),axis,1,a,st)
        if (st == resample_status_success) then
            if (size(y,a) /= num) st = resample_status_invalid_input
        end if
        if (st == resample_status_success .and. present(window_function)) then
            if (present(window) .or. present(frequency_window)) then
                st = resample_status_invalid_input
            else
                call evaluate_real_frequency_window(size(x,a),window_function,job%frequency_window,st)
            end if
        end if
        if (st == resample_status_success) call apply_rr(x,y,axis,1,job,st)
        if (present(output_times)) then
            allocate(output_times(0))
            if (st == fourier_resample_status_success .and. present(t)) then
                deallocate(output_times)
                allocate(output_times(num))
                block
                    integer :: j, a
                    a = 1
                    if (present(axis)) a = axis
                    if (a < 0) a = a + rank(x) + 1
                    do j = 1, num
                        output_times(j) = t(1) + (t(2)-t(1))* &
                            real(size(x,a),dp)/real(num,dp)*real(j-1,dp)
                    end do
                end block
            end if
        end if
        if (present(status)) status = st
    end subroutine resample_into_real

    recursive subroutine resample_into_complex(x, y, num, window, t, output_times, domain, axis, status, &
            frequency_window, complex_window, window_function, complex_window_function, &
            window_parameter, window_parameter2, window_coefficients)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or 1 when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nx = dims(ax); supplied FFT-bin weights contain nx entries.
        !! ncoeff = size(window_coefficients) >= 1 when supplied.
        !! nt = size(t) >= 2 when supplied; only its first two time coordinates are used.
        !! ntimes = num when t is present, otherwise zero, on successful completion.
        !! num is positive; ny = num.
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: num !! desired output length along axis
        character(*), intent(in), optional :: window !! spectral taper
        real(dp), intent(in), optional :: t(:) !! shape (nt); original sample-time coordinates
        real(dp), allocatable, intent(out), optional :: output_times(:) !! shape (ntimes); allocated resampled time coordinates
        character(*), intent(in), optional :: domain !! time or freq
        integer, intent(in), optional :: axis !! one-based or negative axis; default 1
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: frequency_window(:) !! shape (nx); real FFT-order bin weights
        complex(dp), intent(in), optional :: complex_window(:) !! shape (nx); FFT-bin multipliers
        procedure(real_frequency_window_callback), optional :: window_function !! map FFT frequencies to window weights
        procedure(complex_frequency_window_callback), optional :: complex_window_function !! map FFT frequencies to window weights
        real(dp), intent(in), optional :: window_parameter !! first named window shape parameter
        real(dp), intent(in), optional :: window_parameter2 !! second named window shape parameter
        real(dp), intent(in), optional :: window_coefficients(:) !! shape (ncoeff); general-cosine window weights
        type(multirate_job) :: job
        integer :: st, a
        job%method = 1
        job%num = num
        if (present(window)) job%window = window
        if (present(window_parameter)) job%window_parameter = window_parameter
        if (present(window_parameter2)) job%window_parameter2 = window_parameter2
        if (present(window_coefficients)) job%window_coefficients = window_coefficients
        if (present(t)) job%t = t
        if (present(frequency_window)) job%frequency_window = frequency_window
        if (present(domain)) job%domain = domain
        if (present(complex_window)) job%complex_window = complex_window
        call check_shapes(shape(x),shape(y),axis,1,a,st)
        if (st == resample_status_success) then
            if (size(y,a) /= num) st = resample_status_invalid_input
        end if
        if (st == resample_status_success .and. present(window_function)) then
            if (present(window) .or. present(frequency_window) .or. &
                present(complex_window) .or. present(complex_window_function)) then
                st = resample_status_invalid_input
            else
                call evaluate_real_frequency_window(size(x,a),window_function,job%frequency_window,st)
            end if
        else if (st == resample_status_success .and. present(complex_window_function)) then
            if (present(window) .or. present(frequency_window) .or. present(complex_window)) then
                st = resample_status_invalid_input
            else
                call evaluate_complex_frequency_window(size(x,a),complex_window_function,job%complex_window,st)
            end if
        end if
        if (st == resample_status_success) call apply_cc(x,y,axis,1,job,st)
        if (present(output_times)) then
            allocate(output_times(0))
            if (st == fourier_resample_status_success .and. present(t)) then
                deallocate(output_times)
                allocate(output_times(num))
                block
                    integer :: j, a
                    a = 1
                    if (present(axis)) a = axis
                    if (a < 0) a = a + rank(x) + 1
                    do j = 1, num
                        output_times(j) = t(1) + (t(2)-t(1))* &
                            real(size(x,a),dp)/real(num,dp)*real(j-1,dp)
                    end do
                end block
            end if
        end if
        if (present(status)) status = st
    end subroutine resample_into_complex

    recursive subroutine poly_into_rr(x, y, up, down, taps, window, beta, padtype, cval, axis, status, &
            window_parameter, window_parameter2, window_coefficients)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or 1 when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! ntaps = size(taps) >= 1 when supplied.
        !! ncoeff = size(window_coefficients) >= 1 when supplied.
        !! up and down are positive; ny = ceiling(dims(ax)*up/down).
        !! Custom taps exclude window_parameter, window_parameter2 and window_coefficients.
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        real(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: up !! upsampling factor
        integer, intent(in) :: down !! downsampling factor
        real(dp), intent(in), optional :: taps(:) !! shape (ntaps); custom FIR coefficients
        character(*), intent(in), optional :: window !! FIR window
        real(dp), intent(in), optional :: beta !! Kaiser beta
        character(*), intent(in), optional :: padtype !! padding mode
        real(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default first axis
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: window_parameter !! first window shape parameter
        real(dp), intent(in), optional :: window_parameter2 !! second window shape parameter
        real(dp), intent(in), optional :: window_coefficients(:) !! shape (ncoeff); general-cosine window weights
        type(multirate_job) :: job
        integer :: st
        job%method = 2
        job%up = up
        job%down = down
        if (present(taps)) job%taps_real = taps
        if (present(window)) job%window = window
        if (present(beta)) job%beta = beta
        if (present(window_parameter)) job%window_parameter = window_parameter
        if (present(window_parameter2)) job%window_parameter2 = window_parameter2
        if (present(window_coefficients)) job%window_coefficients = window_coefficients
        if (present(padtype)) job%padtype = padtype
        if (present(cval)) then
            job%has_cval = .true.
            job%cval = cmplx(cval,0.0_dp,dp)
        end if
        call apply_rr(x,y,axis,1,job,st)
        if (present(status)) status = st
    end subroutine poly_into_rr

    recursive subroutine poly_into_cc(x, y, up, down, taps, window, beta, padtype, cval, axis, status, &
            window_parameter, window_parameter2, window_coefficients)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or 1 when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! ntaps = size(taps) >= 1 when supplied.
        !! ncoeff = size(window_coefficients) >= 1 when supplied.
        !! up and down are positive; ny = ceiling(dims(ax)*up/down).
        !! Custom taps exclude window_parameter, window_parameter2 and window_coefficients.
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: up !! upsampling factor
        integer, intent(in) :: down !! downsampling factor
        real(dp), intent(in), optional :: taps(:) !! shape (ntaps); custom FIR coefficients
        character(*), intent(in), optional :: window !! FIR window
        real(dp), intent(in), optional :: beta !! Kaiser beta
        character(*), intent(in), optional :: padtype !! padding mode
        complex(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default first axis
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: window_parameter !! first window shape parameter
        real(dp), intent(in), optional :: window_parameter2 !! second window shape parameter
        real(dp), intent(in), optional :: window_coefficients(:) !! shape (ncoeff); general-cosine window weights
        type(multirate_job) :: job
        integer :: st
        job%method = 2
        job%up = up
        job%down = down
        if (present(taps)) job%taps_real = taps
        if (present(window)) job%window = window
        if (present(beta)) job%beta = beta
        if (present(window_parameter)) job%window_parameter = window_parameter
        if (present(window_parameter2)) job%window_parameter2 = window_parameter2
        if (present(window_coefficients)) job%window_coefficients = window_coefficients
        if (present(padtype)) job%padtype = padtype
        if (present(cval)) then
            job%has_cval = .true.
            job%cval = cval
        end if
        call apply_cc(x,y,axis,1,job,st)
        if (present(status)) status = st
    end subroutine poly_into_cc

    recursive subroutine poly_into_rc(x, y, up, down, taps, window, beta, padtype, cval, axis, status, &
            window_parameter, window_parameter2, window_coefficients)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or 1 when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! ntaps = size(taps) >= 1 when supplied.
        !! ncoeff = size(window_coefficients) >= 1 when supplied.
        !! up and down are positive; ny = ceiling(dims(ax)*up/down).
        !! Custom taps exclude window_parameter, window_parameter2 and window_coefficients.
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: up !! upsampling factor
        integer, intent(in) :: down !! downsampling factor
        complex(dp), intent(in) :: taps(:) !! shape (ntaps); custom FIR coefficients
        character(*), intent(in), optional :: window !! FIR window
        real(dp), intent(in), optional :: beta !! Kaiser beta
        character(*), intent(in), optional :: padtype !! padding mode
        complex(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default first axis
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: window_parameter !! first window shape parameter
        real(dp), intent(in), optional :: window_parameter2 !! second window shape parameter
        real(dp), intent(in), optional :: window_coefficients(:) !! shape (ncoeff); general-cosine window weights
        type(multirate_job) :: job
        integer :: st
        job%method = 2
        job%up = up
        job%down = down
        job%taps_complex = taps
        if (present(window)) job%window = window
        if (present(beta)) job%beta = beta
        if (present(window_parameter)) job%window_parameter = window_parameter
        if (present(window_parameter2)) job%window_parameter2 = window_parameter2
        if (present(window_coefficients)) job%window_coefficients = window_coefficients
        if (present(padtype)) job%padtype = padtype
        if (present(cval)) then
            job%has_cval = .true.
            job%cval = cval
        end if
        call apply_rc(x,y,axis,1,job,st)
        if (present(status)) status = st
    end subroutine poly_into_rc

    recursive subroutine poly_into_cr(x, y, up, down, taps, window, beta, padtype, cval, axis, status, &
            window_parameter, window_parameter2, window_coefficients)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or 1 when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! ntaps = size(taps) >= 1 when supplied.
        !! ncoeff = size(window_coefficients) >= 1 when supplied.
        !! up and down are positive; ny = ceiling(dims(ax)*up/down).
        !! Custom taps exclude window_parameter, window_parameter2 and window_coefficients.
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: up !! upsampling factor
        integer, intent(in) :: down !! downsampling factor
        complex(dp), intent(in) :: taps(:) !! shape (ntaps); custom FIR coefficients
        character(*), intent(in), optional :: window !! FIR window
        real(dp), intent(in), optional :: beta !! Kaiser beta
        character(*), intent(in), optional :: padtype !! padding mode
        complex(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default first axis
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: window_parameter !! first window shape parameter
        real(dp), intent(in), optional :: window_parameter2 !! second window shape parameter
        real(dp), intent(in), optional :: window_coefficients(:) !! shape (ncoeff); general-cosine window weights
        type(multirate_job) :: job
        integer :: st
        job%method = 2
        job%up = up
        job%down = down
        job%taps_complex = taps
        if (present(window)) job%window = window
        if (present(beta)) job%beta = beta
        if (present(window_parameter)) job%window_parameter = window_parameter
        if (present(window_parameter2)) job%window_parameter2 = window_parameter2
        if (present(window_coefficients)) job%window_coefficients = window_coefficients
        if (present(padtype)) job%padtype = padtype
        if (present(cval)) then
            job%has_cval = .true.
            job%cval = cval
        end if
        call apply_cc(x,y,axis,1,job,st)
        if (present(status)) status = st
    end subroutine poly_into_cr

    recursive subroutine upfirdn_into_rr(h, x, y, up, down, mode, cval, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nh = size(h) >= 1.
        !! u and d are the positive up/down factors, default one.
        !! ny = floor(((dims(ax)-1)*u+nh-1)/d)+1.
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: h(:) !! shape (nh); FIR coefficients in increasing lag order
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        real(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: up !! upsampling factor
        integer, intent(in), optional :: down !! downsampling factor
        character(*), intent(in), optional :: mode !! padding mode
        real(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st
        job%method = 3
        job%taps_real = h
        if (present(up)) job%up = up
        if (present(down)) job%down = down
        if (present(mode)) job%mode = mode
        if (present(cval)) job%cval = cmplx(cval,0.0_dp,dp)
        call apply_rr(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine upfirdn_into_rr

    recursive subroutine upfirdn_into_rc(h, x, y, up, down, mode, cval, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nh = size(h) >= 1.
        !! u and d are the positive up/down factors, default one.
        !! ny = floor(((dims(ax)-1)*u+nh-1)/d)+1.
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: h(:) !! shape (nh); FIR coefficients in increasing lag order
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: up !! upsampling factor
        integer, intent(in), optional :: down !! downsampling factor
        character(*), intent(in), optional :: mode !! padding mode
        complex(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st
        job%method = 3
        job%taps_real = h
        if (present(up)) job%up = up
        if (present(down)) job%down = down
        if (present(mode)) job%mode = mode
        if (present(cval)) job%cval = cval
        call apply_cc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine upfirdn_into_rc

    recursive subroutine upfirdn_into_cr(h, x, y, up, down, mode, cval, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nh = size(h) >= 1.
        !! u and d are the positive up/down factors, default one.
        !! ny = floor(((dims(ax)-1)*u+nh-1)/d)+1.
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: h(:) !! shape (nh); FIR coefficients in increasing lag order
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: up !! upsampling factor
        integer, intent(in), optional :: down !! downsampling factor
        character(*), intent(in), optional :: mode !! padding mode
        complex(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st
        job%method = 3
        job%taps_complex = h
        if (present(up)) job%up = up
        if (present(down)) job%down = down
        if (present(mode)) job%mode = mode
        if (present(cval)) job%cval = cval
        call apply_rc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine upfirdn_into_cr

    recursive subroutine upfirdn_into_cc(h, x, y, up, down, mode, cval, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nh = size(h) >= 1.
        !! u and d are the positive up/down factors, default one.
        !! ny = floor(((dims(ax)-1)*u+nh-1)/d)+1.
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: h(:) !! shape (nh); FIR coefficients in increasing lag order
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in), optional :: up !! upsampling factor
        integer, intent(in), optional :: down !! downsampling factor
        character(*), intent(in), optional :: mode !! padding mode
        complex(dp), intent(in), optional :: cval !! constant padding
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st
        job%method = 3
        job%taps_complex = h
        if (present(up)) job%up = up
        if (present(down)) job%down = down
        if (present(mode)) job%mode = mode
        if (present(cval)) job%cval = cval
        call apply_cc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine upfirdn_into_cc

    recursive subroutine decimate_into_real(x, y, q, n, ftype, zero_phase, axis, status, taps, sos, b, a)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! ntaps = size(taps) >= 1 when supplied.
        !! nb = size(b) >= 1 when supplied.
        !! na = size(a) >= 1 when supplied.
        !! nsections = size(sos,1) >= 1; column 4 contains unit leading denominator coefficients.
        !! The b/a pair, FIR taps and SOS forms are alternatives; b and a occur together.
        !! q is positive; ny = ceiling(dims(ax)/q).
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        real(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: q !! downsampling factor
        integer, intent(in), optional :: n !! filter order
        character(*), intent(in), optional :: ftype !! fir or iir
        logical, intent(in), optional :: zero_phase !! filtering phase
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: taps(:) !! shape (ntaps); custom FIR coefficients
        real(dp), intent(in), optional :: sos(:,:) !! shape (nsections,6); second-order section coefficients
        real(dp), intent(in), optional :: b(:) !! shape (nb); numerator coefficients, ascending lag
        real(dp), intent(in), optional :: a(:) !! shape (na); denominator coefficients, leading value nonzero
        type(multirate_job) :: job
        integer :: st
        job%method = 4
        job%down = q
        if (present(n)) job%n = n
        if (present(ftype)) job%ftype = ftype
        if (present(zero_phase)) job%zero_phase = zero_phase
        if (present(taps)) job%taps_real = taps
        if (present(sos)) job%sos_real = sos
        if (present(b)) job%numerator = cmplx(b,0.0_dp,dp)
        if (present(a)) job%denominator = cmplx(a,0.0_dp,dp)
        call apply_rr(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine decimate_into_real

    recursive subroutine decimate_into_complex(x, y, q, n, ftype, zero_phase, axis, status, taps, sos, b, a)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! ntaps = size(taps) >= 1 when supplied.
        !! nb = size(b) >= 1 when supplied.
        !! na = size(a) >= 1 when supplied.
        !! nsections = size(sos,1) >= 1; column 4 contains unit leading denominator coefficients.
        !! The b/a pair, FIR taps and SOS forms are alternatives; b and a occur together.
        !! q is positive; ny = ceiling(dims(ax)/q).
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: q !! downsampling factor
        integer, intent(in), optional :: n !! filter order
        character(*), intent(in), optional :: ftype !! fir or iir
        logical, intent(in), optional :: zero_phase !! filtering phase
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        real(dp), intent(in), optional :: taps(:) !! shape (ntaps); custom FIR coefficients
        real(dp), intent(in), optional :: sos(:,:) !! shape (nsections,6); second-order section coefficients
        complex(dp), intent(in), optional :: b(:) !! shape (nb); numerator coefficients, ascending lag
        complex(dp), intent(in), optional :: a(:) !! shape (na); denominator coefficients, leading value nonzero
        type(multirate_job) :: job
        integer :: st
        job%method = 4
        job%down = q
        if (present(n)) job%n = n
        if (present(ftype)) job%ftype = ftype
        if (present(zero_phase)) job%zero_phase = zero_phase
        if (present(taps)) job%taps_real = taps
        if (present(sos)) job%sos_real = sos
        if (present(b)) job%numerator = b
        if (present(a)) job%denominator = a
        call apply_cc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine decimate_into_complex
    recursive subroutine decimate_into_real_complex_tf(x, y, q, b, a, zero_phase, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nb = size(b) >= 1 when supplied.
        !! na = size(a) >= 1 when supplied.
        !! The b/a pair, FIR taps and SOS forms are alternatives; b and a occur together.
        !! q is positive; ny = ceiling(dims(ax)/q).
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: q !! positive decimation factor
        complex(dp), intent(in) :: b(:) !! shape (nb); numerator coefficients, ascending lag
        complex(dp), intent(in) :: a(:) !! shape (na); denominator coefficients, leading value nonzero
        logical, intent(in), optional :: zero_phase !! default true
        integer, intent(in), optional :: axis !! default last axis
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st
        job%method = 4
        job%down = q
        job%numerator = b
        job%denominator = a
        if (present(zero_phase)) job%zero_phase = zero_phase
        call apply_rc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine decimate_into_real_complex_tf

    recursive subroutine decimate_into_complex_sos(x, y, q, sos, zero_phase, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nsections = size(sos,1) >= 1; column 4 contains unit leading denominator coefficients.
        !! q is positive; ny = ceiling(dims(ax)/q).
        !! The output shape equals dims with extent ax replaced by ny.
        complex(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: q !! positive decimation factor
        complex(dp), intent(in) :: sos(:,:) !! shape (nsections,6); second-order section coefficients
        logical, intent(in), optional :: zero_phase !! forward-backward filtering (default true)
        integer, intent(in), optional :: axis !! selected axis (default last)
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st

        job%method = 4
        job%down = q
        job%sos_complex = sos
        if (present(zero_phase)) job%zero_phase = zero_phase
        call apply_cc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine decimate_into_complex_sos

    recursive subroutine decimate_into_real_complex_sos(x, y, q, sos, zero_phase, axis, status)
        !! dims = shape(x); r = rank(x) in 1..15.
        !! ax is axis normalized to 1..r, or r when absent.
        !! Input extents are positive. Output extents match input extents outside the processed axis.
        !! outdims = shape(y) has rank r and the required processed-axis output length.
        !! nsections = size(sos,1) >= 1; column 4 contains unit leading denominator coefficients.
        !! q is positive; ny = ceiling(dims(ax)/q).
        !! The output shape equals dims with extent ax replaced by ny.
        real(dp), intent(in) :: x(..) !! shape (dims); input samples
        complex(dp), intent(inout) :: y(..) !! shape (outdims); caller-owned output samples
        integer, intent(in) :: q !! positive decimation factor
        complex(dp), intent(in) :: sos(:,:) !! shape (nsections,6); second-order section coefficients
        logical, intent(in), optional :: zero_phase !! forward-backward filtering (default true)
        integer, intent(in), optional :: axis !! selected axis (default last)
        integer, intent(out), optional :: status !! zero on success
        type(multirate_job) :: job
        integer :: st

        job%method = 4
        job%down = q
        job%sos_complex = sos
        if (present(zero_phase)) job%zero_phase = zero_phase
        call apply_rc(x,y,axis,-1,job,st)
        if (present(status)) status = st
    end subroutine decimate_into_real_complex_sos

end module scifort_signal_multirate_nd_into
