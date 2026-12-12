! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
!
! Independent least-squares trend removal on real and complex arrays.
module scifort_signal_detrend
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_kinds, only : dp
    implicit none
    private

    integer, parameter, public :: detrend_status_success = 0
    integer, parameter, public :: detrend_status_invalid_input = 1
    interface detrend
        module procedure detrend_real_1d, detrend_complex_1d
        module procedure detrend_real_2d, detrend_complex_2d
        module procedure detrend_real_3d, detrend_complex_3d
    end interface
    public :: detrend

contains

    recursive function detrend_real_1d(x, kind, breaks, status) result(y)
        !! dims = shape(x); r = 1.
        !! ax = 1 for a vector; two-axis Hilbert transforms use the selected axis pair.
        !! All extents may be zero; breakpoints are ignored for constant detrending.
        !! nbreaks = size(breaks) >= 0 when present; linear segment starts lie in 1..dims(ax)+1.
        !! The allocated result has exactly the input shape.
        real(dp), intent(in) :: x(:) !! shape (dims); input samples
        character(len=*), intent(in), optional :: kind !! 'linear' (default) or 'constant'
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based linear segment starts
        integer, intent(out), optional :: status !! zero if valid, one otherwise
        real(dp), allocatable :: y(:)

        integer :: n, i, j, k, a, b, m, nbreak, item
        integer, allocatable :: cuts(:)
        real(dp) :: avg, slope, center, denom, numerator
        logical :: linear

        n = size(x)
        allocate(y(n))
        y = ieee_value(0.0_dp, ieee_quiet_nan)
        if (present(status)) status = detrend_status_invalid_input
        if (any(.not. ieee_is_finite(x))) return
        linear = .true.
        if (present(kind)) then
            select case (kind)
            case ('linear')
                linear = .true.
            case ('constant')
                linear = .false.
            case default
                return
            end select
        end if
        if (.not. linear) then
            y = x
            if (n > 0) y = x - sum(x) / real(n, dp)
            if (present(status)) status = detrend_status_success
            return
        end if
        nbreak = 0
        if (present(breaks)) nbreak = size(breaks)
        allocate(cuts(nbreak + 2))
        cuts(1) = 1
        cuts(2) = n + 1
        if (present(breaks)) then
            do i = 1, nbreak
                if (breaks(i) < 1 .or. breaks(i) > n + 1) return
                cuts(i + 2) = breaks(i)
            end do
        end if
        ! Stable insertion sort; breakpoints are normally a short list.
        do i = 2, size(cuts)
            item = cuts(i)
            j = i - 1
            do while (j >= 1)
                if (cuts(j) <= item) exit
                cuts(j + 1) = cuts(j)
                j = j - 1
            end do
            cuts(j + 1) = item
        end do
        do k = 1, size(cuts) - 1
            a = cuts(k)
            b = cuts(k + 1) - 1
            m = b - a + 1
            if (m < 1) cycle
            avg = sum(x(a:b)) / real(m, dp)
            center = 0.5_dp * real(m + 1, dp)
            numerator = 0.0_dp
            denom = 0.0_dp
            do i = 1, m
                slope = real(i, dp) - center
                numerator = numerator + slope * (x(a + i - 1) - avg)
                denom = denom + slope * slope
            end do
            slope = 0.0_dp
            if (denom > 0.0_dp) slope = numerator / denom
            do i = 1, m
                y(a + i - 1) = x(a + i - 1) - (avg + slope * (real(i, dp) - center))
            end do
        end do
        if (present(status)) status = detrend_status_success
    end function detrend_real_1d


    ! Breakpoint conventions are intentionally one-based, matching the
    ! original SciFort 1D interface. SciPy's zero-based bp needs +1.
    recursive logical function valid_options(n,kind,breaks) result(ok)
        !! n >= 0; nbreaks = size(breaks) >= 0 when supplied.
        !! Linear segment starts lie in 1..n+1; constant detrending ignores breakpoints.
        integer, intent(in) :: n !! length along the selected axis
        character(*), intent(in), optional :: kind !! linear or constant
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based segment starts
        logical :: linear

        ok = .true.
        linear = .true.
        if (present(kind)) then
            if (kind /= 'linear' .and. kind /= 'constant') ok = .false.
            linear = kind == 'linear'
        end if
        if (linear .and. present(breaks)) then
            if (any(breaks < 1) .or. any(breaks > n+1)) ok = .false.
        end if
    end function valid_options

    recursive function detrend_complex_1d(x,kind,breaks,status) result(y)
        !! dims = shape(x); r = 1.
        !! ax = 1 for a vector; two-axis Hilbert transforms use the selected axis pair.
        !! All extents may be zero; breakpoints are ignored for constant detrending.
        !! nbreaks = size(breaks) >= 0 when present; linear segment starts lie in 1..dims(ax)+1.
        !! The allocated result has exactly the input shape.
        complex(dp), intent(in) :: x(:) !! shape (dims); input samples
        character(*), intent(in), optional :: kind !! linear or constant
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based linear segment starts
        integer, intent(out), optional :: status !! zero on success
        complex(dp), allocatable :: y(:)
        real(dp), allocatable :: yr(:), yi(:)
        integer :: ierr

        allocate(y(size(x)))
        y = cmplx(ieee_value(0.0_dp,ieee_quiet_nan), &
            ieee_value(0.0_dp,ieee_quiet_nan),dp)
        if (present(status)) status = detrend_status_invalid_input
        if (.not. all(ieee_is_finite(real(x,dp)))) return
        if (.not. all(ieee_is_finite(aimag(x)))) return
        ! Preserve absence at the allocated-result call boundary.
        if (present(breaks)) then
            yr = detrend_real_1d( &
                x=real(x, dp), &
                kind=kind, &
                breaks=breaks, &
                status=ierr)
        else
            yr = detrend_real_1d( &
                x=real(x, dp), &
                kind=kind, &
                status=ierr)
        end if
        if (ierr /= detrend_status_success) return
        ! Preserve absence at the allocated-result call boundary.
        if (present(breaks)) then
            yi = detrend_real_1d( &
                x=aimag(x), &
                kind=kind, &
                breaks=breaks, &
                status=ierr)
        else
            yi = detrend_real_1d( &
                x=aimag(x), &
                kind=kind, &
                status=ierr)
        end if
        if (ierr /= detrend_status_success) return
        y = cmplx(yr,yi,dp)
        if (present(status)) status = detrend_status_success
    end function detrend_complex_1d


    recursive function detrend_real_2d(x,kind,breaks,axis,status) result(y)
        !! dims = shape(x); r = 2.
        !! ax is axis normalized to 1..r, or r when absent.
        !! All extents may be zero; breakpoints are ignored for constant detrending.
        !! nbreaks = size(breaks) >= 0 when present; linear segment starts lie in 1..dims(ax)+1.
        !! The allocated result has exactly the input shape.
        real(dp), intent(in) :: x(:,:) !! shape (dims); input samples
        character(*), intent(in), optional :: kind !! linear (default) or constant
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based linear segment starts
        integer, intent(in), optional :: axis !! one-based axis, default 2
        integer, intent(out), optional :: status !! zero on success
        real(dp), allocatable :: y(:,:)
        integer :: dim, i,j

        allocate(y, mold=x)
        y = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = detrend_status_invalid_input
        dim = 2
        if (present(axis)) dim = axis
        if (dim < 1 .or. dim > 2) return
        if (.not. valid_options(size(x,dim),kind,breaks)) return
        if (.not. all(ieee_is_finite(x))) return
        select case (dim)
        case (1)
            do j = 1, size(x,2)
                ! Preserve absence at the allocated-result call boundary.
                if (present(breaks)) then
                    y(:, j) = detrend_real_1d( &
                        x=x(:, j), &
                        kind=kind, &
                        breaks=breaks)
                else
                    y(:, j) = detrend_real_1d( &
                        x=x(:, j), &
                        kind=kind)
                end if
            end do
        case (2)
            do i = 1, size(x,1)
                ! Preserve absence at the allocated-result call boundary.
                if (present(breaks)) then
                    y(i, :) = detrend_real_1d( &
                        x=x(i, :), &
                        kind=kind, &
                        breaks=breaks)
                else
                    y(i, :) = detrend_real_1d( &
                        x=x(i, :), &
                        kind=kind)
                end if
            end do
        end select
        if (present(status)) status = detrend_status_success
    end function detrend_real_2d

    recursive function detrend_complex_2d(x,kind,breaks,axis,status) result(y)
        !! dims = shape(x); r = 2.
        !! ax is axis normalized to 1..r, or r when absent.
        !! All extents may be zero; breakpoints are ignored for constant detrending.
        !! nbreaks = size(breaks) >= 0 when present; linear segment starts lie in 1..dims(ax)+1.
        !! The allocated result has exactly the input shape.
        complex(dp), intent(in) :: x(:,:) !! shape (dims); input samples
        character(*), intent(in), optional :: kind !! linear (default) or constant
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based linear segment starts
        integer, intent(in), optional :: axis !! one-based axis, default 2
        integer, intent(out), optional :: status !! zero on success
        complex(dp), allocatable :: y(:,:)
        integer :: dim, i,j

        allocate(y, mold=x)
        y = cmplx(ieee_value(0.0_dp,ieee_quiet_nan), &
            ieee_value(0.0_dp,ieee_quiet_nan),dp)
        if (present(status)) status = detrend_status_invalid_input
        dim = 2
        if (present(axis)) dim = axis
        if (dim < 1 .or. dim > 2) return
        if (.not. valid_options(size(x,dim),kind,breaks)) return
        if (.not. all(ieee_is_finite(real(x,dp)))) return
        if (.not. all(ieee_is_finite(aimag(x)))) return
        select case (dim)
        case (1)
            do j = 1, size(x,2)
                ! Preserve absence at the allocated-result call boundary.
                if (present(breaks)) then
                    y(:, j) = detrend_complex_1d( &
                        x=x(:, j), &
                        kind=kind, &
                        breaks=breaks)
                else
                    y(:, j) = detrend_complex_1d( &
                        x=x(:, j), &
                        kind=kind)
                end if
            end do
        case (2)
            do i = 1, size(x,1)
                ! Preserve absence at the allocated-result call boundary.
                if (present(breaks)) then
                    y(i, :) = detrend_complex_1d( &
                        x=x(i, :), &
                        kind=kind, &
                        breaks=breaks)
                else
                    y(i, :) = detrend_complex_1d( &
                        x=x(i, :), &
                        kind=kind)
                end if
            end do
        end select
        if (present(status)) status = detrend_status_success
    end function detrend_complex_2d

    recursive function detrend_real_3d(x,kind,breaks,axis,status) result(y)
        !! dims = shape(x); r = 3.
        !! ax is axis normalized to 1..r, or r when absent.
        !! All extents may be zero; breakpoints are ignored for constant detrending.
        !! nbreaks = size(breaks) >= 0 when present; linear segment starts lie in 1..dims(ax)+1.
        !! The allocated result has exactly the input shape.
        real(dp), intent(in) :: x(:,:,:) !! shape (dims); input samples
        character(*), intent(in), optional :: kind !! linear (default) or constant
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based linear segment starts
        integer, intent(in), optional :: axis !! one-based axis, default 3
        integer, intent(out), optional :: status !! zero on success
        real(dp), allocatable :: y(:,:,:)
        integer :: dim, i,j,k

        allocate(y, mold=x)
        y = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = detrend_status_invalid_input
        dim = 3
        if (present(axis)) dim = axis
        if (dim < 1 .or. dim > 3) return
        if (.not. valid_options(size(x,dim),kind,breaks)) return
        if (.not. all(ieee_is_finite(x))) return
        select case (dim)
        case (1)
            do k = 1, size(x,3)
                do j = 1, size(x,2)
                    ! Preserve absence at the allocated-result call boundary.
                    if (present(breaks)) then
                        y(:, j, k) = detrend_real_1d( &
                            x=x(:, j, k), &
                            kind=kind, &
                            breaks=breaks)
                    else
                        y(:, j, k) = detrend_real_1d( &
                            x=x(:, j, k), &
                            kind=kind)
                    end if
                end do
            end do
        case (2)
            do k = 1, size(x,3)
                do i = 1, size(x,1)
                    ! Preserve absence at the allocated-result call boundary.
                    if (present(breaks)) then
                        y(i, :, k) = detrend_real_1d( &
                            x=x(i, :, k), &
                            kind=kind, &
                            breaks=breaks)
                    else
                        y(i, :, k) = detrend_real_1d( &
                            x=x(i, :, k), &
                            kind=kind)
                    end if
                end do
            end do
        case (3)
            do j = 1, size(x,2)
                do i = 1, size(x,1)
                    ! Preserve absence at the allocated-result call boundary.
                    if (present(breaks)) then
                        y(i, j, :) = detrend_real_1d( &
                            x=x(i, j, :), &
                            kind=kind, &
                            breaks=breaks)
                    else
                        y(i, j, :) = detrend_real_1d( &
                            x=x(i, j, :), &
                            kind=kind)
                    end if
                end do
            end do
        end select
        if (present(status)) status = detrend_status_success
    end function detrend_real_3d

    recursive function detrend_complex_3d(x,kind,breaks,axis,status) result(y)
        !! dims = shape(x); r = 3.
        !! ax is axis normalized to 1..r, or r when absent.
        !! All extents may be zero; breakpoints are ignored for constant detrending.
        !! nbreaks = size(breaks) >= 0 when present; linear segment starts lie in 1..dims(ax)+1.
        !! The allocated result has exactly the input shape.
        complex(dp), intent(in) :: x(:,:,:) !! shape (dims); input samples
        character(*), intent(in), optional :: kind !! linear (default) or constant
        integer, intent(in), optional :: breaks(:) !! shape (nbreaks); one-based linear segment starts
        integer, intent(in), optional :: axis !! one-based axis, default 3
        integer, intent(out), optional :: status !! zero on success
        complex(dp), allocatable :: y(:,:,:)
        integer :: dim, i,j,k

        allocate(y, mold=x)
        y = cmplx(ieee_value(0.0_dp,ieee_quiet_nan), &
            ieee_value(0.0_dp,ieee_quiet_nan),dp)
        if (present(status)) status = detrend_status_invalid_input
        dim = 3
        if (present(axis)) dim = axis
        if (dim < 1 .or. dim > 3) return
        if (.not. valid_options(size(x,dim),kind,breaks)) return
        if (.not. all(ieee_is_finite(real(x,dp)))) return
        if (.not. all(ieee_is_finite(aimag(x)))) return
        select case (dim)
        case (1)
            do k = 1, size(x,3)
                do j = 1, size(x,2)
                    ! Preserve absence at the allocated-result call boundary.
                    if (present(breaks)) then
                        y(:, j, k) = detrend_complex_1d( &
                            x=x(:, j, k), &
                            kind=kind, &
                            breaks=breaks)
                    else
                        y(:, j, k) = detrend_complex_1d( &
                            x=x(:, j, k), &
                            kind=kind)
                    end if
                end do
            end do
        case (2)
            do k = 1, size(x,3)
                do i = 1, size(x,1)
                    ! Preserve absence at the allocated-result call boundary.
                    if (present(breaks)) then
                        y(i, :, k) = detrend_complex_1d( &
                            x=x(i, :, k), &
                            kind=kind, &
                            breaks=breaks)
                    else
                        y(i, :, k) = detrend_complex_1d( &
                            x=x(i, :, k), &
                            kind=kind)
                    end if
                end do
            end do
        case (3)
            do j = 1, size(x,2)
                do i = 1, size(x,1)
                    ! Preserve absence at the allocated-result call boundary.
                    if (present(breaks)) then
                        y(i, j, :) = detrend_complex_1d( &
                            x=x(i, j, :), &
                            kind=kind, &
                            breaks=breaks)
                    else
                        y(i, j, :) = detrend_complex_1d( &
                            x=x(i, j, :), &
                            kind=kind)
                    end if
                end do
            end do
        end select
        if (present(status)) status = detrend_status_success
    end function detrend_complex_3d

end module scifort_signal_detrend
