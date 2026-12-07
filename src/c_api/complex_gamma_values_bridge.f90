! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_gamma_values_bridge
    !! Checked complex transport; native numerical kernels are unchanged.
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_gamma_family, only : native_gamma => gamma
    use scifort_gamma_family, only : native_loggamma => loggamma
    use scifort_gamma_family, only : native_rgamma => rgamma
    implicit none
    private
    public :: values_gamma
    public :: values_gamma_array
    public :: values_loggamma
    public :: values_loggamma_array
    public :: values_rgamma
    public :: values_rgamma_array
contains

    pure subroutine values_gamma(z, value, status)
        !! Evaluate complex Gamma with native poles and overflow behavior.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        !! Finite nonreal points require abs(real(z)) <= 1e6 at the ABI.
        !! This guards the native default-integer recurrence shift conversion.
        complex(dp), intent(in) :: z(:) !! shape (one); complex point; finite nonreal inputs require abs(real(z))<=1e6
        complex(dp), intent(out) :: value(:) !! shape (one); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        if (any(ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z)) .and. &
                aimag(z) /= 0.0_dp .and. abs(real(z,dp)) > 1.0e6_dp)) return
        value(1) = native_gamma(z(1))
        status = 0
    end subroutine values_gamma

    pure subroutine values_gamma_array(z, value, status)
        !! Evaluate complex Gamma with native poles and overflow behavior.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! Finite nonreal points require abs(real(z)) <= 1e6 at the ABI.
        !! This guards the native default-integer recurrence shift conversion.
        complex(dp), intent(in) :: z(:) !! shape (count); complex point; finite nonreal inputs require abs(real(z))<=1e6
        complex(dp), intent(out) :: value(:) !! shape (count); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        if (any(ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z)) .and. &
                aimag(z) /= 0.0_dp .and. abs(real(z,dp)) > 1.0e6_dp)) return
        do i = 1, size(z)
            value(i) = native_gamma(z(i))
        end do
        status = 0
    end subroutine values_gamma_array

    pure subroutine values_loggamma(z, value, status)
        !! Evaluate complex log Gamma on its native negative-real-axis cut.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        !! Finite nonreal points require abs(real(z)) <= 1e6 at the ABI.
        !! This guards the native default-integer recurrence shift conversion.
        complex(dp), intent(in) :: z(:) !! shape (one); complex point; finite nonreal inputs require abs(real(z))<=1e6
        complex(dp), intent(out) :: value(:) !! shape (one); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        if (any(ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z)) .and. &
                aimag(z) /= 0.0_dp .and. abs(real(z,dp)) > 1.0e6_dp)) return
        value(1) = native_loggamma(z(1))
        status = 0
    end subroutine values_loggamma

    pure subroutine values_loggamma_array(z, value, status)
        !! Evaluate complex log Gamma on its native negative-real-axis cut.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! Finite nonreal points require abs(real(z)) <= 1e6 at the ABI.
        !! This guards the native default-integer recurrence shift conversion.
        complex(dp), intent(in) :: z(:) !! shape (count); complex point; finite nonreal inputs require abs(real(z))<=1e6
        complex(dp), intent(out) :: value(:) !! shape (count); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        if (any(ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z)) .and. &
                aimag(z) /= 0.0_dp .and. abs(real(z,dp)) > 1.0e6_dp)) return
        do i = 1, size(z)
            value(i) = native_loggamma(z(i))
        end do
        status = 0
    end subroutine values_loggamma_array

    pure subroutine values_rgamma(z, value, status)
        !! Evaluate the entire reciprocal Gamma function.
        !! @dimension one = size(z)
        !! @require one >= 1
        !! Single-point transport requires one = 1.
        !! Finite nonreal points require abs(real(z)) <= 1e6 at the ABI.
        !! This guards the native default-integer recurrence shift conversion.
        complex(dp), intent(in) :: z(:) !! shape (one); complex point; finite nonreal inputs require abs(real(z))<=1e6
        complex(dp), intent(out) :: value(:) !! shape (one); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range

        status = 1
        if (size(z) /= 1 .or. size(value) /= 1) return
        if (any(ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z)) .and. &
                aimag(z) /= 0.0_dp .and. abs(real(z,dp)) > 1.0e6_dp)) return
        value(1) = native_rgamma(z(1))
        status = 0
    end subroutine values_rgamma

    pure subroutine values_rgamma_array(z, value, status)
        !! Evaluate the entire reciprocal Gamma function.
        !! @dimension count = size(z)
        !! @require count >= 0
        !! Finite nonreal points require abs(real(z)) <= 1e6 at the ABI.
        !! This guards the native default-integer recurrence shift conversion.
        complex(dp), intent(in) :: z(:) !! shape (count); complex point; finite nonreal inputs require abs(real(z))<=1e6
        complex(dp), intent(out) :: value(:) !! shape (count); native complex result; numerical NaNs and infinities are retained
        integer, intent(out) :: status !! 0 valid call including numerical NaNs; 1 invalid shape or ABI range
        integer :: i

        status = 1
        if (size(value) /= size(z)) return
        if (any(ieee_is_finite(real(z,dp)) .and. ieee_is_finite(aimag(z)) .and. &
                aimag(z) /= 0.0_dp .and. abs(real(z,dp)) > 1.0e6_dp)) return
        do i = 1, size(z)
            value(i) = native_rgamma(z(i))
        end do
        status = 0
    end subroutine values_rgamma_array

end module scifort_complex_gamma_values_bridge
