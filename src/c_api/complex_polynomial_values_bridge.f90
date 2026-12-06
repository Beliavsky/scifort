! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_complex_polynomial_values_bridge
    !! Checked scalar and paired-array transport for existing orthogonal polynomials.
    use scifort_kinds, only : dp
    use scifort_orthogonal_polynomials, only : &
        native_assoc_laguerre => assoc_laguerre, &
        native_eval_chebyc => eval_chebyc, &
        native_eval_chebys => eval_chebys, &
        native_eval_chebyt => eval_chebyt, &
        native_eval_chebyu => eval_chebyu, &
        native_eval_genlaguerre => eval_genlaguerre, &
        native_eval_gegenbauer => eval_gegenbauer, &
        native_eval_jacobi => eval_jacobi, &
        native_eval_laguerre => eval_laguerre, &
        native_eval_legendre => eval_legendre, &
        native_eval_sh_chebyt => eval_sh_chebyt, &
        native_eval_sh_chebyu => eval_sh_chebyu, &
        native_eval_sh_jacobi => eval_sh_jacobi, &
        native_eval_sh_legendre => eval_sh_legendre
    implicit none
    private
    public :: values_assoc_laguerre_array
    public :: values_eval_chebyc_array
    public :: values_eval_chebys_array
    public :: values_eval_chebyt_array
    public :: values_eval_chebyu_array
    public :: values_eval_genlaguerre_array
    public :: values_eval_gegenbauer_array
    public :: values_eval_jacobi_array
    public :: values_eval_laguerre_array
    public :: values_eval_legendre_array
    public :: values_eval_sh_chebyt_array
    public :: values_eval_sh_chebyu_array
    public :: values_eval_sh_jacobi_array
    public :: values_eval_sh_legendre_array
contains

    pure subroutine values_assoc_laguerre_array(x, n, k, value, status)
        !! Evaluate assoc_laguerre complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        real(dp), intent(in) :: k !! uniform associated-Laguerre parameter, > -1; Python default 0
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_assoc_laguerre(x, n, k)
        status = 0
    end subroutine values_assoc_laguerre_array

    pure subroutine values_eval_chebyc_array(n, x, value, status)
        !! Evaluate eval_chebyc complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_chebyc(n, x)
        status = 0
    end subroutine values_eval_chebyc_array

    pure subroutine values_eval_chebys_array(n, x, value, status)
        !! Evaluate eval_chebys complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_chebys(n, x)
        status = 0
    end subroutine values_eval_chebys_array

    pure subroutine values_eval_chebyt_array(n, x, value, status)
        !! Evaluate eval_chebyt complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_chebyt(n, x)
        status = 0
    end subroutine values_eval_chebyt_array

    pure subroutine values_eval_chebyu_array(n, x, value, status)
        !! Evaluate eval_chebyu complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_chebyu(n, x)
        status = 0
    end subroutine values_eval_chebyu_array

    pure subroutine values_eval_genlaguerre_array(n, alpha, x, value, status)
        !! Evaluate eval_genlaguerre complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        real(dp), intent(in) :: alpha(:) !! shape (count); Jacobi/Laguerre parameter > -1
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(alpha) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_genlaguerre(n, alpha, x)
        status = 0
    end subroutine values_eval_genlaguerre_array

    pure subroutine values_eval_gegenbauer_array(n, alpha, x, value, status)
        !! Evaluate eval_gegenbauer complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        real(dp), intent(in) :: alpha(:) !! shape (count); Gegenbauer parameter > -1/2
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(alpha) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_gegenbauer(n, alpha, x)
        status = 0
    end subroutine values_eval_gegenbauer_array

    pure subroutine values_eval_jacobi_array(n, alpha, beta, x, value, status)
        !! Evaluate eval_jacobi complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        real(dp), intent(in) :: alpha(:) !! shape (count); Jacobi/Laguerre parameter > -1
        real(dp), intent(in) :: beta(:) !! shape (count); Jacobi beta parameter, > -1
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(alpha) /= size(x)) return
        if (size(beta) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_jacobi(n, alpha, beta, x)
        status = 0
    end subroutine values_eval_jacobi_array

    pure subroutine values_eval_laguerre_array(n, x, value, status)
        !! Evaluate eval_laguerre complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_laguerre(n, x)
        status = 0
    end subroutine values_eval_laguerre_array

    pure subroutine values_eval_legendre_array(n, x, value, status)
        !! Evaluate eval_legendre complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_legendre(n, x)
        status = 0
    end subroutine values_eval_legendre_array

    pure subroutine values_eval_sh_chebyt_array(n, x, value, status)
        !! Evaluate eval_sh_chebyt complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_sh_chebyt(n, x)
        status = 0
    end subroutine values_eval_sh_chebyt_array

    pure subroutine values_eval_sh_chebyu_array(n, x, value, status)
        !! Evaluate eval_sh_chebyu complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_sh_chebyu(n, x)
        status = 0
    end subroutine values_eval_sh_chebyu_array

    pure subroutine values_eval_sh_jacobi_array(n, p, q, x, value, status)
        !! Evaluate eval_sh_jacobi complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        real(dp), intent(in) :: p(:) !! shape (count); shifted-Jacobi parameter with p-q > -1
        real(dp), intent(in) :: q(:) !! shape (count); shifted-Jacobi parameter, > 0
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(p) /= size(x)) return
        if (size(q) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_sh_jacobi(n, p, q, x)
        status = 0
    end subroutine values_eval_sh_jacobi_array

    pure subroutine values_eval_sh_legendre_array(n, x, value, status)
        !! Evaluate eval_sh_legendre complex paired arrays.
        !! @dimension count = size(x)
        !! @require count >= 0
        !! @when count == 0: outputs are empty and no polynomial elements are evaluated
        !! Array arguments require shape (count); k, when present, is uniform.
        integer, intent(in) :: n(:) !! shape (count); integer degrees; negative gives NaN; upper bound 1073741823
        complex(dp), intent(in) :: x(:) !! shape (count); finite evaluation arguments
        complex(dp), intent(out) :: value(:) !! shape (count); polynomial values; native NaNs and infinities retained
        integer, intent(out) :: status !! 0 valid call; 1 shape or unsafe degree

        status = 1
        if (size(n) /= size(x)) return
        if (size(value) /= size(x)) return
        if (any(n > 1073741823)) return
        value = native_eval_sh_legendre(n, x)
        status = 0
    end subroutine values_eval_sh_legendre_array

end module scifort_complex_polynomial_values_bridge
