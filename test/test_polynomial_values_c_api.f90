! SPDX-License-Identifier: MIT
program test_polynomial_values_c_api
    use, intrinsic :: iso_c_binding, only : c_double, c_int
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_orthogonal_polynomials
    use scifort_c_api_generated_polynomial_values
    use scifort_c_api_generated_complex_polynomial_values
    use scifort_polynomial_values_bridge, only : po_assoc_laguerre_array => values_assoc_laguerre_array
    use scifort_polynomial_values_bridge, only : po_eval_chebyc_array => values_eval_chebyc_array
    use scifort_polynomial_values_bridge, only : po_eval_chebys_array => values_eval_chebys_array
    use scifort_polynomial_values_bridge, only : po_eval_chebyt_array => values_eval_chebyt_array
    use scifort_polynomial_values_bridge, only : po_eval_chebyu_array => values_eval_chebyu_array
    use scifort_polynomial_values_bridge, only : po_eval_genlaguerre_array => values_eval_genlaguerre_array
    use scifort_polynomial_values_bridge, only : po_eval_gegenbauer_array => values_eval_gegenbauer_array
    use scifort_polynomial_values_bridge, only : po_eval_hermite_array => values_eval_hermite_array
    use scifort_polynomial_values_bridge, only : po_eval_hermitenorm_array => values_eval_hermitenorm_array
    use scifort_polynomial_values_bridge, only : po_eval_jacobi_array => values_eval_jacobi_array
    use scifort_polynomial_values_bridge, only : po_eval_laguerre_array => values_eval_laguerre_array
    use scifort_polynomial_values_bridge, only : po_eval_legendre_array => values_eval_legendre_array
    use scifort_polynomial_values_bridge, only : po_eval_sh_chebyt_array => values_eval_sh_chebyt_array
    use scifort_polynomial_values_bridge, only : po_eval_sh_chebyu_array => values_eval_sh_chebyu_array
    use scifort_polynomial_values_bridge, only : po_eval_sh_jacobi_array => values_eval_sh_jacobi_array
    use scifort_polynomial_values_bridge, only : po_eval_sh_legendre_array => values_eval_sh_legendre_array
    use scifort_complex_polynomial_values_bridge, only : co_assoc_laguerre_array => values_assoc_laguerre_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_chebyc_array => values_eval_chebyc_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_chebys_array => values_eval_chebys_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_chebyt_array => values_eval_chebyt_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_chebyu_array => values_eval_chebyu_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_genlaguerre_array => values_eval_genlaguerre_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_gegenbauer_array => values_eval_gegenbauer_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_jacobi_array => values_eval_jacobi_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_laguerre_array => values_eval_laguerre_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_legendre_array => values_eval_legendre_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_sh_chebyt_array => values_eval_sh_chebyt_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_sh_chebyu_array => values_eval_sh_chebyu_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_sh_jacobi_array => values_eval_sh_jacobi_array
    use scifort_complex_polynomial_values_bridge, only : co_eval_sh_legendre_array => values_eval_sh_legendre_array
    implicit none
    integer(c_int) :: n(3), status
    real(dp) :: x(3), alpha(3), beta(3), p(3), q(3), k, nan_value, inf_value
    real(dp) :: actual(3), expected(3), scalar
    complex(dp) :: cx(3), reference(3), sentinel(3)
    real(c_double) :: px(2,3), packed(2,3)
    integer :: scenario, i
    nan_value = ieee_value(0.0_dp, ieee_quiet_nan)
    inf_value = ieee_value(0.0_dp, ieee_positive_inf)
    do scenario = 1, 2
        n = [0, 1, 4]
        x = [-0.3_dp, 0.2_dp, 0.7_dp]
        alpha = [0.2_dp, 0.7_dp, 1.2_dp]
        beta = [0.3_dp, 0.8_dp, 1.5_dp]
        p = [2.5_dp, 3.0_dp, 4.0_dp]
        q = [1.2_dp, 1.5_dp, 2.0_dp]
        k = 0.6_dp
        if (scenario == 2) then
            n(1) = -1
            x = [nan_value, inf_value, 0.4_dp]
            alpha = [nan_value, -1.0_dp, 0.5_dp]
            beta(3) = -1.0_dp
            p = [2.5_dp, nan_value, 0.0_dp]
            k = -1.0_dp
        end if
        cx = cmplx(x, [0.2_dp, -0.3_dp, 0.4_dp],dp)
        px(1,:) = real(cx,dp)
        px(2,:) = aimag(cx)
        expected = assoc_laguerre(x, n, k)
        do i = 1, 3
            call scifort_assoc_laguerre_f64(x(i), n(i), k, scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = assoc_laguerre(x, n, k)
        call scifort_assoc_laguerre_array_f64(3_c_int, x, n, k, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_chebyc(n, x)
        do i = 1, 3
            call scifort_eval_chebyc_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_chebyc(n, x)
        call scifort_eval_chebyc_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_chebys(n, x)
        do i = 1, 3
            call scifort_eval_chebys_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_chebys(n, x)
        call scifort_eval_chebys_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_chebyt(n, x)
        do i = 1, 3
            call scifort_eval_chebyt_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_chebyt(n, x)
        call scifort_eval_chebyt_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_chebyu(n, x)
        do i = 1, 3
            call scifort_eval_chebyu_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_chebyu(n, x)
        call scifort_eval_chebyu_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_genlaguerre(n, alpha, x)
        do i = 1, 3
            call scifort_eval_genlaguerre_f64(n(i), alpha(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_genlaguerre(n, alpha, x)
        call scifort_eval_genlaguerre_array_f64(3_c_int, n, alpha, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_gegenbauer(n, alpha, x)
        do i = 1, 3
            call scifort_eval_gegenbauer_f64(n(i), alpha(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_gegenbauer(n, alpha, x)
        call scifort_eval_gegenbauer_array_f64(3_c_int, n, alpha, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_hermite(n, x)
        do i = 1, 3
            call scifort_eval_hermite_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_hermite(n, x)
        call scifort_eval_hermite_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_hermitenorm(n, x)
        do i = 1, 3
            call scifort_eval_hermitenorm_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_hermitenorm(n, x)
        call scifort_eval_hermitenorm_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_jacobi(n, alpha, beta, x)
        do i = 1, 3
            call scifort_eval_jacobi_f64(n(i), alpha(i), beta(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_jacobi(n, alpha, beta, x)
        call scifort_eval_jacobi_array_f64(3_c_int, n, alpha, beta, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_laguerre(n, x)
        do i = 1, 3
            call scifort_eval_laguerre_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_laguerre(n, x)
        call scifort_eval_laguerre_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_legendre(n, x)
        do i = 1, 3
            call scifort_eval_legendre_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_legendre(n, x)
        call scifort_eval_legendre_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_sh_chebyt(n, x)
        do i = 1, 3
            call scifort_eval_sh_chebyt_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_sh_chebyt(n, x)
        call scifort_eval_sh_chebyt_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_sh_chebyu(n, x)
        do i = 1, 3
            call scifort_eval_sh_chebyu_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_sh_chebyu(n, x)
        call scifort_eval_sh_chebyu_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_sh_jacobi(n, p, q, x)
        do i = 1, 3
            call scifort_eval_sh_jacobi_f64(n(i), p(i), q(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_sh_jacobi(n, p, q, x)
        call scifort_eval_sh_jacobi_array_f64(3_c_int, n, p, q, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        expected = eval_sh_legendre(n, x)
        do i = 1, 3
            call scifort_eval_sh_legendre_f64(n(i), x(i), scalar, status)
            call check(status == 0 .and. same(scalar,expected(i)), 'scalar/native')
        end do
        expected = eval_sh_legendre(n, x)
        call scifort_eval_sh_legendre_array_f64(3_c_int, n, x, actual, status)
        call check(status == 0 .and. all(same(actual,expected)), 'bulk/native')
        reference = assoc_laguerre(cx, n, k)
        call scifort_complex_assoc_laguerre_array_f64(3_c_int, px, n, k, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_chebyc(n, cx)
        call scifort_complex_eval_chebyc_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_chebys(n, cx)
        call scifort_complex_eval_chebys_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_chebyt(n, cx)
        call scifort_complex_eval_chebyt_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_chebyu(n, cx)
        call scifort_complex_eval_chebyu_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_genlaguerre(n, alpha, cx)
        call scifort_complex_eval_genlaguerre_array_f64(3_c_int, n, alpha, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_gegenbauer(n, alpha, cx)
        call scifort_complex_eval_gegenbauer_array_f64(3_c_int, n, alpha, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_jacobi(n, alpha, beta, cx)
        call scifort_complex_eval_jacobi_array_f64(3_c_int, n, alpha, beta, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_laguerre(n, cx)
        call scifort_complex_eval_laguerre_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_legendre(n, cx)
        call scifort_complex_eval_legendre_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_sh_chebyt(n, cx)
        call scifort_complex_eval_sh_chebyt_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_sh_chebyu(n, cx)
        call scifort_complex_eval_sh_chebyu_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_sh_jacobi(n, p, q, cx)
        call scifort_complex_eval_sh_jacobi_array_f64(3_c_int, n, p, q, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
        reference = eval_sh_legendre(n, cx)
        call scifort_complex_eval_sh_legendre_array_f64(3_c_int, n, px, packed, status)
        call check(status == 0, 'complex status')
        call check(all(same(packed(1,:),real(reference,dp))), 'complex real/native')
        call check(all(same(packed(2,:),aimag(reference))), 'complex imaginary/native')
    end do
    n = [0, 1, 4]
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_assoc_laguerre_array_f64(-1_c_int, x, n, k, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_assoc_laguerre_array_f64(0_c_int, x, n, k, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_assoc_laguerre_array_f64(3_c_int, x, n, k, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_assoc_laguerre_array(x, n, k, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_chebyc_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_chebyc_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_chebyc_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_chebyc_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_chebys_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_chebys_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_chebys_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_chebys_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_chebyt_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_chebyt_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_chebyt_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_chebyt_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_chebyu_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_chebyu_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_chebyu_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_chebyu_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_genlaguerre_array_f64(-1_c_int, n, alpha, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_genlaguerre_array_f64(0_c_int, n, alpha, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_genlaguerre_array_f64(3_c_int, n, alpha, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_genlaguerre_array(n, alpha, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_gegenbauer_array_f64(-1_c_int, n, alpha, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_gegenbauer_array_f64(0_c_int, n, alpha, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_gegenbauer_array_f64(3_c_int, n, alpha, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_gegenbauer_array(n, alpha, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_hermite_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_hermite_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_hermite_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_hermite_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_hermitenorm_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_hermitenorm_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_hermitenorm_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_hermitenorm_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_jacobi_array_f64(-1_c_int, n, alpha, beta, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_jacobi_array_f64(0_c_int, n, alpha, beta, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_jacobi_array_f64(3_c_int, n, alpha, beta, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_jacobi_array(n, alpha, beta, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_laguerre_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_laguerre_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_laguerre_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_laguerre_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_legendre_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_legendre_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_legendre_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_legendre_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_sh_chebyt_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_sh_chebyt_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_sh_chebyt_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_sh_chebyt_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_sh_chebyu_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_sh_chebyu_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_sh_chebyu_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_sh_chebyu_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_sh_jacobi_array_f64(-1_c_int, n, p, q, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_sh_jacobi_array_f64(0_c_int, n, p, q, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_sh_jacobi_array_f64(3_c_int, n, p, q, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_sh_jacobi_array(n, p, q, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_eval_sh_legendre_array_f64(-1_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_eval_sh_legendre_array_f64(0_c_int, n, x, actual, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_eval_sh_legendre_array_f64(3_c_int, n, x, actual, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    call po_eval_sh_legendre_array(n, x, actual(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_assoc_laguerre_array_f64(-1_c_int, px, n, k, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_assoc_laguerre_array_f64(0_c_int, px, n, k, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_assoc_laguerre_array_f64(3_c_int, px, n, k, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_assoc_laguerre_array(cx, n, k, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_chebyc_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_chebyc_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_chebyc_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_chebyc_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_chebys_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_chebys_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_chebys_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_chebys_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_chebyt_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_chebyt_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_chebyt_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_chebyt_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_chebyu_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_chebyu_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_chebyu_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_chebyu_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_genlaguerre_array_f64(-1_c_int, n, alpha, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_genlaguerre_array_f64(0_c_int, n, alpha, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_genlaguerre_array_f64(3_c_int, n, alpha, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_genlaguerre_array(n, alpha, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_gegenbauer_array_f64(-1_c_int, n, alpha, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_gegenbauer_array_f64(0_c_int, n, alpha, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_gegenbauer_array_f64(3_c_int, n, alpha, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_gegenbauer_array(n, alpha, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_jacobi_array_f64(-1_c_int, n, alpha, beta, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_jacobi_array_f64(0_c_int, n, alpha, beta, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_jacobi_array_f64(3_c_int, n, alpha, beta, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_jacobi_array(n, alpha, beta, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_laguerre_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_laguerre_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_laguerre_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_laguerre_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_legendre_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_legendre_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_legendre_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_legendre_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_sh_chebyt_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_sh_chebyt_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_sh_chebyt_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_sh_chebyt_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_sh_chebyu_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_sh_chebyu_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_sh_chebyu_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_sh_chebyu_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_sh_jacobi_array_f64(-1_c_int, n, p, q, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_sh_jacobi_array_f64(0_c_int, n, p, q, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_sh_jacobi_array_f64(3_c_int, n, p, q, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_sh_jacobi_array(n, p, q, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    actual = 99.0_dp
    packed = 99.0_c_double
    call scifort_complex_eval_sh_legendre_array_f64(-1_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    call scifort_complex_eval_sh_legendre_array_f64(0_c_int, n, px, packed, status)
    call check(status == 0 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'empty/invalid buffer preservation')
    n(1) = 1073741824_c_int
    call scifort_complex_eval_sh_legendre_array_f64(3_c_int, n, px, packed, status)
    call check(status == 1 .and. all(actual == 99.0_dp) .and. &
        all(packed == 99.0_dp), 'unsafe degree guard')
    n(1) = 0
    sentinel = cmplx(99.0_dp,0.0_dp,dp)
    call co_eval_sh_legendre_array(n, cx, sentinel(:2), status)
    call check(status == 1 .and. all(actual == 99.0_dp), 'native output shape guard')
    call check(all(sentinel == 99.0_dp), 'complex shape buffer preservation')
    print '(a)', 'test_polynomial_values_c_api: PASS'
contains
    elemental logical function same(a, b) result(equal)
        real(dp), intent(in) :: a !! transported component
        real(dp), intent(in) :: b !! native component
        equal = (a == b) .or. (ieee_is_nan(a) .and. ieee_is_nan(b))
    end function same
    subroutine check(condition, label)
        logical, intent(in) :: condition !! required assertion
        character(*), intent(in) :: label !! assertion description
        if (.not. condition) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_polynomial_values_c_api
