! SPDX-License-Identifier: MIT
program test_signal_zpk_design
    use, intrinsic :: iso_c_binding, only : c_int, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_kinds, only : dp
    use scifort_signal_zpk_design, only : root_design => iirfilter_zpk
    use scifort_signal_analog_sos, only : analog_zpk_result
    use scifort_signal_design, only : freqz_zpk, frequency_response
    use scifort_c_api_generated_signal_zpk_design, only : &
        scifort_signal_zpk_design_iirfilter_zpk
    implicit none
    type(analog_zpk_result) :: roots
    type(frequency_response) :: response
    real(dp) :: nan, inf
    real(c_double) :: c_zeros(2,3), c_poles(2,3), c_gain
    integer(c_int) :: zeros_used, poles_used, status

    roots = root_design(3, [0.3_dp])
    call check(roots%status == 0, 'digital Butterworth design')
    call check(size(roots%zeros) == 3, 'zero multiplicity')
    call check(all(roots%zeros == cmplx(-1.0_dp,0.0_dp,dp)), 'repeated zeros retained exactly')
    call check(all(abs(roots%poles) < 1.0_dp), 'digital stability')
    call scifort_signal_zpk_design_iirfilter_zpk( &
        n_cutoff1=1_c_int, n_out_zeros1=3_c_int, n_out_poles1=3_c_int, &
        order=3_c_int, cutoff=[0.3_c_double], has_btype=0_c_int, btype=0_c_int, &
        has_ftype=0_c_int, ftype=0_c_int, has_rp=0_c_int, rp=0.0_c_double, &
        has_rs=0_c_int, rs=0.0_c_double, has_fs=0_c_int, fs=0.0_c_double, &
        has_analog=0_c_int, analog=0_c_int, has_norm=0_c_int, norm=0_c_int, &
        out_zeros=c_zeros, out_zeros_used1=zeros_used, out_poles=c_poles, &
        out_poles_used1=poles_used, out_gain=c_gain, status=status)
    call check(status == 0 .and. zeros_used == 3 .and. poles_used == 3, 'C result extents')
    call check(all(cmplx(c_zeros(1,:),c_zeros(2,:),dp) == roots%zeros), 'native/C zero agreement')
    call check(all(cmplx(c_poles(1,:),c_poles(2,:),dp) == roots%poles), 'native/C pole agreement')
    call check(c_gain == roots%gain, 'native/C gain agreement')
    response = freqz_zpk(roots%zeros, roots%poles, roots%gain, w=[0.0_dp])
    call check(response%status == 0, 'root-domain response')
    call check(abs(response%response(1)-1.0_dp) < 2.0e-14_dp, 'DC normalization')
    roots = root_design(20, [0.3_dp], btype='highpass')
    call check(roots%status == 0, 'maximum-order design')
    call check(size(roots%zeros) == 20, 'maximum-order multiplicity')
    call check(all(roots%zeros == cmplx(1.0_dp,0.0_dp,dp)), 'highpass zeros retained exactly')
    call check(all(abs(roots%poles) < 1.0_dp), 'maximum-order digital stability')
    roots = root_design(3, [0.2_dp,0.5_dp], btype='bandpass')
    call check(roots%status == 0 .and. size(roots%poles) == 6, 'bandpass doubles pole count')
    roots = root_design(3, [2.0_dp], analog=.true.)
    call check(roots%status == 0 .and. size(roots%zeros) == 0, 'analog zeros may be empty')
    roots = root_design(3, [0.3_dp], ftype='bessel', norm='delay')
    call check(roots%status == 0, 'Bessel normalization')
    roots = root_design(3, [0.3_dp], ftype='cheby1')
    call check(roots%status /= 0, 'missing ripple')
    roots = root_design(0, [0.3_dp])
    call check(roots%status /= 0, 'invalid order')
    roots = root_design(2, [real(dp) ::])
    call check(roots%status /= 0, 'empty cutoff')
    roots = root_design(2, [0.2_dp,0.3_dp,0.4_dp])
    call check(roots%status /= 0, 'wrong cutoff count')
    roots = root_design(2, [0.4_dp,0.2_dp], btype='bandpass')
    call check(roots%status /= 0, 'unordered cutoff')
    roots = root_design(2, [0.3_dp], analog=.true., fs=2.0_dp)
    call check(roots%status /= 0, 'analog sample rate forbidden')
    roots = root_design(2, [0.3_dp], norm='delay')
    call check(roots%status /= 0, 'Bessel-only normalization')
    roots = root_design(2, [0.3_dp], fs=huge(1.0_dp))
    call check(roots%status /= 0, 'unrepresentable prewarping scale')
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    inf = ieee_value(0.0_dp, ieee_positive_inf)
    roots = root_design(2, [nan])
    call check(roots%status /= 0, 'NaN cutoff')
    roots = root_design(2, [inf])
    call check(roots%status /= 0, 'infinite cutoff')
    print '(a)', 'test_signal_zpk_design: PASS'
contains
    subroutine check(ok, message)
        logical, intent(in) :: ok !! true when the tested contract holds
        character(*), intent(in) :: message !! assertion description
        if (.not. ok) then
            print '(a)', 'FAIL: '//message
            error stop 1
        end if
    end subroutine check
end program test_signal_zpk_design
