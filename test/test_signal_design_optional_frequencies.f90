! SPDX-License-Identifier: MIT
program test_signal_design_optional_frequencies
    use scifort_kinds, only: dp
    use scifort_signal_design, only: freqz, sosfreqz, freqz_zpk, group_delay, &
        frequency_response, group_delay_result, design_status_success
    implicit none
    type(frequency_response) :: response
    type(group_delay_result) :: delay
    complex(dp) :: roots(0)
    real(dp) :: sos(1,6)

    response=freqz([1.0_dp],worn=11,include_nyquist=.true.)
    if (response%status/=design_status_success) error stop 'default frequency grid'
    if (size(response%frequencies)/=11) error stop 'frequency count'
    if (abs(response%frequencies(11)-acos(-1.0_dp))>1.0e-13_dp) error stop 'Nyquist endpoint'
    if (any(abs(response%response-1.0_dp)>1.0e-13_dp)) error stop 'constant real response'

    response=freqz([cmplx(1.0_dp,0.25_dp,dp)],worn=7)
    if (response%status/=design_status_success) error stop 'complex default grid'
    if (any(abs(response%response-cmplx(1.0_dp,0.25_dp,dp))>1.0e-13_dp)) &
        error stop 'constant complex response'

    sos(1,:)=[1.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp]
    response=sosfreqz(sos,worn=7)
    if (response%status/=design_status_success) error stop 'SOS default grid'
    if (any(abs(response%response-1.0_dp)>1.0e-13_dp)) error stop 'constant SOS response'

    response=freqz_zpk(roots,roots,1.0_dp,worn=7)
    if (response%status/=design_status_success) error stop 'ZPK default grid'
    if (any(abs(response%response-1.0_dp)>1.0e-13_dp)) error stop 'constant ZPK response'

    delay=group_delay([1.0_dp],[1.0_dp],worn=7)
    if (delay%status/=design_status_success) error stop 'group-delay default grid'
    if (any(abs(delay%delay)>1.0e-13_dp)) error stop 'constant-filter group delay'
    print '(a)', 'test_signal_design_optional_frequencies: PASS'
end program test_signal_design_optional_frequencies
