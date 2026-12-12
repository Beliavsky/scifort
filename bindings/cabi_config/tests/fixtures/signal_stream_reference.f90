! SPDX-License-Identifier: MIT
! Direct calls to native stream providers; no generated bridges.
program signal_stream_reference
    use scifort_kinds, only : dp
    use scifort_signal_stft_stream, only : &
        sf_stft_stream => stft_stream, &
        sf_stft_stream_init => stft_stream_init, &
        sf_spectrogram_stream_init => spectrogram_stream_init, &
        sf_stft_stream_frequencies => stft_stream_frequencies, &
        sf_stft_stream_push => stft_stream_push, &
        sf_stft_stream_finish => stft_stream_finish, &
        sf_spectrogram_stream_push => spectrogram_stream_push, &
        sf_spectrogram_stream_finish => spectrogram_stream_finish
    use scifort_signal_istft_stream, only : &
        si_istft_stream => istft_stream, &
        si_istft_stream_init => istft_stream_init, &
        si_istft_stream_push => istft_stream_push, &
        si_istft_stream_finish => istft_stream_finish
    use scifort_signal_stream_multi, only : &
        mf_stft_stream_multi => stft_stream_multi, &
        mf_stft_stream_multi_init => stft_stream_multi_init, &
        mf_spectrogram_stream_multi_init => spectrogram_stream_multi_init, &
        mf_stft_stream_multi_frequencies => stft_stream_multi_frequencies, &
        mf_stft_stream_multi_push => stft_stream_multi_push, &
        mf_stft_stream_multi_finish => stft_stream_multi_finish, &
        mf_spectrogram_stream_multi_push => spectrogram_stream_multi_push, &
        mf_spectrogram_stream_multi_finish => spectrogram_stream_multi_finish, &
        mf_istft_stream_multi => istft_stream_multi, &
        mf_istft_stream_multi_init => istft_stream_multi_init, &
        mf_istft_stream_multi_push => istft_stream_multi_push, &
        mf_istft_stream_multi_finish => istft_stream_multi_finish
    implicit none
    type(sf_stft_stream) :: forward
    type(si_istft_stream) :: inverse
    type(mf_stft_stream_multi) :: forward_multi
    type(mf_istft_stream_multi) :: inverse_multi
    real(dp) :: x(16), xx(16,2)
    complex(dp) :: z(16), zz(16,2), frame(3), frames(3,2)
    real(dp), allocatable :: times(:), frequencies(:), power(:,:), powers(:,:,:), samples(:), sample_multi(:,:)
    complex(dp), allocatable :: values(:,:), value_multi(:,:,:), csamples(:), csample_multi(:,:)
    integer :: i, status
    x = [(real(i,dp)/10.0_dp,i=1,16)]
    z = cmplx(x,x/2.0_dp,dp)
    xx(:,1)=x
    xx(:,2)=2*x
    zz(:,1)=z
    zz(:,2)=2*z
    frame=cmplx(1.0_dp,0.0_dp,dp)
    frames(:,1)=frame
    frames(:,2)=2*frame
    call sf_stft_stream_init(forward,4,status, &
        window='hann',noverlap=2,input_complex=.false.)
    call emit('signal_forward_stream.real.stft.initialize',[real(status,dp)])
    call sf_stft_stream_frequencies(forward,frequencies,status)
    call emit('signal_forward_stream.real.stft.frequency_grid',frequencies)
    call sf_stft_stream_push(forward,x,values,status,times)
    call emit('signal_forward_stream.real.stft.push_real',reshape(real(values,dp),[size(values)]))
    call emit('signal_forward_stream.real.stft.push_real.imag',reshape(aimag(values),[size(values)]))
    call emit('signal_forward_stream.real.stft.push_real.times',times)
    call sf_stft_stream_finish(forward,values,status,times)
    call emit('signal_forward_stream.real.stft.finish',reshape(real(values,dp),[size(values)]))
    call emit('signal_forward_stream.real.stft.finish.imag',reshape(aimag(values),[size(values)]))
    call emit('signal_forward_stream.real.stft.finish.times',times)
    call sf_spectrogram_stream_init(forward,4,status, &
        window='hann',noverlap=2,input_complex=.false.)
    call emit('signal_forward_stream.real.power.initialize',[real(status,dp)])
    call sf_stft_stream_frequencies(forward,frequencies,status)
    call emit('signal_forward_stream.real.power.frequency_grid',frequencies)
    call sf_spectrogram_stream_push(forward,x,power,status,times)
    call emit('signal_forward_stream.real.power.spectrogram_push_real',reshape(power,[size(power)]))
    call emit('signal_forward_stream.real.power.spectrogram_push_real.times',times)
    call sf_spectrogram_stream_finish(forward,power,status,times)
    call emit('signal_forward_stream.real.power.spectrogram_finish',reshape(power,[size(power)]))
    call emit('signal_forward_stream.real.power.spectrogram_finish.times',times)
    call sf_stft_stream_init(forward,4,status, &
        window='hann',noverlap=2,input_complex=.true.)
    call emit('signal_forward_stream.complex.stft.initialize',[real(status,dp)])
    call sf_stft_stream_frequencies(forward,frequencies,status)
    call emit('signal_forward_stream.complex.stft.frequency_grid',frequencies)
    call sf_stft_stream_push(forward,z,values,status,times)
    call emit('signal_forward_stream.complex.stft.push_complex',reshape(real(values,dp),[size(values)]))
    call emit('signal_forward_stream.complex.stft.push_complex.imag',reshape(aimag(values),[size(values)]))
    call emit('signal_forward_stream.complex.stft.push_complex.times',times)
    call sf_stft_stream_finish(forward,values,status,times)
    call emit('signal_forward_stream.complex.stft.finish',reshape(real(values,dp),[size(values)]))
    call emit('signal_forward_stream.complex.stft.finish.imag',reshape(aimag(values),[size(values)]))
    call emit('signal_forward_stream.complex.stft.finish.times',times)
    call sf_spectrogram_stream_init(forward,4,status, &
        window='hann',noverlap=2,input_complex=.true.)
    call emit('signal_forward_stream.complex.power.initialize',[real(status,dp)])
    call sf_stft_stream_frequencies(forward,frequencies,status)
    call emit('signal_forward_stream.complex.power.frequency_grid',frequencies)
    call sf_spectrogram_stream_push(forward,z,power,status,times)
    call emit('signal_forward_stream.complex.power.spectrogram_push_complex',reshape(power,[size(power)]))
    call emit('signal_forward_stream.complex.power.spectrogram_push_complex.times',times)
    call sf_spectrogram_stream_finish(forward,power,status,times)
    call emit('signal_forward_stream.complex.power.spectrogram_finish',reshape(power,[size(power)]))
    call emit('signal_forward_stream.complex.power.spectrogram_finish.times',times)
    call si_istft_stream_init(inverse,3,status,nperseg=4,noverlap=2)
    call emit('signal_inverse_stream.real.initialize',[real(status,dp)])
    call si_istft_stream_push(inverse,frame,samples,status,times)
    call emit('signal_inverse_stream.real.push_real',reshape(real(samples,dp),[size(samples)]))
    call emit('signal_inverse_stream.real.push_real.times',times)
    call si_istft_stream_finish(inverse,samples,status,times)
    call emit('signal_inverse_stream.real.finish_real',reshape(real(samples,dp),[size(samples)]))
    call emit('signal_inverse_stream.real.finish_real.times',times)
    call si_istft_stream_init(inverse,3,status,nperseg=4,noverlap=2)
    call emit('signal_inverse_stream.complex.initialize',[real(status,dp)])
    call si_istft_stream_push(inverse,frame,csamples,status,times)
    call emit('signal_inverse_stream.complex.push_complex',reshape(real(csamples,dp),[size(csamples)]))
    call emit('signal_inverse_stream.complex.push_complex.imag',reshape(aimag(csamples),[size(csamples)]))
    call emit('signal_inverse_stream.complex.push_complex.times',times)
    call si_istft_stream_finish(inverse,csamples,status,times)
    call emit('signal_inverse_stream.complex.finish_complex',reshape(real(csamples,dp),[size(csamples)]))
    call emit('signal_inverse_stream.complex.finish_complex.imag',reshape(aimag(csamples),[size(csamples)]))
    call emit('signal_inverse_stream.complex.finish_complex.times',times)
    call mf_stft_stream_multi_init(forward_multi,2,4,status, &
        window='hann',noverlap=2,input_complex=.false.)
    call emit('signal_forward_stream_multi.real.stft.initialize',[real(status,dp)])
    call mf_stft_stream_multi_frequencies(forward_multi,frequencies,status)
    call emit('signal_forward_stream_multi.real.stft.frequency_grid',frequencies)
    call mf_stft_stream_multi_push(forward_multi,xx,value_multi,status,times)
    call emit('signal_forward_stream_multi.real.stft.push_real',reshape(real(value_multi,dp),[size(value_multi)]))
    call emit('signal_forward_stream_multi.real.stft.push_real.imag',reshape(aimag(value_multi),[size(value_multi)]))
    call emit('signal_forward_stream_multi.real.stft.push_real.times',times)
    call mf_stft_stream_multi_finish(forward_multi,value_multi,status,times)
    call emit('signal_forward_stream_multi.real.stft.finish',reshape(real(value_multi,dp),[size(value_multi)]))
    call emit('signal_forward_stream_multi.real.stft.finish.imag',reshape(aimag(value_multi),[size(value_multi)]))
    call emit('signal_forward_stream_multi.real.stft.finish.times',times)
    call mf_spectrogram_stream_multi_init(forward_multi,2,4,status, &
        window='hann',noverlap=2,input_complex=.false.)
    call emit('signal_forward_stream_multi.real.power.initialize',[real(status,dp)])
    call mf_stft_stream_multi_frequencies(forward_multi,frequencies,status)
    call emit('signal_forward_stream_multi.real.power.frequency_grid',frequencies)
    call mf_spectrogram_stream_multi_push(forward_multi,xx,powers,status,times)
    call emit('signal_forward_stream_multi.real.power.spectrogram_push_real',reshape(powers,[size(powers)]))
    call emit('signal_forward_stream_multi.real.power.spectrogram_push_real.times',times)
    call mf_spectrogram_stream_multi_finish(forward_multi,powers,status,times)
    call emit('signal_forward_stream_multi.real.power.spectrogram_finish',reshape(powers,[size(powers)]))
    call emit('signal_forward_stream_multi.real.power.spectrogram_finish.times',times)
    call mf_stft_stream_multi_init(forward_multi,2,4,status, &
        window='hann',noverlap=2,input_complex=.true.)
    call emit('signal_forward_stream_multi.complex.stft.initialize',[real(status,dp)])
    call mf_stft_stream_multi_frequencies(forward_multi,frequencies,status)
    call emit('signal_forward_stream_multi.complex.stft.frequency_grid',frequencies)
    call mf_stft_stream_multi_push(forward_multi,zz,value_multi,status,times)
    call emit('signal_forward_stream_multi.complex.stft.push_complex',reshape(real(value_multi,dp),[size(value_multi)]))
    call emit('signal_forward_stream_multi.complex.stft.push_complex.imag',reshape(aimag(value_multi),[size(value_multi)]))
    call emit('signal_forward_stream_multi.complex.stft.push_complex.times',times)
    call mf_stft_stream_multi_finish(forward_multi,value_multi,status,times)
    call emit('signal_forward_stream_multi.complex.stft.finish',reshape(real(value_multi,dp),[size(value_multi)]))
    call emit('signal_forward_stream_multi.complex.stft.finish.imag',reshape(aimag(value_multi),[size(value_multi)]))
    call emit('signal_forward_stream_multi.complex.stft.finish.times',times)
    call mf_spectrogram_stream_multi_init(forward_multi,2,4,status, &
        window='hann',noverlap=2,input_complex=.true.)
    call emit('signal_forward_stream_multi.complex.power.initialize',[real(status,dp)])
    call mf_stft_stream_multi_frequencies(forward_multi,frequencies,status)
    call emit('signal_forward_stream_multi.complex.power.frequency_grid',frequencies)
    call mf_spectrogram_stream_multi_push(forward_multi,zz,powers,status,times)
    call emit('signal_forward_stream_multi.complex.power.spectrogram_push_complex',reshape(powers,[size(powers)]))
    call emit('signal_forward_stream_multi.complex.power.spectrogram_push_complex.times',times)
    call mf_spectrogram_stream_multi_finish(forward_multi,powers,status,times)
    call emit('signal_forward_stream_multi.complex.power.spectrogram_finish',reshape(powers,[size(powers)]))
    call emit('signal_forward_stream_multi.complex.power.spectrogram_finish.times',times)
    call mf_istft_stream_multi_init(inverse_multi,2,3,status,nperseg=4,noverlap=2)
    call emit('signal_inverse_stream_multi.real.initialize',[real(status,dp)])
    call mf_istft_stream_multi_push(inverse_multi,frames,sample_multi,status,times)
    call emit('signal_inverse_stream_multi.real.push_real',reshape(real(sample_multi,dp),[size(sample_multi)]))
    call emit('signal_inverse_stream_multi.real.push_real.times',times)
    call mf_istft_stream_multi_finish(inverse_multi,sample_multi,status,times)
    call emit('signal_inverse_stream_multi.real.finish_real',reshape(real(sample_multi,dp),[size(sample_multi)]))
    call emit('signal_inverse_stream_multi.real.finish_real.times',times)
    call mf_istft_stream_multi_init(inverse_multi,2,3,status,nperseg=4,noverlap=2)
    call emit('signal_inverse_stream_multi.complex.initialize',[real(status,dp)])
    call mf_istft_stream_multi_push(inverse_multi,frames,csample_multi,status,times)
    call emit('signal_inverse_stream_multi.complex.push_complex',reshape(real(csample_multi,dp),[size(csample_multi)]))
    call emit('signal_inverse_stream_multi.complex.push_complex.imag',reshape(aimag(csample_multi),[size(csample_multi)]))
    call emit('signal_inverse_stream_multi.complex.push_complex.times',times)
    call mf_istft_stream_multi_finish(inverse_multi,csample_multi,status,times)
    call emit('signal_inverse_stream_multi.complex.finish_complex',reshape(real(csample_multi,dp),[size(csample_multi)]))
    call emit('signal_inverse_stream_multi.complex.finish_complex.imag',reshape(aimag(csample_multi),[size(csample_multi)]))
    call emit('signal_inverse_stream_multi.complex.finish_complex.times',times)
contains
    subroutine emit(label,values)
        character(*), intent(in) :: label !! output record label
        real(dp), intent(in) :: values(:) !! unrestricted output record; may be empty
        write(*,'(a,*(1x,es25.16e3))') label,values
    end subroutine emit
end program signal_stream_reference
