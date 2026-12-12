! SPDX-License-Identifier: MIT
program test_signal_resample_named_windows
    use scifort_kinds, only: dp
    use scifort_signal_resample, only: resample_poly
    use scifort_signal_fourier_resample, only: resample
    use scifort_signal_multirate_nd_into, only: resample_into
    implicit none
    real(dp) :: x(3,32), y(3,21)
    complex(dp) :: cx(3,32), cy(3,21)
    real(dp), allocatable :: values(:), expected(:), times(:)
    complex(dp), allocatable :: cvalues(:)
    integer :: code, j

    x=1.0_dp
    cx=cmplx(x,0.5_dp*x,dp)
    values=resample(x(1,:),21,window='hann',status=code)
    call check(code==0.and.size(values)==21,'real named Fourier window')
    call check(maxval(abs(values-1.0_dp))<2.e-13_dp,'real constant spectrum')
    cvalues=resample(cx(1,:),21,window='hann',status=code)
    call check(code==0.and.size(cvalues)==21,'complex named Fourier window')
    call check(maxval(abs(cvalues-cmplx(1.0_dp,0.5_dp,dp)))<2.e-13_dp, &
        'complex constant spectrum')
    call resample_into(x,y,21,window='hann',t=[0.25_dp,0.5_dp], &
        output_times=times,axis=2,status=code)
    call check(code==0.and.size(times)==21,'real batched timestamps')
    call check(maxval(abs(y-1.0_dp))<2.e-13_dp,'real batched spectrum')
    call check(maxval(abs(times-[(0.25_dp+0.25_dp*32.0_dp/21.0_dp* &
        real(j-1,dp),j=1,21)]))<2.e-13_dp,'timestamp spacing')
    call resample_into(cx,cy,21,window='kaiser',window_parameter=4.0_dp, &
        t=[0.25_dp,0.5_dp],output_times=times,axis=2,status=code)
    call check(code==0.and.size(times)==21,'complex parameterized window')
    call check(maxval(abs(cy-cmplx(1.0_dp,0.5_dp,dp)))<2.e-13_dp, &
        'complex batched spectrum')
    expected=resample_poly(x(1,:),2,3,status=code)
    call check(code==0,'default polyphase Kaiser')
    values=resample_poly(x(1,:),2,3,window='kaiser',window_parameter=5.0_dp,status=code)
    call check(code==0.and.size(values)==size(expected),'parameterized polyphase Kaiser')
    call check(maxval(abs(values-expected))<2.e-13_dp,'Kaiser parameter agreement')
    print '(a)', 'test_signal_resample_named_windows: PASS'
contains
    subroutine check(ok,message)
        logical,intent(in) :: ok !! true when the regression condition holds
        character(*),intent(in) :: message !! failing condition description
        if(.not.ok)then
            print '(a)', 'FAIL: '//message
            error stop 1
        end if
    end subroutine check
end program test_signal_resample_named_windows
