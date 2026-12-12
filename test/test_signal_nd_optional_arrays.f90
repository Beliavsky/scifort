! SPDX-License-Identifier: MIT
program test_signal_nd_optional_arrays
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use scifort_kinds, only: dp
    use scifort_signal_multirate_nd_into, only: resample_into, decimate_into, resample_poly_into
    implicit none
    complex(dp) :: x(2,1,48), y(2,1,31), dy(2,1,24), py(2,1,32)
    real(dp), allocatable :: t(:), fw(:), coefficients(:), taps(:), sos(:,:)
    complex(dp), allocatable :: cw(:), b(:), a(:)
    real(dp), allocatable :: times(:)
    character(:), allocatable :: window
    integer :: mask, code
    logical :: valid

    x=cmplx(1.0_dp,0.5_dp,dp)
    do mask=0,15
        if(allocated(t))deallocate(t)
        if(allocated(fw))deallocate(fw)
        if(allocated(cw))deallocate(cw)
        if(allocated(coefficients))deallocate(coefficients)
        if(allocated(window))deallocate(window)
        if(btest(mask,0))t=[0.25_dp,0.5_dp]
        if(btest(mask,1))then
            allocate(fw(48))
            fw=1.0_dp
        end if
        if(btest(mask,2))then
            allocate(cw(48))
            cw=cmplx(1.0_dp,0.0_dp,dp)
        end if
        if(btest(mask,3))then
            coefficients=[0.5_dp,0.5_dp]
            window='general_cosine'
        end if
        y=37.0_dp
        call resample_into(x,y,31,window=window,t=t,output_times=times,axis=3, &
            status=code,frequency_window=fw,complex_window=cw,window_coefficients=coefficients)
        valid=.not.(btest(mask,1).and.btest(mask,2))
        valid=valid.and..not.(btest(mask,3).and.(btest(mask,1).or.btest(mask,2)))
        call check((code==0).eqv.valid,'Fourier optional-array presence')
        if(valid)then
            call check(maxval(abs(y-cmplx(1.0_dp,0.5_dp,dp)))<3.e-13_dp,'constant Fourier spectrum')
            if(btest(mask,0))then
                call check(size(times)==31,'present time output')
            else
                call check(size(times)==0,'absent time output')
            end if
        else
            call check(all(y==37.0_dp),'failed Fourier output unchanged')
        end if
    end do
    if(allocated(t))deallocate(t)
    allocate(t(0))
    y=37.0_dp
    call resample_into(x,y,31,t=t,axis=3,status=code)
    call check(code/=0.and.all(y==37.0_dp),'present empty times remain invalid')

    do mask=0,15
        if(allocated(taps))deallocate(taps)
        if(allocated(sos))deallocate(sos)
        if(allocated(b))deallocate(b)
        if(allocated(a))deallocate(a)
        if(btest(mask,0))taps=[0.25_dp,0.5_dp,0.25_dp]
        if(btest(mask,1))sos=reshape([0.2_dp,0.1_dp,0.03_dp,1.0_dp,-0.3_dp,0.04_dp],[1,6])
        if(btest(mask,2))b=[cmplx(0.2_dp,0.1_dp,dp),cmplx(0.1_dp,0.0_dp,dp)]
        if(btest(mask,3))a=[cmplx(1.0_dp,0.0_dp,dp),cmplx(-0.4_dp,0.0_dp,dp)]
        dy=37.0_dp
        call decimate_into(x,dy,2,taps=taps,sos=sos,b=b,a=a,axis=3,status=code)
        valid=mask==0.or.mask==1.or.mask==2.or.mask==12
        call check((code==0).eqv.valid,'decimation optional-array presence')
        if(valid)then
            call check(all(ieee_is_finite(real(dy,dp))),'finite decimation result')
            call check(all(ieee_is_finite(aimag(dy))),'finite imaginary decimation result')
        else
            call check(all(dy==37.0_dp),'failed decimation output unchanged')
        end if
    end do
    if(allocated(taps))deallocate(taps)
    if(allocated(window))deallocate(window)
    if(allocated(coefficients))deallocate(coefficients)
    call resample_poly_into(x,py,2,3,axis=3,status=code)
    call check(code==0,'polyphase default optional arrays')
    coefficients=[0.5_dp,0.5_dp]
    call resample_poly_into(x,py,2,3,window='general_cosine', &
        window_coefficients=coefficients,axis=3,status=code)
    call check(code==0,'polyphase supplied coefficients')
    taps=[0.1_dp,0.6_dp,0.1_dp]
    call resample_poly_into(x,py,2,3,taps=taps,axis=3,status=code)
    call check(code==0,'polyphase supplied taps')
    py=37.0_dp
    call resample_poly_into(x,py,2,3,taps=taps,window='general_cosine', &
        window_coefficients=coefficients,axis=3,status=code)
    call check(code/=0.and.all(py==37.0_dp),'polyphase conflicting options')
    print '(a)', 'test_signal_nd_optional_arrays: PASS'
contains
    subroutine check(ok,message)
        logical,intent(in) :: ok !! true when the regression condition holds
        character(*),intent(in) :: message !! failing condition description
        if(.not.ok)then
            print '(a)', 'FAIL: '//message
            error stop 1
        end if
    end subroutine check
end program test_signal_nd_optional_arrays
