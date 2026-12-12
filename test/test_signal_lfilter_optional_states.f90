! SPDX-License-Identifier: MIT
program test_signal_lfilter_optional_states
    use scifort_kinds, only: dp
    use scifort_signal_lfilter, only: lfilter
    implicit none
    real(dp) :: b(2)=[0.2_dp,0.1_dp], a(2)=[1.0_dp,-0.4_dp]
    complex(dp) :: cb(2),ca(2)
    integer :: k,s,t,code,reference_status
    cb=cmplx(b,0.0_dp,dp)
    ca=cmplx(a,0.0_dp,dp)
    cb(2)=cb(2)+(0.0_dp,0.03_dp)
    ca(2)=ca(2)+(0.0_dp,0.04_dp)
    block
        real(dp) :: x(16)
        complex(dp) :: cx(16),seed(1)
        complex(dp), allocatable :: actual(:),reference(:)
        complex(dp), allocatable :: last(:),reference_last(:)
        x=reshape([(sin(0.17_dp*real(k,dp)),k=1,16)],[16])
        cx=cmplx(x,0.2_dp*x,dp)
        do s=0,1
            do t=0,1
                seed=(0.0_dp,0.0_dp)
                if(s==1)seed=(0.125_dp,0.05_dp)
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),cmplx(a,0.0_dp,dp),cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,a,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,a,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,a,cx,zf=last,status=code)
                    else
                        actual=lfilter(b,a,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),ca,cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,ca,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,ca,x,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),ca,cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,ca,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,ca,cx,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,cmplx(a,0.0_dp,dp),cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,a,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,a,x,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,cmplx(a,0.0_dp,dp),cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,a,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,a,cx,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,ca,cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,ca,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,ca,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,ca,x,zf=last,status=code)
                    else
                        actual=lfilter(cb,ca,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
            end do
        end do
    end block
    block
        real(dp) :: x(2,16)
        complex(dp) :: cx(2,16),seed(2,1)
        complex(dp), allocatable :: actual(:,:),reference(:,:)
        complex(dp), allocatable :: last(:,:),reference_last(:,:)
        x=reshape([(sin(0.17_dp*real(k,dp)),k=1,32)],[2,16])
        cx=cmplx(x,0.2_dp*x,dp)
        do s=0,1
            do t=0,1
                seed=(0.0_dp,0.0_dp)
                if(s==1)seed=(0.125_dp,0.05_dp)
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),cmplx(a,0.0_dp,dp),cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,a,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,a,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,a,cx,zf=last,status=code)
                    else
                        actual=lfilter(b,a,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),ca,cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,ca,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,ca,x,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),ca,cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,ca,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,ca,cx,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,cmplx(a,0.0_dp,dp),cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,a,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,a,x,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,cmplx(a,0.0_dp,dp),cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,a,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,a,cx,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,ca,cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,ca,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,ca,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,ca,x,zf=last,status=code)
                    else
                        actual=lfilter(cb,ca,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
            end do
        end do
    end block
    block
        real(dp) :: x(2,2,16)
        complex(dp) :: cx(2,2,16),seed(2,2,1)
        complex(dp), allocatable :: actual(:,:,:),reference(:,:,:)
        complex(dp), allocatable :: last(:,:,:),reference_last(:,:,:)
        x=reshape([(sin(0.17_dp*real(k,dp)),k=1,64)],[2,2,16])
        cx=cmplx(x,0.2_dp*x,dp)
        do s=0,1
            do t=0,1
                seed=(0.0_dp,0.0_dp)
                if(s==1)seed=(0.125_dp,0.05_dp)
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),cmplx(a,0.0_dp,dp),cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,a,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,a,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,a,cx,zf=last,status=code)
                    else
                        actual=lfilter(b,a,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),ca,cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,ca,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,ca,x,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cmplx(b,0.0_dp,dp),ca,cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(b,ca,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(b,ca,cx,zf=last,status=code)
                    else
                        actual=lfilter(b,ca,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,cmplx(a,0.0_dp,dp),cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,a,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,a,x,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,cmplx(a,0.0_dp,dp),cx, &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,a,cx,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,cx,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,a,cx,zf=last,status=code)
                    else
                        actual=lfilter(cb,a,cx,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
                reference=lfilter( &
                    cb,ca,cmplx(x,0.0_dp,dp), &
                    zi=seed,zf=reference_last,status=reference_status)
                if(s==1)then
                    if(t==1)then
                        actual=lfilter(cb,ca,x,zi=seed,zf=last,status=code)
                    else
                        actual=lfilter(cb,ca,x,zi=seed,status=code)
                    end if
                else
                    if(t==1)then
                        actual=lfilter(cb,ca,x,zf=last,status=code)
                    else
                        actual=lfilter(cb,ca,x,status=code)
                    end if
                end if
                if(code/=0.or.reference_status/=0)error stop "filter completion"
                if(any(shape(actual)/=shape(reference)))error stop "filter shape"
                if(any(abs(actual-reference)>4.0e-12_dp))error stop "filter values"
                if(t==1)then
                    if(any(shape(last)/=shape(reference_last)))error stop "state shape"
                    if(any(abs(last-reference_last)>4.0e-12_dp))error stop "state values"
                end if
            end do
        end do
    end block
    print '(a)', "test_signal_lfilter_optional_states: PASS"
end program test_signal_lfilter_optional_states
