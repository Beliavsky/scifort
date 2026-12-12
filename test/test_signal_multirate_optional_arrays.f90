! SPDX-License-Identifier: MIT
program test_signal_multirate_optional_arrays
    use scifort_kinds, only: dp
    use scifort_signal_resample, only: resample_poly
    use scifort_signal_fourier_resample, only: resample
    use scifort_signal_detrend, only: detrend
    implicit none
    integer :: k, code, mask
    real(dp) :: taps(3)=[0.1_dp,0.6_dp,0.1_dp], weights(2)=[0.5_dp,0.5_dp]
    complex(dp) :: ctaps(3)
    ctaps=cmplx(taps,0.1_dp*taps,dp)
    block
        real(dp) :: x(48)
        real(dp), allocatable :: y(:)
        complex(dp), allocatable :: cy(:)
        x=reshape([(sin(real(k,dp)*0.17_dp),k=1,48)],[48])
        do mask=0,3
            select case(mask)
            case(0)
                y=resample_poly(x,2,3,status=code)
            case(1)
                y=resample_poly(x,2,3,taps=taps,status=code)
            case(2)
                y=resample_poly(x,2,3,window='general_cosine',window_coefficients=weights,status=code)
            case(3)
                y=resample_poly(x,2,3,taps=taps,window='general_cosine',window_coefficients=weights,status=code)
            end select
            if(mask==3)then
                if(code==0)error stop "conflicting kernel/window options"
            else
                if(code/=0)error stop "polyphase optional arrays"
                if(size(y,1)/=32)error stop "polyphase output extent"
            end if
        end do
        cy=resample_poly(x,2,3,taps=ctaps,status=code)
        if(code/=0)error stop "complex kernel optional window absence"
        if(size(cy,1)/=32)error stop "complex kernel extent"
        y=resample(x,31,status=code)
        if(code/=0)error stop "Fourier optional arrays"
        if(size(y,1)/=31)error stop "Fourier output extent"
        y=detrend(x,status=code)
        if(code/=0)error stop "detrend absent breakpoints"
    end block
    block
        real(dp) :: x(2,48)
        real(dp), allocatable :: y(:,:)
        complex(dp), allocatable :: cy(:,:)
        x=reshape([(sin(real(k,dp)*0.17_dp),k=1,96)],[2,48])
        do mask=0,3
            select case(mask)
            case(0)
                y=resample_poly(x,2,3,axis=2,status=code)
            case(1)
                y=resample_poly(x,2,3,axis=2,taps=taps,status=code)
            case(2)
                y=resample_poly(x,2,3,axis=2,window='general_cosine',window_coefficients=weights,status=code)
            case(3)
                y=resample_poly(x,2,3,axis=2,taps=taps,window='general_cosine',window_coefficients=weights,status=code)
            end select
            if(mask==3)then
                if(code==0)error stop "conflicting kernel/window options"
            else
                if(code/=0)error stop "polyphase optional arrays"
                if(size(y,2)/=32)error stop "polyphase output extent"
            end if
        end do
        cy=resample_poly(x,2,3,taps=ctaps,axis=2,status=code)
        if(code/=0)error stop "complex kernel optional window absence"
        if(size(cy,2)/=32)error stop "complex kernel extent"
        y=resample(x,31,axis=2,status=code)
        if(code/=0)error stop "Fourier optional arrays"
        if(size(y,2)/=31)error stop "Fourier output extent"
        y=detrend(x,axis=2,status=code)
        if(code/=0)error stop "detrend absent breakpoints"
    end block
    block
        real(dp) :: x(2,1,48)
        real(dp), allocatable :: y(:,:,:)
        complex(dp), allocatable :: cy(:,:,:)
        x=reshape([(sin(real(k,dp)*0.17_dp),k=1,96)],[2,1,48])
        do mask=0,3
            select case(mask)
            case(0)
                y=resample_poly(x,2,3,axis=3,status=code)
            case(1)
                y=resample_poly(x,2,3,axis=3,taps=taps,status=code)
            case(2)
                y=resample_poly(x,2,3,axis=3,window='general_cosine',window_coefficients=weights,status=code)
            case(3)
                y=resample_poly(x,2,3,axis=3,taps=taps,window='general_cosine',window_coefficients=weights,status=code)
            end select
            if(mask==3)then
                if(code==0)error stop "conflicting kernel/window options"
            else
                if(code/=0)error stop "polyphase optional arrays"
                if(size(y,3)/=32)error stop "polyphase output extent"
            end if
        end do
        cy=resample_poly(x,2,3,taps=ctaps,axis=3,status=code)
        if(code/=0)error stop "complex kernel optional window absence"
        if(size(cy,3)/=32)error stop "complex kernel extent"
        y=resample(x,31,axis=3,status=code)
        if(code/=0)error stop "Fourier optional arrays"
        if(size(y,3)/=31)error stop "Fourier output extent"
        y=detrend(x,axis=3,status=code)
        if(code/=0)error stop "detrend absent breakpoints"
    end block
    block
        complex(dp) :: x(48)
        complex(dp), allocatable :: y(:)
        complex(dp), allocatable :: cy(:)
        x=cmplx(reshape([(sin(real(k,dp)*0.17_dp),k=1,48)],[48]),0.1_dp,dp)
        do mask=0,3
            select case(mask)
            case(0)
                y=resample_poly(x,2,3,status=code)
            case(1)
                y=resample_poly(x,2,3,taps=taps,status=code)
            case(2)
                y=resample_poly(x,2,3,window='general_cosine',window_coefficients=weights,status=code)
            case(3)
                y=resample_poly(x,2,3,taps=taps,window='general_cosine',window_coefficients=weights,status=code)
            end select
            if(mask==3)then
                if(code==0)error stop "conflicting kernel/window options"
            else
                if(code/=0)error stop "polyphase optional arrays"
                if(size(y,1)/=32)error stop "polyphase output extent"
            end if
        end do
        cy=resample_poly(x,2,3,taps=ctaps,status=code)
        if(code/=0)error stop "complex kernel optional window absence"
        if(size(cy,1)/=32)error stop "complex kernel extent"
        y=resample(x,31,status=code)
        if(code/=0)error stop "Fourier optional arrays"
        if(size(y,1)/=31)error stop "Fourier output extent"
        y=detrend(x,status=code)
        if(code/=0)error stop "detrend absent breakpoints"
    end block
    block
        complex(dp) :: x(2,48)
        complex(dp), allocatable :: y(:,:)
        complex(dp), allocatable :: cy(:,:)
        x=cmplx(reshape([(sin(real(k,dp)*0.17_dp),k=1,96)],[2,48]),0.1_dp,dp)
        do mask=0,3
            select case(mask)
            case(0)
                y=resample_poly(x,2,3,axis=2,status=code)
            case(1)
                y=resample_poly(x,2,3,axis=2,taps=taps,status=code)
            case(2)
                y=resample_poly(x,2,3,axis=2,window='general_cosine',window_coefficients=weights,status=code)
            case(3)
                y=resample_poly(x,2,3,axis=2,taps=taps,window='general_cosine',window_coefficients=weights,status=code)
            end select
            if(mask==3)then
                if(code==0)error stop "conflicting kernel/window options"
            else
                if(code/=0)error stop "polyphase optional arrays"
                if(size(y,2)/=32)error stop "polyphase output extent"
            end if
        end do
        cy=resample_poly(x,2,3,taps=ctaps,axis=2,status=code)
        if(code/=0)error stop "complex kernel optional window absence"
        if(size(cy,2)/=32)error stop "complex kernel extent"
        y=resample(x,31,axis=2,status=code)
        if(code/=0)error stop "Fourier optional arrays"
        if(size(y,2)/=31)error stop "Fourier output extent"
        y=detrend(x,axis=2,status=code)
        if(code/=0)error stop "detrend absent breakpoints"
    end block
    block
        complex(dp) :: x(2,1,48)
        complex(dp), allocatable :: y(:,:,:)
        complex(dp), allocatable :: cy(:,:,:)
        x=cmplx(reshape([(sin(real(k,dp)*0.17_dp),k=1,96)],[2,1,48]),0.1_dp,dp)
        do mask=0,3
            select case(mask)
            case(0)
                y=resample_poly(x,2,3,axis=3,status=code)
            case(1)
                y=resample_poly(x,2,3,axis=3,taps=taps,status=code)
            case(2)
                y=resample_poly(x,2,3,axis=3,window='general_cosine',window_coefficients=weights,status=code)
            case(3)
                y=resample_poly(x,2,3,axis=3,taps=taps,window='general_cosine',window_coefficients=weights,status=code)
            end select
            if(mask==3)then
                if(code==0)error stop "conflicting kernel/window options"
            else
                if(code/=0)error stop "polyphase optional arrays"
                if(size(y,3)/=32)error stop "polyphase output extent"
            end if
        end do
        cy=resample_poly(x,2,3,taps=ctaps,axis=3,status=code)
        if(code/=0)error stop "complex kernel optional window absence"
        if(size(cy,3)/=32)error stop "complex kernel extent"
        y=resample(x,31,axis=3,status=code)
        if(code/=0)error stop "Fourier optional arrays"
        if(size(y,3)/=31)error stop "Fourier output extent"
        y=detrend(x,axis=3,status=code)
        if(code/=0)error stop "detrend absent breakpoints"
    end block
    print "(a)", "test_signal_multirate_optional_arrays: PASS"
end program
