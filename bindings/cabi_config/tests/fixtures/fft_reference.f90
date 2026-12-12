! SPDX-License-Identifier: MIT
program fft_reference
    use scifort_kinds, only: dp
    use scifort_fft
    implicit none
    real(dp) :: xr1(8),xr2(3,4),value
    complex(dp) :: xc1(8),xc2(3,4)
    real(dp), allocatable :: yr1(:),yr2(:,:)
    complex(dp), allocatable :: yc1(:),yc2(:,:)
    integer :: i,status,integer_value
    xr1=[(real(i,dp),i=1,8)]
    xr2=reshape([(real(i,dp),i=1,12)],[3,4])
    xc1=cmplx(xr1,.1_dp*xr1(8:1:-1),dp)
    xc2=cmplx(xr2,.1_dp*reshape([(real(i,dp),i=12,1,-1)],[3,4]),dp)
    status=0
    yc1=fft( &
        x=xr1, &
        status=status)
    call emit_complex('fft_real',yc1)
    status=0
    yc1=ifft( &
        x=xr1, &
        status=status)
    call emit_complex('ifft_real',yc1)
    status=0
    yr1=irfft( &
        x=xr1, &
        status=status)
    call emit_real('irfft_real',yr1)
    status=0
    yr1=hfft( &
        x=xr1, &
        status=status)
    call emit_real('hfft_real',yr1)
    status=0
    yr1=dct( &
        x=xr1, &
        status=status)
    call emit_real('dct_real',yr1)
    status=0
    yr1=idct( &
        x=xr1, &
        status=status)
    call emit_real('idct_real',yr1)
    status=0
    yr1=dst( &
        x=xr1, &
        status=status)
    call emit_real('dst_real',yr1)
    status=0
    yr1=idst( &
        x=xr1, &
        status=status)
    call emit_real('idst_real',yr1)
    status=0
    yr1=fftshift( &
        x=xr1)
    call emit_real('fftshift_real',yr1)
    status=0
    yr1=ifftshift( &
        x=xr1)
    call emit_real('ifftshift_real',yr1)
    status=0
    yc1=rfft( &
        x=xr1, &
        status=status)
    call emit_complex('rfft',yc1)
    status=0
    yc1=ihfft( &
        x=xr1, &
        status=status)
    call emit_complex('ihfft',yc1)
    status=0
    yc1=fft( &
        x=xc1, &
        status=status)
    call emit_complex('fft_complex',yc1)
    status=0
    yc1=ifft( &
        x=xc1, &
        status=status)
    call emit_complex('ifft_complex',yc1)
    status=0
    yr1=irfft( &
        x=xc1, &
        status=status)
    call emit_real('irfft_complex',yr1)
    status=0
    yr1=hfft( &
        x=xc1, &
        status=status)
    call emit_real('hfft_complex',yr1)
    status=0
    yc1=dct( &
        x=xc1, &
        status=status)
    call emit_complex('dct_complex',yc1)
    status=0
    yc1=idct( &
        x=xc1, &
        status=status)
    call emit_complex('idct_complex',yc1)
    status=0
    yc1=dst( &
        x=xc1, &
        status=status)
    call emit_complex('dst_complex',yc1)
    status=0
    yc1=idst( &
        x=xc1, &
        status=status)
    call emit_complex('idst_complex',yc1)
    status=0
    yc1=fftshift( &
        x=xc1)
    call emit_complex('fftshift_complex',yc1)
    status=0
    yc1=ifftshift( &
        x=xc1)
    call emit_complex('ifftshift_complex',yc1)
    status=0
    yr1=fftfreq( &
        n=8, &
        status=status)
    call emit_real('fftfreq',yr1)
    status=0
    yr1=rfftfreq( &
        n=8, &
        status=status)
    call emit_real('rfftfreq',yr1)
    status=0
    integer_value=next_fast_len( &
        target=16, &
        status=status)
    call emit_real('next_fast_len',[real(integer_value,dp)])
    status=0
    integer_value=prev_fast_len( &
        target=16, &
        status=status)
    call emit_real('prev_fast_len',[real(integer_value,dp)])
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call fftn( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('fftn_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call ifftn( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('ifftn_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call irfftn( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('irfftn_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call hfftn( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('hfftn_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call dctn( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('dctn_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call idctn( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('idctn_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call dstn( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('dstn_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call idstn( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('idstn_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call fftshift_nd( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('fftshift_nd_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call ifftshift_nd( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('ifftshift_nd_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,3))
    call rfftn( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('rfftn_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,3))
    call ihfftn( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('ihfftn_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call fft2( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('fft2_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call ifft2( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('ifft2_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call irfft2( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('irfft2_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call hfft2( &
        x=xr2, &
        y=yr2, &
        status=status)
    call emit_real('hfft2_real',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,3))
    call rfft2( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('rfft2_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,3))
    call ihfft2( &
        x=xr2, &
        y=yc2, &
        status=status)
    call emit_complex('ihfft2_real',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call fftn( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('fftn_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call ifftn( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('ifftn_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call irfftn( &
        x=xc2, &
        y=yr2, &
        status=status)
    call emit_real('irfftn_complex',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call hfftn( &
        x=xc2, &
        y=yr2, &
        status=status)
    call emit_real('hfftn_complex',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call dctn( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('dctn_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call idctn( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('idctn_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call dstn( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('dstn_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call idstn( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('idstn_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call fftshift_nd( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('fftshift_nd_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call ifftshift_nd( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('ifftshift_nd_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call fft2( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('fft2_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yc2)) deallocate(yc2)
    allocate(yc2(3,4))
    call ifft2( &
        x=xc2, &
        y=yc2, &
        status=status)
    call emit_complex('ifft2_complex',reshape(yc2,[size(yc2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call irfft2( &
        x=xc2, &
        y=yr2, &
        status=status)
    call emit_real('irfft2_complex',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,6))
    call hfft2( &
        x=xc2, &
        y=yr2, &
        status=status)
    call emit_real('hfft2_complex',reshape(yr2,[size(yr2)]))
    status=0
    yr1=fht( &
        a=xr1, &
        dln=.2_dp, &
        mu=.5_dp, &
        status=status)
    call emit_real('fht',yr1)
    status=0
    yr1=ifht( &
        a=xr1, &
        dln=.2_dp, &
        mu=.5_dp, &
        status=status)
    call emit_real('ifht',yr1)
    status=0
    value=fhtoffset( &
        dln=.2_dp, &
        mu=.5_dp, &
        status=status)
    call emit_real('fhtoffset',[real(value,dp)])
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call fht_nd( &
        a=xr2, &
        b=yr2, &
        dln=.2_dp, &
        mu=.5_dp, &
        status=status)
    call emit_real('fht_nd',reshape(yr2,[size(yr2)]))
    status=0
    if (allocated(yr2)) deallocate(yr2)
    allocate(yr2(3,4))
    call ifht_nd( &
        a=xr2, &
        b=yr2, &
        dln=.2_dp, &
        mu=.5_dp, &
        status=status)
    call emit_real('ifht_nd',reshape(yr2,[size(yr2)]))
contains
    subroutine emit_real(name,values)
        character(*), intent(in) :: name !! independent native case name
        real(dp), intent(in) :: values(:) !! unrestricted serialized result values
        if (status/=0) error stop 'native FFT reference failed'
        write(*,'(a,1x,a,*(1x,es25.17))') name,'real',values
    end subroutine emit_real
    subroutine emit_complex(name,values)
        character(*), intent(in) :: name !! independent native case name
        complex(dp), intent(in) :: values(:) !! unrestricted serialized complex result values
        real(dp) :: components(2*size(values))
        components(1::2)=real(values,dp)
        components(2::2)=aimag(values)
        if (status/=0) error stop 'native FFT reference failed'
        write(*,'(a,1x,a,*(1x,es25.17))') name,'complex',components
    end subroutine emit_complex
end program fft_reference
