! SPDX-License-Identifier: MIT
program test_signal_state_interfaces
    use iso_c_binding, only: c_double, c_int, c_int64_t
    use scifort_kinds, only: dp
    use scifort_signal_state_space, only: tf2ss, state_space_result
    use scifort_signal_tf_normalize, only: normalize, normalized_tf_result
    use scifort_signal_abcd_normalize, only: abcd_normalize
    use scifort_signal_cont2discrete, only: cont2discrete, discrete_state_space_result, &
        matrix_exp_pade
    use scifort_c_api_generated_signal_state_space, only: &
        c_tf2ss => scifort_signal_state_space_tf2ss_real
    use scifort_c_api_generated_signal_tf_normalize, only: &
        c_normalize => scifort_signal_tf_normalize_normalize_rr
    use scifort_c_api_generated_signal_abcd_normalize, only: &
        c_abcd => scifort_signal_abcd_normalize_abcd_normalize_real
    use scifort_c_api_generated_signal_cont2discrete, only: &
        c_discrete => scifort_signal_cont2discrete_ss_real
    use scifort_c_api_generated_signal_matrix_exp, only: &
        c_exp => scifort_signal_matrix_exp_matrix_exp_pade
    implicit none
    type(state_space_result) :: ss
    type(discrete_state_space_result) :: sd
    type(normalized_tf_result) :: tf
    real(c_double) :: num(2), den(3), a(2,2), b(2,1), c(1,2), d(1,1), dt
    real(c_double) :: oa(2,2,2), ob(2,2,1), oc(2,1,2), od(2,1,1)
    real(c_double) :: nb(2,1,2), na(2,3), packed(2,2,2), exponential(2,2,2)
    complex(dp), allocatable :: expected(:,:)
    complex(dp) :: matrix(2,2)
    integer(c_int) :: status, ar, ac, br, bc, cr, cc, dr, dc, trimmed
    integer :: info

    num=[0.2_c_double,1.0_c_double]
    den=[1.0_c_double,3.0_c_double,2.0_c_double]
    ss=tf2ss(num,den)
    call c_tf2ss(2,3,2,2,2,1,1,2,1,1,num,den,oa,ar,ac,ob,br,bc,oc,cr,cc,od,dr,dc,status)
    call check(status==ss%status .and. status==0,'tf2ss status')
    call check(all([ar,ac,br,bc,cr,cc,dr,dc]==[2,2,2,1,1,2,1,1]),'tf2ss extents')
    call compare(ss%a,oa,'tf2ss A')
    call compare(ss%b,ob,'tf2ss B')
    call compare(ss%c,oc,'tf2ss C')
    call compare(ss%d,od,'tf2ss D')

    tf=normalize(num,den)
    call c_normalize(2,3,1,2,3,num,den,nb,br,bc,na,ar,trimmed,status)
    call check(status==tf%status .and. status==0,'normalize status')
    call check(trimmed==tf%trimmed,'normalize trimmed')
    call compare(tf%b,nb,'normalize numerator')
    call compare(reshape(tf%a,[3,1]),reshape(na,[2,3,1]),'normalize denominator')

    a=real(ss%a,c_double)
    b=real(ss%b,c_double)
    c=real(ss%c,c_double)
    d=real(ss%d,c_double)
    ss=abcd_normalize(a,b,c,d)
    call c_abcd(2,2,2,1,1,2,1,1,2,2,2,1,1,2,1,1,1,a,1,b,1,c,1,d, &
        oa,ar,ac,ob,br,bc,oc,cr,cc,od,dr,dc,status)
    call check(status==ss%status .and. status==0,'abcd status')
    call compare(ss%a,oa,'abcd A')
    call compare(ss%b,ob,'abcd B')
    call compare(ss%c,oc,'abcd C')
    call compare(ss%d,od,'abcd D')

    sd=cont2discrete(a,b,c,d,0.2_dp)
    call c_discrete(2,2,2,1,1,2,1,1,2,2,2,1,1,2,1,1,a,b,c,d,0.2_c_double, &
        0,0,0,0.0_c_double,oa,ar,ac,ob,br,bc,oc,cr,cc,od,dr,dc,dt,status)
    call check(status==sd%status .and. status==0,'discrete status')
    call check(dt==sd%dt,'discrete interval')
    call compare(sd%a,oa,'discrete A')
    call compare(sd%b,ob,'discrete B')
    call compare(sd%c,oc,'discrete C')
    call compare(sd%d,od,'discrete D')

    matrix=cmplx(a,0.1_dp,dp)
    packed(1,:,:)=real(matrix,c_double)
    packed(2,:,:)=aimag(matrix)
    call matrix_exp_pade(matrix,expected,info)
    call c_exp(2,2,2,2,packed,exponential,status,ar,ac)
    call check(info==status .and. status==0,'exponential status')
    call compare(expected,exponential,'matrix exponential')
    print '(a)', 'Native/C state-space, normalization and discretization bits agree.'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! condition that must hold
        character(*), intent(in) :: label !! assertion description
        if (.not.ok) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check

    subroutine compare(native,interleaved,label)
        !! n=size(native,1)>=0; m=size(native,2)>=0; empty extents are permitted.
        complex(dp), intent(in) :: native(:,:) !! shape (n,m); native result
        real(c_double), intent(in) :: interleaved(:,:,:) !! shape (2,n,m); C result
        character(*), intent(in) :: label !! assertion description
        real(c_double) :: reference(2,size(native,1),size(native,2))
        reference(1,:,:)=real(native,c_double)
        reference(2,:,:)=aimag(native)
        call check(all(shape(interleaved)==shape(reference)),label//' shape')
        call check(all(transfer(interleaved,[0_c_int64_t],size(reference))== &
            transfer(reference,[0_c_int64_t],size(reference))),label//' bits')
    end subroutine compare
end program test_signal_state_interfaces
