! SPDX-License-Identifier: MIT
program test_signal_frequency_interfaces
    use iso_c_binding, only: c_double, c_int, c_int64_t, c_ptr, c_null_ptr, c_associated
    use scifort_kinds, only: dp
    use scifort_signal_design, only: frequency_response
    use scifort_signal_lti_frequency, only: freqresp, freqresp_mimo, &
        prepare_mimo_frequency, mimo_frequency_plan, mimo_frequency_response
    use scifort_c_api_generated_signal_lti_frequency, only: &
        c_response => scifort_signal_lti_frequency_freqresp_real_ss, &
        c_create => scifort_signal_lti_frequency_plan_create, &
        c_prepare => scifort_signal_lti_frequency_prepare_mimo_frequency_real, &
        c_plan_response => scifort_signal_lti_frequency_freqresp_mimo_plan, &
        c_destroy => scifort_signal_lti_frequency_plan_destroy
    implicit none
    type(frequency_response) :: native
    type(mimo_frequency_plan) :: plan
    type(mimo_frequency_response) :: complete
    type(c_ptr) :: handle
    real(c_double) :: a(2,2), b(2,1), c(1,2), d(1,1), w(3), frequencies(3)
    real(c_double) :: packed(2,3), reference(2,3), mimo(2,1,1,3)
    integer(c_int) :: status, used(4), unused(1)

    a=reshape([-1.0_c_double,0.0_c_double,0.2_c_double,-2.0_c_double],[2,2])
    b(:,1)=[1.0_c_double,0.5_c_double]
    c(1,:)=[1.0_c_double,0.3_c_double]
    d=0.1_c_double
    w=[0.2_c_double,0.5_c_double,1.1_c_double]
    native=freqresp(a,b,c,d,w=w)
    call c_response(2,2,2,1,1,2,1,1,3,3,3,a,b,c,d,1,w,0,0, &
        frequencies,used(1),packed,used(2),status)
    call check(status==native%status .and. status==0,'SISO completion')
    call check(all(used(1:2)==3),'SISO extents')
    call check(all(transfer(frequencies,[0_c_int64_t],3)== &
        transfer(native%frequencies,[0_c_int64_t],3)),'SISO frequency bits')
    reference(1,:)=real(native%response,c_double)
    reference(2,:)=aimag(native%response)
    call check(all(transfer(reference,[0_c_int64_t],6)== &
        transfer(packed,[0_c_int64_t],6)),'SISO response bits')

    plan=prepare_mimo_frequency(a,b,c,d)
    complete=freqresp_mimo(plan,w=w)
    handle=c_null_ptr
    unused=1
    call c_create(handle,status)
    call check(status==0 .and. c_associated(handle),'create plan')
    call c_prepare(2,2,2,1,1,2,1,1,a,b,c,d,0,0,handle,status)
    call check(status==0,'prepare plan')
    call c_plan_response(3,0,0,3,1,1,3,handle,1,w,0,0,0,unused,0,unused, &
        frequencies,used(1),mimo,used(2),used(3),used(4),status)
    call check(status==complete%status .and. status==0,'plan completion')
    call check(all(used==[3,1,1,3]),'plan extents')
    reference(1,:)=real(complete%response(1,1,:),c_double)
    reference(2,:)=aimag(complete%response(1,1,:))
    call check(all(transfer(reference,[0_c_int64_t],6)== &
        transfer(mimo,[0_c_int64_t],6)),'plan response bits')
    call c_destroy(handle,status)
    call check(status==0 .and. .not.c_associated(handle),'destroy plan')
    call c_destroy(handle,status)
    call check(status==0,'repeated null destruction')
    print '(a)', 'Native/C LTI frequency response and plan bits agree.'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok !! condition that must hold
        character(*), intent(in) :: label !! assertion description
        if (.not.ok) then
            print '(a)', 'FAIL: '//label
            error stop 1
        end if
    end subroutine check
end program test_signal_frequency_interfaces
