! SPDX-License-Identifier: MIT
module scifort_fft_plan_bridge
    use iso_c_binding, only: c_ptr,c_loc,c_f_pointer,c_associated,c_null_ptr
    use scifort_kinds, only: dp
    use scifort_signal_spectral, only: fft_plan
    implicit none
    private
    public :: plan_create,plan_destroy,plan_initialize,plan_clear,plan_length,plan_execute
contains
    recursive subroutine plan_create(n,handle,status)
        !! Allocate one caller-owned plan; an absent n leaves it uninitialized.
        integer, intent(in), optional :: n !! positive transform length when present
        type(c_ptr), intent(out) :: handle !! owning opaque plan; null on failure
        integer, intent(out) :: status !! native initialization status; 2 allocation failure
        type(fft_plan), pointer :: plan
        integer :: info
        handle=c_null_ptr
        status=2
        allocate(plan,stat=info)
        if (info/=0) return
        status=0
        if (present(n)) call plan%initialize(n,status)
        if (status/=0) then
            deallocate(plan)
            return
        end if
        handle=c_loc(plan)
    end subroutine plan_create

    recursive subroutine plan_destroy(handle,status)
        !! Release the owning plan and null its slot; repeated null destruction succeeds.
        type(c_ptr), intent(inout) :: handle !! owning handle slot; aliases become invalid
        integer, intent(out) :: status !! zero on success, including a null handle
        type(fft_plan), pointer :: plan
        if (c_associated(handle)) then
            call c_f_pointer(handle,plan)
            deallocate(plan)
            handle=c_null_ptr
        end if
        status=0
    end subroutine plan_destroy

    recursive subroutine plan_initialize(handle,n,status)
        !! Reinitialize the same plan; native failure preserves its previous preparation.
        type(c_ptr), intent(in) :: handle !! live plan handle; null returns status 9
        integer, intent(in) :: n !! positive complex transform length
        integer, intent(out) :: status !! native initialization status; 9 null handle
        type(fft_plan), pointer :: plan
        status=9
        if (.not.c_associated(handle)) return
        call c_f_pointer(handle,plan)
        call plan%initialize(n,status)
    end subroutine plan_initialize

    recursive subroutine plan_clear(handle,status)
        !! Release reusable transform storage while keeping the owning object alive.
        type(c_ptr), intent(in) :: handle !! live plan handle; null returns status 9
        integer, intent(out) :: status !! zero success; 9 null handle
        type(fft_plan), pointer :: plan
        status=9
        if (.not.c_associated(handle)) return
        call c_f_pointer(handle,plan)
        call plan%clear()
        status=0
    end subroutine plan_clear

    recursive subroutine plan_length(handle,n,status)
        !! Query prepared length; zero denotes a live uninitialized or cleared plan.
        type(c_ptr), intent(in) :: handle !! live plan handle; null returns status 9
        integer, intent(out) :: n !! prepared transform length; zero when uninitialized
        integer, intent(out) :: status !! zero success; 9 null handle
        type(fft_plan), pointer :: plan
        n=0
        status=9
        if (.not.c_associated(handle)) return
        call c_f_pointer(handle,plan)
        n=plan%length()
        status=0
    end subroutine plan_length

    recursive subroutine plan_execute(handle,x,inverse,y,status)
        !! Execute through one owned native plan without overwriting the input samples.
        !! @dimension n = size(x,1)
        !! @require n >= 0
        !! Successful calls require n=the positive prepared plan length.
        !! Separate plan objects support independent calls; sharing one mutable plan needs synchronization.
        type(c_ptr), intent(in) :: handle !! live prepared plan; null returns status 9
        complex(dp), intent(in) :: x(:) !! shape (n); samples or spectrum; native nonfinite behavior
        logical, intent(in) :: inverse !! inverse and division by n when true; unscaled forward otherwise
        complex(dp), intent(out) :: y(:) !! shape (n); transformed values on success
        integer, intent(out) :: status !! native plan status; 9 null handle or output shape mismatch
        type(fft_plan), pointer :: plan
        complex(dp), allocatable :: work(:)
        integer :: info
        y=0
        status=9
        if (.not.c_associated(handle).or.size(y)/=size(x)) return
        call c_f_pointer(handle,plan)
        status=2
        allocate(work(size(x)),stat=info)
        if (info/=0) return
        work=x
        if (inverse) then
            call plan%inverse(work,status)
        else
            call plan%execute(work,status)
        end if
        if (status==0) y=work
    end subroutine plan_execute
end module scifort_fft_plan_bridge
