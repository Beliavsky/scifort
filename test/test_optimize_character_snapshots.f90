! SPDX-License-Identifier: MIT
program test_optimize_character_snapshots
    use scifort_optimize_elementwise_batch, only : elementwise_typed_argument, &
        elementwise_typed_argument_from, elementwise_broadcast_typed_argument_list, &
        elementwise_pack_typed_arguments
    implicit none
    type(elementwise_typed_argument) :: snapshot, copied, args(1)
    type(elementwise_typed_argument), allocatable :: packed(:)
    character(len=4) :: words(4), matrix(2,2)
    character(len=4) :: high(2,1,1,1,1,1,1,1,1,1,1,1,1,1,1)
    character(len=0) :: zero(2)
    character(len=4) :: empty(0)
    integer, allocatable :: indices(:,:)
    logical :: valid

    words = ['low ', 'high', 'left', 'next']
    snapshot = elementwise_typed_argument_from(words)
    copied = snapshot
    words = 'gone'
    call expect(snapshot, ['low ', 'high', 'left', 'next'])
    call expect(copied, ['low ', 'high', 'left', 'next'])
    snapshot = elementwise_typed_argument_from('high')
    call expect(snapshot, ['high'])
    words = ['low ', 'skip', 'high', 'skip']
    snapshot = elementwise_typed_argument_from(words(1:4:2))
    call expect(snapshot, ['low ', 'high'])
    matrix = reshape(['low ', 'high', 'left', 'next'], [2,2])
    snapshot = elementwise_typed_argument_from(matrix)
    call expect(snapshot, ['low ', 'high', 'left', 'next'])
    high = reshape(['low ', 'high'], shape(high))
    snapshot = elementwise_typed_argument_from(high)
    call expect(snapshot, ['low ', 'high'])
    snapshot = elementwise_typed_argument_from(zero)
    call expect(snapshot, zero)
    snapshot = elementwise_typed_argument_from(empty)
    call expect(snapshot, empty)

    args(1) = elementwise_typed_argument_from(['low ', 'high'])
    valid = .true.
    call elementwise_broadcast_typed_argument_list(args, [3,2], indices, valid)
    if (.not. valid) error stop 'character broadcast rejected'
    if (any(indices(1,:) /= [1,1,1,2,2,2])) error stop 'incorrect broadcast offsets'
    call elementwise_pack_typed_arguments(args, indices(:,[6,1,6]), packed)
    call expect(packed(1), ['high', 'low ', 'high'])
    call expect(args(1), ['low ', 'high'])
    args(1) = elementwise_typed_argument_from(zero)
    call elementwise_pack_typed_arguments(args, indices(:,[6,1,6]), packed)
    call expect(packed(1), [character(len=0) :: '', '', ''])
    print '(a)', 'test_optimize_character_snapshots: PASS'
contains
    subroutine expect(arg, values)
        !! n=size(values)>=0; every snapshot scalar retains its character length.
        type(elementwise_typed_argument), intent(in) :: arg !! snapshot with n owned scalars
        character(len=*), intent(in) :: values(:) !! shape (n); expected element order
        integer :: i

        if (.not. allocated(arg%values)) error stop 'missing character snapshot'
        if (size(arg%values) /= size(values)) error stop 'incorrect snapshot size'
        do i=1,size(values)
            if (.not. allocated(arg%values(i)%value)) error stop 'missing character scalar'
            select type(value => arg%values(i)%value)
            type is(character(len=*))
                if (len(value) /= len(values)) error stop 'incorrect character length'
                if (value /= values(i)) error stop 'incorrect character payload'
            class default
                error stop 'incorrect character dynamic type'
            end select
        end do
    end subroutine expect
end program test_optimize_character_snapshots
