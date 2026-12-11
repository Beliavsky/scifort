! SPDX-License-Identifier: MIT
module scifort_block_diag_bridge
    use iso_c_binding, only: c_ptr,c_loc,c_f_pointer,c_associated,c_null_ptr
    use iso_fortran_env, only: int32,int64
    use scifort_kinds, only: dp
    use scifort_linalg_block_diag, only: linalg_block,as_block,block_diag,block_diag_shape
    implicit none
    private
    public :: block_i32,block_i64,block_real,block_complex,block_release,blocks_shape
    public :: block_diag_i32_2,block_diag_i32_3,block_diag_i64_2,block_diag_i64_3
    public :: block_diag_real_2,block_diag_real_3,block_diag_complex_2,block_diag_complex_3
contains
    recursive subroutine block_i32(values,input_rank,batches,rows,cols,handle,status)
        !! Copy scalar, row-vector, matrix or leading-batch values into a native tagged block.
        !! @dimension count = size(values,1)
        !! @require count >= 0
        !! count=batches*rows*cols must fit a default integer; extents are nonnegative.
        !! Rank 0 requires all extents 1; rank 1 requires batches=rows=1; rank 2 requires batches=1.
        integer(int32), intent(in) :: values(:) !! shape (count); column-major input entries
        integer, intent(in) :: input_rank !! original rank: 0 scalar, 1 vector, 2 matrix, 3 batch
        integer, intent(in) :: batches !! leading extent; 1 for ranks below 3
        integer, intent(in) :: rows !! block rows; 1 for scalar or vector inputs
        integer, intent(in) :: cols !! block columns; 1 for a scalar
        type(c_ptr), intent(out) :: handle !! owning native block; null on failure
        integer, intent(out) :: status !! 0 success; 1 geometry; 6 object allocation failure
        type(linalg_block), pointer :: block
        integer :: info
        integer(int64) :: count
        handle=c_null_ptr
        status=1
        if (input_rank<0 .or. input_rank>3) return
        if (min(batches,rows,cols)<0) return
        if (input_rank<3 .and. batches/=1) return
        if (input_rank<2 .and. rows/=1) return
        if (input_rank==0 .and. cols/=1) return
        count=int(rows,int64)*int(cols,int64)
        if (batches>0) then
            if (count>int(huge(0),int64)/int(batches,int64)) return
        end if
        count=count*int(batches,int64)
        if (count/=int(size(values),int64)) return
        allocate(block,stat=info)
        if (info/=0) then
            status=6
            return
        end if
        select case(input_rank)
        case(0)
            block=as_block(values(1))
        case(1)
            block=as_block(values)
        case(2)
            block=as_block(reshape(values,[rows,cols]))
        case(3)
            block=as_block(reshape(values,[batches,rows,cols]))
        end select
        handle=c_loc(block)
        status=0
    end subroutine block_i32

    recursive subroutine block_i64(values,input_rank,batches,rows,cols,handle,status)
        !! Copy scalar, row-vector, matrix or leading-batch values into a native tagged block.
        !! @dimension count = size(values,1)
        !! @require count >= 0
        !! count=batches*rows*cols must fit a default integer; extents are nonnegative.
        !! Rank 0 requires all extents 1; rank 1 requires batches=rows=1; rank 2 requires batches=1.
        integer(int64), intent(in) :: values(:) !! shape (count); column-major input entries
        integer, intent(in) :: input_rank !! original rank: 0 scalar, 1 vector, 2 matrix, 3 batch
        integer, intent(in) :: batches !! leading extent; 1 for ranks below 3
        integer, intent(in) :: rows !! block rows; 1 for scalar or vector inputs
        integer, intent(in) :: cols !! block columns; 1 for a scalar
        type(c_ptr), intent(out) :: handle !! owning native block; null on failure
        integer, intent(out) :: status !! 0 success; 1 geometry; 6 object allocation failure
        type(linalg_block), pointer :: block
        integer :: info
        integer(int64) :: count
        handle=c_null_ptr
        status=1
        if (input_rank<0 .or. input_rank>3) return
        if (min(batches,rows,cols)<0) return
        if (input_rank<3 .and. batches/=1) return
        if (input_rank<2 .and. rows/=1) return
        if (input_rank==0 .and. cols/=1) return
        count=int(rows,int64)*int(cols,int64)
        if (batches>0) then
            if (count>int(huge(0),int64)/int(batches,int64)) return
        end if
        count=count*int(batches,int64)
        if (count/=int(size(values),int64)) return
        allocate(block,stat=info)
        if (info/=0) then
            status=6
            return
        end if
        select case(input_rank)
        case(0)
            block=as_block(values(1))
        case(1)
            block=as_block(values)
        case(2)
            block=as_block(reshape(values,[rows,cols]))
        case(3)
            block=as_block(reshape(values,[batches,rows,cols]))
        end select
        handle=c_loc(block)
        status=0
    end subroutine block_i64

    recursive subroutine block_real(values,input_rank,batches,rows,cols,handle,status)
        !! Copy scalar, row-vector, matrix or leading-batch values into a native tagged block.
        !! @dimension count = size(values,1)
        !! @require count >= 0
        !! count=batches*rows*cols must fit a default integer; extents are nonnegative.
        !! Rank 0 requires all extents 1; rank 1 requires batches=rows=1; rank 2 requires batches=1.
        real(dp), intent(in) :: values(:) !! shape (count); column-major input entries
        integer, intent(in) :: input_rank !! original rank: 0 scalar, 1 vector, 2 matrix, 3 batch
        integer, intent(in) :: batches !! leading extent; 1 for ranks below 3
        integer, intent(in) :: rows !! block rows; 1 for scalar or vector inputs
        integer, intent(in) :: cols !! block columns; 1 for a scalar
        type(c_ptr), intent(out) :: handle !! owning native block; null on failure
        integer, intent(out) :: status !! 0 success; 1 geometry; 6 object allocation failure
        type(linalg_block), pointer :: block
        integer :: info
        integer(int64) :: count
        handle=c_null_ptr
        status=1
        if (input_rank<0 .or. input_rank>3) return
        if (min(batches,rows,cols)<0) return
        if (input_rank<3 .and. batches/=1) return
        if (input_rank<2 .and. rows/=1) return
        if (input_rank==0 .and. cols/=1) return
        count=int(rows,int64)*int(cols,int64)
        if (batches>0) then
            if (count>int(huge(0),int64)/int(batches,int64)) return
        end if
        count=count*int(batches,int64)
        if (count/=int(size(values),int64)) return
        allocate(block,stat=info)
        if (info/=0) then
            status=6
            return
        end if
        select case(input_rank)
        case(0)
            block=as_block(values(1))
        case(1)
            block=as_block(values)
        case(2)
            block=as_block(reshape(values,[rows,cols]))
        case(3)
            block=as_block(reshape(values,[batches,rows,cols]))
        end select
        handle=c_loc(block)
        status=0
    end subroutine block_real

    recursive subroutine block_complex(values,input_rank,batches,rows,cols,handle,status)
        !! Copy scalar, row-vector, matrix or leading-batch values into a native tagged block.
        !! @dimension count = size(values,1)
        !! @require count >= 0
        !! count=batches*rows*cols must fit a default integer; extents are nonnegative.
        !! Rank 0 requires all extents 1; rank 1 requires batches=rows=1; rank 2 requires batches=1.
        complex(dp), intent(in) :: values(:) !! shape (count); column-major input entries
        integer, intent(in) :: input_rank !! original rank: 0 scalar, 1 vector, 2 matrix, 3 batch
        integer, intent(in) :: batches !! leading extent; 1 for ranks below 3
        integer, intent(in) :: rows !! block rows; 1 for scalar or vector inputs
        integer, intent(in) :: cols !! block columns; 1 for a scalar
        type(c_ptr), intent(out) :: handle !! owning native block; null on failure
        integer, intent(out) :: status !! 0 success; 1 geometry; 6 object allocation failure
        type(linalg_block), pointer :: block
        integer :: info
        integer(int64) :: count
        handle=c_null_ptr
        status=1
        if (input_rank<0 .or. input_rank>3) return
        if (min(batches,rows,cols)<0) return
        if (input_rank<3 .and. batches/=1) return
        if (input_rank<2 .and. rows/=1) return
        if (input_rank==0 .and. cols/=1) return
        count=int(rows,int64)*int(cols,int64)
        if (batches>0) then
            if (count>int(huge(0),int64)/int(batches,int64)) return
        end if
        count=count*int(batches,int64)
        if (count/=int(size(values),int64)) return
        allocate(block,stat=info)
        if (info/=0) then
            status=6
            return
        end if
        select case(input_rank)
        case(0)
            block=as_block(values(1))
        case(1)
            block=as_block(values)
        case(2)
            block=as_block(reshape(values,[rows,cols]))
        case(3)
            block=as_block(reshape(values,[batches,rows,cols]))
        end select
        handle=c_loc(block)
        status=0
    end subroutine block_complex

    recursive subroutine block_release(handle,status)
        !! Release the native block and null its owning slot; null is already closed.
        type(c_ptr), intent(inout) :: handle !! owning slot; all copied aliases become invalid
        integer, intent(out) :: status !! zero, including a null slot
        type(linalg_block), pointer :: block
        if (c_associated(handle)) then
            call c_f_pointer(handle,block)
            deallocate(block)
            handle=c_null_ptr
        end if
        status=0
    end subroutine block_release

    recursive subroutine collect_blocks(handles,blocks,status)
        !! Copy borrowed tagged values for native assembly without transferring ownership.
        !! nblocks=size(handles)>=0; both lists have the same length, including zero.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); live blocks; repetitions allowed
        type(linalg_block), allocatable, intent(out) :: blocks(:) !! shape (nblocks); copied values
        integer, intent(out) :: status !! 0 success; 5 null entry; 6 array allocation failure
        type(linalg_block), pointer :: block
        integer :: i,info
        status=6
        allocate(blocks(size(handles)),stat=info)
        if (info/=0) return
        status=5
        do i=1,size(handles)
            if (.not. c_associated(handles(i))) return
            call c_f_pointer(handles(i),block)
            blocks(i)=block
        end do
        status=0
    end subroutine collect_blocks

    recursive subroutine blocks_shape(handles,output_kind,output_rank,rows,cols,batches,status)
        !! Query the native validated assembly geometry for borrowed tagged blocks.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        integer, intent(in) :: output_kind !! 1 int32; 2 int64; 3 binary64 real; 4 binary64 complex
        integer, intent(in) :: output_rank !! 2 matrix; 3 leading-batch tensor
        integer, intent(out) :: rows !! required rows; zero on failure
        integer, intent(out) :: cols !! required columns; zero on failure
        integer, intent(out) :: batches !! broadcast extent; zero on failure
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        rows=0
        cols=0
        batches=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag_shape(blocks,output_kind,output_rank,rows,cols,batches,status)
    end subroutine blocks_shape

    recursive subroutine block_diag_i32_2(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension rows = size(a,1)
        !! @require rows >= 0
        !! @dimension cols = size(a,2)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        integer(int32), intent(out) :: a(:,:) !! shape (rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_i32_2

    recursive subroutine block_diag_i32_3(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension rows = size(a,2)
        !! @require rows >= 0
        !! @dimension cols = size(a,3)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        integer(int32), intent(out) :: a(:,:,:) !! shape (batch,rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_i32_3

    recursive subroutine block_diag_i64_2(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension rows = size(a,1)
        !! @require rows >= 0
        !! @dimension cols = size(a,2)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        integer(int64), intent(out) :: a(:,:) !! shape (rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_i64_2

    recursive subroutine block_diag_i64_3(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension rows = size(a,2)
        !! @require rows >= 0
        !! @dimension cols = size(a,3)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        integer(int64), intent(out) :: a(:,:,:) !! shape (batch,rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_i64_3

    recursive subroutine block_diag_real_2(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension rows = size(a,1)
        !! @require rows >= 0
        !! @dimension cols = size(a,2)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        real(dp), intent(out) :: a(:,:) !! shape (rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_real_2

    recursive subroutine block_diag_real_3(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension rows = size(a,2)
        !! @require rows >= 0
        !! @dimension cols = size(a,3)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        real(dp), intent(out) :: a(:,:,:) !! shape (batch,rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_real_3

    recursive subroutine block_diag_complex_2(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension rows = size(a,1)
        !! @require rows >= 0
        !! @dimension cols = size(a,2)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        complex(dp), intent(out) :: a(:,:) !! shape (rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_complex_2

    recursive subroutine block_diag_complex_3(handles,a,status)
        !! Assemble borrowed tagged blocks through the native block-diagonal procedure.
        !! @dimension nblocks = size(handles,1)
        !! @require nblocks >= 0
        !! @dimension batch = size(a,1)
        !! @require batch >= 0
        !! @dimension rows = size(a,2)
        !! @require rows >= 0
        !! @dimension cols = size(a,3)
        !! @require cols >= 0
        !! Output extents must equal blocks_shape for the selected output kind and rank.
        type(c_ptr), intent(in) :: handles(:) !! shape (nblocks); borrowed blocks in diagonal order
        complex(dp), intent(out) :: a(:,:,:) !! shape (batch,rows,cols); assembled result
        integer, intent(out) :: status !! 0 success; 1 incompatible blocks; 5 null; 6 allocation
        type(linalg_block), allocatable :: blocks(:)
        a=0
        call collect_blocks(handles,blocks,status)
        if (status/=0) return
        call block_diag(blocks,a,status)
    end subroutine block_diag_complex_3

end module scifort_block_diag_bridge
