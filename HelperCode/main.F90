! main.F90
#include "constants.h"
program main_mpi_grid
  use mpi
  use Grid_data
  use io_input
  use decomp
  implicit none
  integer :: ierr_mpi, ierr, NB, NC, r, lb,i
  real, dimension(NUM_PART_PROPS, MAXP) :: Particles, lbuf,rbuf
  integer :: nlocal,nsteps, lcount, rcount
  real :: step
 

  call MPI_Init(ierr_mpi)
  call MPI_Comm_rank(MPI_COMM_WORLD, gr_mype, ierr_mpi)
  call MPI_Comm_size(MPI_COMM_WORLD, gr_np,  ierr_mpi)

  call read_and_broadcast_input('input.txt', NB, NC, ierr)
  if (ierr /= 0) then
    if (gr_mype == 0) write(*,*) 'Input error, code=', ierr
    call MPI_Abort(MPI_COMM_WORLD, ierr, ierr_mpi)
  end if
  do i = 0,gr_np-1
     call init_grid(NB, NC, ierr,i)
     global_bounds(:,:,:,i)=gr_blkBound(:,:,:)
     global_blkCount(i)=gr_blkCount
  end do
  gr_blkBound(:,:,:)=global_bounds(:,:,:,gr_mype)
  gr_blkCount = global_blkCount(gr_mype)
  if (ierr /= 0) then
    call MPI_Abort(MPI_COMM_WORLD, ierr, ierr_mpi)
  end if
  ! Ordered, readable output
!!$  do r = 0, gr_np-1
!!$    call MPI_Barrier(MPI_COMM_WORLD, ierr_mpi)
!!$    if (gr_mype == r) then
!!$      write(*,'(A,I0)') 'gr_mype=', gr_mype
!!$      do lb = 1, gr_blkCount
!!$        if (NDIM == 2) then
!!$          write(*,'(A,I0,2(A,2F12.4,A))') '  blockID=', lb, &
!!$               '  I:[', gr_blkBound(LOW,IAXIS,lb), gr_blkBound(HIGH,IAXIS,lb), ']', &
!!$               '  J:[', gr_blkBound(LOW,JAXIS,lb), gr_blkBound(HIGH,JAXIS,lb), ']'
!!$        else
!!$          write(*,'(A,I0,3(A,2F12.4,A))') '  blockID=', lb, &
!!$               '  I:[', gr_blkBound(LOW,IAXIS,lb), gr_blkBound(HIGH,IAXIS,lb), ']', &
!!$               '  J:[', gr_blkBound(LOW,JAXIS,lb), gr_blkBound(HIGH,JAXIS,lb), ']', &
!!$               '  K:[', gr_blkBound(LOW,KAXIS,lb), gr_blkBound(HIGH,KAXIS,lb), ']'
!!$        end if
!!$      end do
!!$    end if
!!$ end do
 
  call init_particles("parts.txt",Particles,nlocal,ierr)
  nsteps = 2
  step = 0.25
  do r = 1,nsteps
     Particles(POSX_PART_PROP,:) = Particles(POSX_PART_PROP,:)+step
     Particles(POSY_PART_PROP,:) = Particles(POSY_PART_PROP,:)+step
     call gr_ptNewLocations(gr_delta(1), Particles, nlocal, lbuf, lcount, rbuf, rcount)
     print*,gr_mype,' in the local buf ', lcount
     do i = 1,lcount
        print*,lcount
        print'(6f6.2)',lbuf(:,i)
     end do
     print*
     print*,gr_mype,' and in send buf'
     do i = 1,rcount
        print*,rcount
        print'(6f6.2)',rbuf(:,i)
     end do
  end do

  call MPI_Finalize(ierr_mpi)
end program main_mpi_grid
