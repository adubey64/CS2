! particle_init.F90
#include "constants.h"
  !--------------------------------------------------------------------
  ! init_particles_from_coords
  !
  ! Rank 0 reads:
  !   line 1: integer N (number of coordinates)
  !   lines 2..N+1: NDIM reals per line: x [y [z]]
  !
  ! Then broadcasts N and all coordinates to every rank.
  ! Each rank creates particles for the coordinates that lie in ANY
  ! of its local blocks, using a half-open rule per axis: [L, H),
  ! except the last block along an axis includes H.
  !
  ! Arguments:
  !   filename   (in)  : file to read on rank 0
  !   Particles  (inout): particle array (NUM_PART_PROPS x MAXP)
  !   nLocal     (out) : number of particles created on this rank (<= MAXP)
  !   ierr       (out) : 0=OK, 1=I/O error, 2=truncated (overflow MAXP)
  !
  ! Particle attributes set per created particle:
  !   POSX_PART_PROP = x
  !   POSY_PART_PROP = y (if NDIM>=2; else 0)
  !   POSZ_PART_PROP = z (if NDIM==3; else 0)
  !   BLK_PART_PROP  = local block ID (1..gr_blkCount)  [stored as real]
  !   PROC_PART_PROP = gr_mype                          [stored as real]
  !   VP_PART_PROP   = 0                                (real particle)
  !--------------------------------------------------------------------
subroutine init_particles(filename, Particles, nLocal, ierr)
  use mpi
  use Grid_data
  implicit none
  character(*), intent(in)           :: filename
  real,          intent(inout)       :: Particles(NUM_PART_PROPS, MAXP)
  integer,       intent(out)         :: nLocal
  integer,       intent(out)         :: ierr
  
  integer :: u, ios, N, d, p, li, rcode, ierr_mpi
  real, allocatable :: coords(:,:)   ! (NDIM, N)
  real :: tol(MDIM)
  integer :: i
  
  ierr   = 0
  nLocal = 0
  
  ! Small per-axis tolerance for face comparisons
  do d = 1, NDIM
     tol(d) = 1.0e-12 * max(1.0, abs(gr_globalDomain(HIGH,d) - gr_globalDomain(LOW,d)))
  end do
  
  !---------------------- Rank 0 reads the file ----------------------
  if (gr_mype == 0) then
     open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
     if (ios /= 0) then
        ierr = 1
     else
        read(u,*,iostat=ios) N
        if (ios /= 0 .or. N < 0) then
           ierr = 1
        else
           allocate(coords(NDIM, N), stat=ios); if (ios /= 0) ierr = 1
           if (ierr == 0) then
              do i = 1, N
                 select case (NDIM)
                 case (2)
                    read(u,*,iostat=ios) coords(1,i), coords(2,i)
                 case (3)
                    read(u,*,iostat=ios) coords(1,i), coords(2,i), coords(3,i)
                 end select
                 if (ios /= 0) then
                    ierr = 1
                    exit
                 end if
              end do
           end if
        end if
        close(u, iostat=ios)
     end if
  end if
  
  ! Broadcast error code, then N
  call MPI_Bcast(ierr, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)
  if (ierr /= 0) then
     if (allocated(coords)) deallocate(coords)
     return
  end if
  
  if (gr_mype /= 0) N = 0
  call MPI_Bcast(N, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)
  
  ! Allocate coords on non-root and broadcast the data
  if (gr_mype /= 0) then
     if (N > 0) allocate(coords(NDIM, N))
  end if
  if (N > 0) then
     call MPI_Bcast(coords, NDIM*N, MPI_REAL, 0, MPI_COMM_WORLD, ierr_mpi)
  end if
  
  ! Clear the particle buffer (optional)
  Particles(:,:) = 0.0
  
  !---------------------- Select & create locally --------------------
  if (N > 0 .and. gr_blkCount > 0) then
     do i = 1, N
        ! Find a local block li that contains this coordinate
        li = find_local_block(coords(1:NDIM, i), tol)
        if (li > 0) then
           ! Create particle if capacity allows
           if (nLocal < MAXP) then
              nLocal = nLocal + 1
              call write_particle(Particles(:, nLocal), coords(1:NDIM, i), li)
           else
              ierr = 2   ! truncated due to MAXP
           end if
        end if
     end do
  end if
  
  if (allocated(coords)) deallocate(coords)
contains
  
  ! Return local block ID (1..gr_blkCount) that contains pos, or 0 if none
  integer function find_local_block(pos, tol) result(lb)
    real, intent(in) :: pos(NDIM)
    real, intent(in) :: tol(MDIM)
    integer :: b, d
    logical :: inD, is_last
    
    lb = 0
    do b = 1, gr_blkCount
       inD = .true.
       do d = 1, NDIM
          ! half-open [L,H) rule, except the last block along axis includes H
          is_last = (abs(gr_blkBound(HIGH,d,b) - gr_globalDomain(HIGH,d)) <= tol(d))
          if ( .not. ( (pos(d) >= gr_blkBound(LOW,d,b) - tol(d)) .and. &
               ( (pos(d) <  gr_blkBound(HIGH,d,b) - tol(d)) .or. &
               (is_last .and. pos(d) <= gr_blkBound(HIGH,d,b) + tol(d)) ) ) ) then
             inD = .false.; exit
          end if
       end do
       if (inD) then
          lb = b
          return
       end if
    end do
  end function find_local_block
  
  subroutine write_particle(pcol, pos, lb)
    real,    intent(inout) :: pcol(NUM_PART_PROPS)
    real,    intent(in)    :: pos(NDIM)
    integer, intent(in)    :: lb
    ! positions
    pcol(POSX_PART_PROP) = pos(1)
    if (NDIM >= 2) then
       pcol(POSY_PART_PROP) = pos(2)
    else
       pcol(POSY_PART_PROP) = 0.0
    end if
    if (NDIM >= 3) then
       pcol(POSZ_PART_PROP) = pos(3)
    else
       pcol(POSZ_PART_PROP) = 0.0
    end if
    ! block/proc and flags (stored as reals per your layout)
    pcol(BLK_PART_PROP)  = real(lb)
    pcol(PROC_PART_PROP) = real(gr_mype)
    pcol(VP_PART_PROP)   = 0.0    ! real particle at init
    print*,'particle ',pcol
  end subroutine write_particle
  
end subroutine init_particles

