! decomp.F90
#include "constants.h"
module decomp
  use Grid_data
  implicit none
contains

  subroutine init_grid(NB, NC, ierr, proc)
    integer, intent(in)  :: NB, NC
    integer, intent(out) :: ierr
    integer :: d, G2, M, g0, g1, g, li
    integer :: i, j, k
    real :: lo(3), len(3), blen(3)
    integer, intent(IN) :: proc

    ierr = 0

    ! Per-axis geometry & cell size
    do d = 1, NDIM
      lo(d)   = gr_globalDomain(LOW, d)
      len(d)  = gr_globalDomain(HIGH,d) - gr_globalDomain(LOW,d)
      blen(d) = len(d) / real(NB)
      gr_npts(d)  = NC
      gr_delta(d) = blen(d) / real(NC)
    end do
    do d = NDIM+1, MDIM
      gr_npts(d)  = 1
      gr_delta(d) = 0.0
    end do

    ! Global/local counts
    if (NDIM == 2) then
      G2 = NB * NB
    else
      G2 = NB * NB * NB
    end if
    gr_globalBlkCount = G2

    if (mod(G2, gr_np) /= 0) then
      if (proc == 0) write(*,*) 'Error: total blocks ', G2, ' not divisible by ranks ', gr_np
      ierr = 1; return
    end if

    M = G2 / gr_np
    gr_blkCount = M
!!$    if (allocated(gr_blkBound)) deallocate(gr_blkBound)
!!$    allocate(gr_blkBound(LOW:HIGH, NDIM, M))

    ! Contiguous global-ID chunk for this rank
    g0 = proc * M
    g1 = (proc+1) * M - 1

    li = 0
    do g = g0, g1
      li = li + 1
      if (NDIM == 2) then
        i = mod(g, NB)
        j = g / NB
        gr_blkBound(LOW, IAXIS, li) = lo(IAXIS) + i*blen(IAXIS)
        gr_blkBound(HIGH,IAXIS, li) = gr_blkBound(LOW, IAXIS, li) + blen(IAXIS)
        gr_blkBound(LOW, JAXIS, li) = lo(JAXIS) + j*blen(JAXIS)
        gr_blkBound(HIGH,JAXIS, li) = gr_blkBound(LOW, JAXIS, li) + blen(JAXIS)
      else
        i = mod(g, NB)
        j = mod(g/NB, NB)
        k =      g / (NB*NB)
        gr_blkBound(LOW, IAXIS, li) = lo(IAXIS) + i*blen(IAXIS)
        gr_blkBound(HIGH,IAXIS, li) = gr_blkBound(LOW, IAXIS, li) + blen(IAXIS)
        gr_blkBound(LOW, JAXIS, li) = lo(JAXIS) + j*blen(JAXIS)
        gr_blkBound(HIGH,JAXIS, li) = gr_blkBound(LOW, JAXIS, li) + blen(JAXIS)
        gr_blkBound(LOW, KAXIS, li) = lo(KAXIS) + k*blen(KAXIS)
        gr_blkBound(HIGH,KAXIS, li) = gr_blkBound(LOW, KAXIS, li) + blen(KAXIS)
      end if
    end do
  end subroutine init_grid

end module decomp
