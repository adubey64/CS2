#include "constants.h"

subroutine gr_xyzToBlock( coord, blockID, procID)
  use Grid_data, only: NDIM, gr_globalDomain, global_bounds, global_blkCount, gr_blkBound, gr_blkCount, gr_mype, gr_np
  implicit none
  real,    intent(in)            :: coord(MDIM)     ! coordinates (Nx,Ny,Nz)
  integer, intent(out)           :: blockID, procID ! containing block id (-1 if outside)

  logical :: inside
  integer :: b,i
  real    :: lo, hi

  blockID = -1          ! assume point lies outside
  procID = -1

  !--- quick check against global domain bounds -----------------------------
  inside = .true.
  if (coord(IAXIS) < gr_globalDomain(LOW,IAXIS)  .or. &
       coord(IAXIS) >= gr_globalDomain(HIGH,IAXIS)) inside = .false.
  if (coord(JAXIS) < gr_globalDomain(LOW,JAXIS)  .or. &
       coord(JAXIS) >= gr_globalDomain(HIGH,JAXIS)) inside = .false.
  if (NDIM == 3) then
     if (coord(KAXIS) < gr_globalDomain(LOW,KAXIS) .or. &
          coord(KAXIS) >= gr_globalDomain(HIGH,KAXIS)) inside = .false.
  end if
  if (.not. inside) return
  

  do i = 0,gr_np-1

     !--- scan blocks (lexicographic order) ------------------------------------
     do b = 1, global_blkCount(i)
        inside = .true.
        if (coord(IAXIS) < global_bounds(LOW,IAXIS,b,i) .or. &
             coord(IAXIS) >= global_bounds(HIGH,IAXIS,b,i)) inside= .false.
        if (coord(JAXIS) < global_bounds(LOW,JAXIS,b,i) .or. &
             coord(JAXIS) >= global_bounds(HIGH,JAXIS,b,i)) inside = .false.

        lo = global_bounds(LOW,KAXIS,b,i)
        hi = global_bounds(HIGH,KAXIS,b,i)
        if (NDIM == 2 .or. gr_globalDomain(HIGH,KAXIS) == gr_globalDomain(LOW,KAXIS)) then
           ! 2-D case: ignore Z coordinate
        else
           if (coord(KAXIS) < lo .or. coord(KAXIS) >= hi) inside =.false.
        end if
        if(inside) then
           blockID = b
           procID = i
           return
        end if
     end do
  end do
end subroutine gr_xyzToBlock
