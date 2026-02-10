! Grid_data.F90
#include "constants.h"

module Grid_data
  implicit none
  integer                      :: NDIM                  ! 2 or 3
  integer                      :: gr_blkCount, gr_globalBlkCount
  integer                      :: gr_domainBC(LOW:HIGH, MDIM)
  real                         :: gr_globalDomain(LOW:HIGH, MDIM)
  real                         :: gr_blkBound(LOW:HIGH,MDIM,MAXBLOCKS)    ! (LOW:HIGH, NDIM, gr_blkCount)
  integer                      :: gr_npts(MDIM)
  real                         :: gr_delta(MDIM)
  integer                      :: gr_mype, gr_np, global_blkCount(0:MAXPROCS)
  real                         :: global_bounds(LOW:HIGH,MDIM,MAXBLOCKS,0:MAXPROCS)
end module Grid_data
