#include "constants.h"

subroutine gr_initDomainBCOneSide(side, axis, bc_str)
  use Grid_data, only: gr_domainBC
  implicit none
  integer,      intent(in) :: side   ! LOW or HIGH
  integer,      intent(in) :: axis   ! IAXIS, JAXIS, or KAXIS
  character(*), intent(in) :: bc_str ! "periodic", "reflective", or "outflow"

  if (trim(bc_str) == 'periodic') then
     gr_domainBC(side, axis) = PERIODIC
  else if (trim(bc_str) == 'reflective') then
     gr_domainBC(side, axis) = REFLECTIVE
  else if (trim(bc_str) == 'outflow') then
     gr_domainBC(side, axis) = OUTFLOW
  end if
end subroutine gr_initDomainBCOneSide
