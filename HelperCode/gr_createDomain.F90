subroutine gr_createDomain(NDIM)
  use Grid_data, only: gr_globalDomain, gr_domainBC, gr_blkCount, gr_blkBound, gr_delta, gr_np
  implicit none
#include "constants.h"
  integer, intent(OUT) :: NDIM
  integer               :: blockID, b, i, j, k, side
  integer               :: nBlkPerDim(MDIM)
  real                  :: dL
  character(len=32)     :: bcStr
  !--------------------------------------------------------
  ! 1) read NDIM
  !--------------------------------------------------------
  open(1,file="input2d")
  read(1,*) NDIM

  !--------------------------------------------------------
  ! 2) read global domain and BC for each axis
  !--------------------------------------------------------
  do b = 1,NDIM           ! use b as loop dummy
     read(1,*) gr_globalDomain(LOW,b), gr_globalDomain(HIGH,b), gr_np(b)
     gr_delta(b) = (gr_globalDomain(HIGH,b)-gr_globalDomain(LOW,b))/real(gr_np(b))
     print*, 'the delta is ',gr_delta(b) 

     do side = LOW,HIGH
        read(1,'(a)') bcStr
        call gr_initDomainBCOneSide(side, b, trim(bcStr))
     end do
  end do

  !--------------------------------------------------------
  ! 3) read total blocks
  !--------------------------------------------------------
  read(1,*) gr_blkCount

  !--------------------------------------------------------
  ! 4) determine blocks per dim
  !--------------------------------------------------------
  allocate(gr_blkBound(LOW:HIGH,MDIM,gr_blkCount))

  ! prompt blocks along each active axis
  select case(NDIM)
  case(2)
     read(1,*) nBlkPerDim(IAXIS)
     read(1,*) nBlkPerDim(JAXIS)
     nBlkPerDim(KAXIS) = 1
  case(3)
     read(1,*) nBlkPerDim(IAXIS)
     read(1,*) nBlkPerDim(JAXIS)
     read(1,*) nBlkPerDim(KAXIS)
  end select

  blockID = 0
  do k = 1, nBlkPerDim(KAXIS)
     do j = 1, nBlkPerDim(JAXIS)
        do i = 1, nBlkPerDim(IAXIS)
           blockID = blockID + 1
           dL = (gr_globalDomain(HIGH,IAXIS)-gr_globalDomain(LOW,IAXIS))/nBlkPerDim(IAXIS)
           gr_blkBound(LOW ,IAXIS,blockID) = gr_globalDomain(LOW,IAXIS)+(i-1)*dL
           gr_blkBound(HIGH,IAXIS,blockID) = gr_blkBound(LOW,IAXIS,blockID)+dL

           dL = (gr_globalDomain(HIGH,JAXIS)-gr_globalDomain(LOW,JAXIS))/nBlkPerDim(JAXIS)
           gr_blkBound(LOW ,JAXIS,blockID) = gr_globalDomain(LOW,JAXIS)+(j-1)*dL
           gr_blkBound(HIGH,JAXIS,blockID) = gr_blkBound(LOW,JAXIS,blockID)+dL

           if (NDIM==3) then
              dL = (gr_globalDomain(HIGH,KAXIS)-gr_globalDomain(LOW,KAXIS))/nBlkPerDim(KAXIS)
              gr_blkBound(LOW ,KAXIS,blockID) = gr_globalDomain(LOW,KAXIS)+(k-1)*dL
              gr_blkBound(HIGH,KAXIS,blockID) = gr_blkBound(LOW,KAXIS,blockID)+dL
           else
              gr_blkBound(LOW:HIGH,KAXIS,blockID) = 0.0      ! neutral for 2-D
           end if
!!$           write(*,'(a,i5)') 'Block ', blockID
!!$           write(*,'(2(2f10.4,2x))')                         &
!!$                 gr_blkBound(LOW:HIGH,IAXIS,blockID),        &
!!$                 gr_blkBound(LOW:HIGH,JAXIS,blockID)
!!$           if (NDIM==3) then
!!$              write(*,'(2f10.4)') gr_blkBound(LOW:HIGH,KAXIS,blockID)
!!$           end if
        end do
     end do
  end do
  close(1)
end subroutine gr_createDomain
