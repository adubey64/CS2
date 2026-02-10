#include "constants.h"
Program testVP
  implicit none
  integer, parameter :: NDIM = 3, BLKS = 1
  real,dimension(LOW:HIGH,NDIM,BLKS) :: gr_blkBound
  real,dimension(NDIM) :: gr_delta, pos
  real,dimension(NUM_PART_PROPS) :: particle
  integer :: vpcount, i
  real,dimension(NUM_PART_PROPS, MAXVP) :: vps
  
  gr_delta = 2.0
  gr_blkBound(LOW,:,:) = 2.0
  gr_blkBound(HIGH,:,:) = 10.0
  particle(VP_PART_PROP) = 0
  particle(BLK_PART_PROP) = 1
  particle(PROC_PART_PROP) = 0
  pos = 1.0
  do while (pos(1) > 0.0)
     print*,'give coords'
     read(*,*) pos
     particle(POSX_PART_PROP:POSZ_PART_PROP) = pos(1:NDIM)
     vps(:,:)=0.0
     call generate_virtual_particles(NDIM,particle,vps,vpcount, gr_blkBound, gr_delta)
     print*,' the number of virtual particles is ',vpcount
     do i = 1,vpcount
        print*,vps(:,i)
     end do
  end do

contains

  subroutine generate_virtual_particles (NDIM, particle, vps, vpcount, gr_blkBound, gr_delta)
    
    implicit none
    
    ! --- arguments ----------------------------------------------------------
    integer, intent(in) :: NDIM
    real,    intent(in)  :: particle(NUM_PART_PROPS)
    real,    intent(out) :: vps(NUM_PART_PROPS, MAXVP)   ! returns virtual particles
    integer, intent(out) :: vpcount                     ! 0..7  (or 0..3 in 2-D)
    real, intent(in)  :: gr_blkBound(LOW:HIGH,MDIM,1)
    real, intent(in)  :: gr_delta(MDIM)
    
    !---------------------------------------------------------------------------!
    
    integer  :: blkID
    real     :: p(MDIM)          ! original coords filled 1..NDIM (others unused)
    real     :: lowB(MDIM), highB(MDIM), halfD(MDIM)
    
    integer  :: flags(MDIM)      ! 0: no halo, +1: low halo, -1: high halo
    integer  :: na               ! #axes needing mirrors
    integer  :: mask, nv, i, k, idx
    real     :: mirr(MDIM)
    
    !---------------------------------------------------------------------------!
    
    ! 1. Stash original location (pad extra dims with zero)
    blkID = nint(particle(BLK_PART_PROP))
    p = 0.0
    p(1:NDIM) = [ particle(POSX_PART_PROP), &
         particle(POSY_PART_PROP), &
         particle(POSZ_PART_PROP) ]
    
    ! 2. Boundaries and half cell size for the chosen block
    do i = 1, NDIM
       lowB(i)  = gr_blkBound(LOW,  i, blkID)
       highB(i) = gr_blkBound(HIGH, i, blkID)
       halfD(i) = 0.5 * gr_delta(i)
    end do
    
    ! 3. Determine per-axis mirror requirement (flags)
    na = 0
    do i = 1, NDIM
       if ( abs( p(i) - lowB(i) ) <= halfD(i) ) then
          flags(i) = +1
          na = na + 1
       else if ( abs( highB(i) - p(i) ) < halfD(i) ) then
          flags(i) = -1
          na = na + 1
       else
          flags(i) = 0
       end if
    end do
    
    ! If nothing to mirror → quick exit
    if (na == 0) then
       vpcount = 0
       return
    end if
    
    !---------------------------------------------------------------------------!
    ! 4. Generate all combinations  2^na - 1   (skip the identity "0 0 0")
    nv = 0                         ! #created mirrors so far
    do mask = 1, 2**na - 1
       mirr(1:NDIM) = p(1:NDIM)
       
       ! decode which axes flip, map them to actual axes 1..NDIM
       idx = mask
       k   = 0
       do i = 1, NDIM
          if (flags(i) /= 0) then
             k = k + 1
             if (btest(idx, k-1)) then
                ! reflect around chosen face
                if (flags(i) == +1) then
                   mirr(i) = 2.0 * lowB(i)  - p(i)
                else
                   mirr(i) = 2.0 * highB(i) - p(i)
                end if
             end if
          end if
       end do
       
       ! store new virtual particle
       nv = nv + 1
       vps(POSX_PART_PROP, nv) = mirr(1)
       vps(POSY_PART_PROP, nv) = mirr(2)
       vps(POSZ_PART_PROP, nv) = mirr(3)
       vps(BLK_PART_PROP,  nv) = particle(BLK_PART_PROP)
       vps(PROC_PART_PROP, nv) = particle(PROC_PART_PROP)
       vps(VP_PART_PROP,   nv) = 1.0          ! virtual flag
    end do
    
    vpcount = nv
  end subroutine generate_virtual_particles
    
end Program testVP
