!======================================================================
! gr_ptNewLocations
! - Processes particles(:,1:npart)
! - Calls gr_ptGenVP to generate up to MAXVP virtual particles per input
! - Routes real + VPs to lbuf (local rank) or rbuf (remote rank)
! - Returns inclusive counts lcount, rcount
!
! Assumptions:
!   * constants.h defines:
!       POSX_PART_PROP=1, POSY_PART_PROP=2, POSZ_PART_PROP=3,
!       BLK_PART_PROP=4,  PROC_PART_PROP=5
!   * delta is scalar cell size
!   * gr_mype is available from a module (adjust 'use' if needed)
!   * lbuf/rbuf have enough columns to hold outputs; fatal stop if exceeded
!======================================================================
subroutine gr_ptNewLocations(delta, particles, npart, lbuf, lcount, rbuf, rcount)
#include "constants.h"
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use Grid_data, only: gr_mype
  implicit none

  !-------------------------
  ! Arguments
  !-------------------------
  real   , intent(in)                  :: delta
  real   , intent(in) , dimension(NUM_PART_PROPS, MAXP) :: particles
  integer, intent(in)                  :: npart
  real   , intent(out), dimension(NUM_PART_PROPS, MAXP) :: lbuf, rbuf
  integer, intent(out)                 :: lcount, rcount
  
  !-------------------------
  ! Locals
  !-------------------------
  integer            :: PROPS, lcols, rcols
  real               :: p(NUM_PART_PROPS)
  real               :: vp_store(NUM_PART_PROPS,MAXVP)
  integer            :: i,j, k, nVP, owner
  logical            :: lost_real

  !-------------------------
  ! Body
  !-------------------------
  PROPS = NUM_PART_PROPS
  lcols = MAXP
  rcols = MAXP

  lcount = 0
  rcount = 0
  do i = 1, npart

    ! Load the i-th particle column into work vector
     p(:) = particles(:, i)
    ! Generate virtual particles (reusing vp_store workspace)
     call gr_ptGenVP(delta, p, nVP, vp_store, lost_real)
     ! If the real particle left the domain, skip any routing
     if (lost_real) cycle
     
     !-------------------------
     ! Route REAL particle
     !-------------------------
     if (ieee_is_nan(p(PROC_PART_PROP))) then
        error stop 'gr_ptNewLocations: PROC_PART_PROP is NaN for a real particle.'
     end if
     owner = nint(p(PROC_PART_PROP))
     if (owner == gr_mype) then
        if (lcount >= lcols) error stop 'gr_ptNewLocations: lbuf capacity exceeded.'
        lcount = lcount + 1
        lbuf(:, lcount) = p
     else
        if (rcount >= rcols) error stop 'gr_ptNewLocations: rbuf capacity exceeded.'
        rcount = rcount + 1
        rbuf(:, rcount) = p
     end if
     
     !-------------------------
     ! Route VIRTUAL particles
     !-------------------------
     if (nVP < 0) then
        error stop 'gr_ptNewLocations: gr_ptGenVP returned negative nVP.'
     end if
     if (nVP > MAXVP) then
        error stop 'gr_ptNewLocations: gr_ptGenVP returned more VPs than MAXVP.'
     end if
     
     do k = 1, nVP
        if (ieee_is_nan(vp_store(PROC_PART_PROP, k))) then
           error stop 'gr_ptNewLocations: PROC_PART_PROP is NaN for a VP.'
        end if
        owner = nint(vp_store(PROC_PART_PROP, k))
        if (owner == gr_mype) then
           if (lcount >= lcols) error stop 'gr_ptNewLocations: lbuf capacity exceeded.'
           lcount = lcount + 1
           lbuf(:, lcount) = vp_store(:, k)
        else
           if (rcount >= rcols) error stop 'gr_ptNewLocations: rbuf capacity exceeded.'
           rcount = rcount + 1
           rbuf(:, rcount) = vp_store(:, k)
        end if
     end do
     
  end do
  
end subroutine gr_ptNewLocations
