!======================== gr_mirror_particles.F90 ========================
! Build:  gfortran -cpp -c gr_mirror_particles.F90
! (Ensure this file has a .F90 extension so the preprocessor runs.)

#include "constants.h"


  !-----------------------------------------------------------------------
  ! gr_makeMirrorsForParticle
  !
  ! One particle in, zero or more mirror/virtual particles out (≤ 3 in 2D, ≤ 7 in 3D).
  !
  ! Inputs:
  !   NDIM         : 2 or 3
  !   delta        : scalar; mirroring distance uses eps = 0.5*delta (STRICT: < eps)
  !   particle(:)  : one particle's property vector (real*8); real stays here
  !
  ! In/Out:
  !   vpBuf(:, :)  : caller-preallocated buffer for virtual particles (props × maxVP)
  !
  ! Outputs:
  !   nVP          : number of virtual particles written into vpBuf (0..3 or 0..7)
  !   lost_real    : .true. if real particle is outside + OUTFLOW on touched face(s)
  !
  ! Side effects:
  !   - If the real particle is outside the domain and BC is REFLECTIVE/PERIODIC,
  !     its position is relocated in-place and its BLK/PROC are recomputed.
  !
  ! Assumptions:
  !   - At most one side per axis can be within mirroring distance (your constraint).
  !   - gr_blkBound has shape (LOW:HIGH, MDIM, 1:gr_blkCount).
  !-----------------------------------------------------------------------
subroutine gr_ptGenVP(delta, particle, nVP, vpBuf, lost_real)
  use Grid_data
  
  ! Small tolerance for comparing a block face to the global domain face
  implicit none
  real,      intent(in)    :: delta
  real,      intent(inout) :: particle(NUM_PART_PROPS)
  integer,           intent(out)   :: nVP
  real,      intent(out)   :: vpBuf(NUM_PART_PROPS,MAXVP)
  logical,           intent(out)   :: lost_real
  real, parameter :: FACE_TOL_SCALE = 1.0e-12

  !---------------- Internals ----------------
  real :: eps
  real :: x(3), pos_new(3)
  real :: domL(3), domH(3), domLen(3), tol(3)
  real :: L(3),   H(3)
  real :: dL, dH
  integer      :: d, blk, prc, props, maxVP, need_size
  logical      :: outside_low(3), outside_high(3), any_out
  integer      :: bc
  integer      :: act_per_axis(3)  ! 0 NONE, 1 REFL_LOW, 2 REFL_HIGH, 3 WRAP_LOW, 4 WRAP_HIGH
  integer      :: axes(3), acts(3), k, i, mask, subset_size
  real :: vpos(3)          ! temp only for locating DEST block
  integer      :: v_blk, v_prc

  if (NDIM /= 2 .and. NDIM /= 3) then
    nVP = 0; lost_real = .false.; return
  end if

  props     = size(particle, 1)
  maxVP     = size(vpBuf,    2)
  need_size = merge(3, 7, NDIM == 2)
  if (maxVP < need_size) error stop 'gr_ptGenVP: vpBuf too small for NDIM.'

  eps = 0.5 * delta

  ! Particle position (base position for ALL virtuals, after any relocation)
  x = 0.0
  x(IAXIS) = particle(POSX_PART_PROP)
  if (NDIM >= 2) x(JAXIS) = particle(POSY_PART_PROP)
  if (NDIM >= 3) x(KAXIS) = particle(POSZ_PART_PROP)

  ! Domain geometry/tolerances
  do d = 1, MDIM
    domL(d)   = gr_globalDomain(LOW,  d)
    domH(d)   = gr_globalDomain(HIGH, d)
    domLen(d) = domH(d) - domL(d)
    tol(d)    = FACE_TOL_SCALE * max(1.0, abs(domLen(d)))
  end do

  !---------------- A) Normalize the REAL particle (outside-domain handling) -----
  outside_low  = .false.; outside_high = .false.
  do d = 1, NDIM
    outside_low(d)  = (x(d) < domL(d))
    outside_high(d) = (x(d) > domH(d))
  end do
  any_out = any(outside_low(1:NDIM)) .or. any(outside_high(1:NDIM))

  if (any_out) then
    ! If ANY touched domain face is OUTFLOW => lose real immediately
    do d = 1, NDIM
      if (outside_low(d)) then
        bc = gr_domainBC(LOW, d)
        if (bc == OUTFLOW) then
          nVP = 0; lost_real = .true.; return
        end if
      else if (outside_high(d)) then
        bc = gr_domainBC(HIGH, d)
        if (bc == OUTFLOW) then
          nVP = 0; lost_real = .true.; return
        end if
      end if
    end do

    ! Else relocate real per-axis
    do d = 1, NDIM
      if (outside_low(d)) then
        bc = gr_domainBC(LOW, d)
        select case (bc)
        case (REFLECTIVE); x(d) = 2.0*domL(d) - x(d)
        case (PERIODIC)  ; x(d) = x(d) + domLen(d)
        end select
      else if (outside_high(d)) then
        bc = gr_domainBC(HIGH, d)
        select case (bc)
        case (REFLECTIVE); x(d) = 2.0*domH(d) - x(d)
        case (PERIODIC)  ; x(d) = x(d) - domLen(d)
        end select
      end if
    end do

    ! Update real particle: pos + block/proc
    pos_new(1:NDIM) = x(1:NDIM)
    call gr_xyzToBlock(pos_new(1:NDIM), blk, prc)

    particle(POSX_PART_PROP) = x(IAXIS)
    if (NDIM >= 2) particle(POSY_PART_PROP) = x(JAXIS)
    if (NDIM >= 3) particle(POSZ_PART_PROP) = x(KAXIS)
    particle(BLK_PART_PROP)  = real(blk)
    particle(PROC_PART_PROP) = real(prc)
  else
    blk = int(nint(particle(BLK_PART_PROP)))
    prc = int(nint(particle(PROC_PART_PROP)))
  end if

  lost_real = .false.

  !---------------- B) Determine per-axis action relative to CURRENT BOX ---------
  do d = 1, NDIM
    L(d) = gr_blkBound(LOW,  d, blk)
    H(d) = gr_blkBound(HIGH, d, blk)
  end do

  act_per_axis = 0
  do d = 1, NDIM
    dL = abs(x(d) - L(d))
    dH = abs(H(d) - x(d))

    if ((dL < eps) .and. .not.(dH < eps)) then
      ! Close to LOW face only
      if (abs(L(d) - domL(d)) <= tol(d)) then
        bc = gr_domainBC(LOW, d)
        if (bc == OUTFLOW) then
          ! >>> INSIDE + near PHYSICAL OUTFLOW ⇒ lose real
          nVP = 0; lost_real = .true.; return
        else if (bc == PERIODIC) then
          act_per_axis(d) = 3   ! WRAP_LOW  (for DEST block mapping only)
        else
          ! REFLECTIVE: no virtual on this axis
        end if
      else
        act_per_axis(d) = 1     ! REFL_LOW  (internal neighbor)
      end if

    else if ((dH < eps) .and. .not.(dL < eps)) then
      ! Close to HIGH face only
      if (abs(H(d) - domH(d)) <= tol(d)) then
        bc = gr_domainBC(HIGH, d)
        if (bc == OUTFLOW) then
          ! >>> INSIDE + near PHYSICAL OUTFLOW ⇒ lose real
          nVP = 0; lost_real = .true.; return
        else if (bc == PERIODIC) then
          act_per_axis(d) = 4   ! WRAP_HIGH (for DEST block mapping only)
        else
          ! REFLECTIVE: no virtual on this axis
        end if
      else
        act_per_axis(d) = 2     ! REFL_HIGH (internal neighbor)
      end if

    else
      cycle  ! neither side close (or degenerate both-close: skipped per spec)
    end if
  end do

  ! Pack eligible axes/actions
  k = 0
  do d = 1, NDIM
    if (act_per_axis(d) /= 0) then
      k = k + 1
      axes(k) = d
      acts(k) = act_per_axis(d)
    end if
  end do

  nVP = 0
  if (k == 0) return

  !---------------- C) Enumerate non-empty subsets; map DEST block only ---------
  do subset_size = 1, k
    do mask = 1, (ishft(1, k) - 1)
      if (popcnt(mask) /= subset_size) cycle

      ! TEMP vpos ONLY for destination block lookup:
      vpos(1:NDIM) = x(1:NDIM)

      do i = 1, k
         if (iand(mask, ishft(1, i-1)) == 0) cycle
         select case (acts(i))
         case (1)  ! REFL_LOW  (internal): reflect across BOX LOW face
            vpos(axes(i)) = 2.0*L(axes(i)) - vpos(axes(i))
            
         case (2)  ! REFL_HIGH (internal): reflect across BOX HIGH face
            vpos(axes(i)) = 2.0*H(axes(i)) - vpos(axes(i))
            
         case (3)  ! WRAP_LOW (physical PERIODIC at LOW):
            ! reflect across LOW face, THEN wrap to HIGH side (inside target block)
            ! Example 1D: L=0, x=0.1 -> reflect: -0.1 -> wrap: -0.1 + Len = 15.9
            vpos(axes(i)) = 2.0*L(axes(i)) - vpos(axes(i)) + domLen(axes(i))
            
         case (4)  ! WRAP_HIGH (physical PERIODIC at HIGH):
            ! reflect across HIGH face, THEN wrap to LOW side (inside target block)
            ! Example 1D: H=16, x=15.9 -> reflect: 16.1 -> wrap: 16.1 - Len = 0.1
            vpos(axes(i)) = 2.0*H(axes(i)) - vpos(axes(i)) - domLen(axes(i))
         end select
      end do
      call gr_xyzToBlock(vpos(1:NDIM), v_blk, v_prc)

      ! Write virtual: **keep original coordinates x**, only change BLK/PROC/VP
      nVP = nVP + 1
      if (nVP > maxVP) error stop 'gr_ptGenVP: vpBuf overflow.'

      vpBuf(1:props, nVP) = particle(1:props)  ! start from real’s properties

      ! Keep coords from REAL (x), not from vpos:
      vpBuf(POSX_PART_PROP, nVP) = x(IAXIS)
      if (NDIM >= 2) vpBuf(POSY_PART_PROP, nVP) = x(JAXIS)
      if (NDIM >= 3) vpBuf(POSZ_PART_PROP, nVP) = x(KAXIS)

      ! Set destination block/proc from vpos mapping:
      vpBuf(BLK_PART_PROP,  nVP) = real(v_blk)
      vpBuf(PROC_PART_PROP, nVP) = real(v_prc)
      vpBuf(VP_PART_PROP,   nVP) = 1.0
    end do
 end do
 if(.not.lost_real) then
    x(IAXIS) = particle(POSX_PART_PROP) 
    if (NDIM >= 2) x(JAXIS) = particle(POSY_PART_PROP)
    if (NDIM >= 3) x(KAXIS) = particle(POSZ_PART_PROP)
    call gr_xyzToBlock(x,blk,prc)
    particle(BLK_PART_PROP)  = real(blk)
    particle(PROC_PART_PROP) = real(prc)
 end if
end subroutine gr_ptGenVP

!!$end module gr_mirror_particles
