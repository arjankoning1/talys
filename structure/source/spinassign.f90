subroutine spinassign(iz, ia, jdis, ilev, lisomer, jisomer, firstJ, rjassign)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Assignment of spin
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-10   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_structure_mod
  implicit none
  integer, parameter :: numJ=80           ! maximal J-value
  logical            :: firstJ            !
  integer            :: i                 ! level
  integer            :: ia                ! mass number from abundance table
  integer            :: ilev              ! counter for discrete levels
  integer            :: in                ! counter for neutrons
  integer            :: iz                ! charge number of residual nucleus
  integer            :: j                 ! counter
  integer            :: lisomer           !
  integer            :: spincum(0:numJ)   !
  real(sgl)          :: deltaJ            !
  real(sgl)          :: dismax            !
  real(sgl)          :: jdis(0:numlev)    ! spin of level
  real(sgl)          :: jisomer           !
  real(sgl)          :: rj                ! help variable
  real(sgl)          :: rjassign          !
  real(sgl)          :: scutoff           !
  real(sgl)          :: sigma22           ! 2 * spin cutoff factor
  real(sgl)          :: spincumth         !
  real(sgl)          :: spindis(0:numJ)   ! Wigner spin distribution
!
! ****** Determine spin cutoff parameter for discrete level region *****
!
! Assignment of ground state
!
  if (ilev == 0) then
    in = ia - iz
    if (int(spinhfb(3, iz, in)) == 99) then
      rjassign = 0.5 * mod(ia, 2)
    else
      rjassign = spinhfb(3, iz, in)
    endif
    return
  endif
!
! Systematics of Koning et al, Nucl. Phys. A810 (2008), 13-76 (p. 46),
! for the spin cutoff factor.
!
  scutoff = (0.83 * (real(ia) **0.26)) **2
!
! ***************** Determine Wigner spin distribution *****************
!
!            distribution
!
  sigma22 = 2. * scutoff
  do j = 0, numJ
    spincum(j) = 0
    rj = real(j) + 0.5 * mod(ia, 2)
    spindis(j) = (2. * rj + 1.) / sigma22 * exp( - (rj + 0.5) **2 / sigma22)
  enddo
  do i = 0, ilev - 1
    rj = jdis(i)
    j = int(rj)
    spincum(j) = spincum(j) + 1
  enddo
!
! The assigned spin value is the j-value with the maximum distance from
! the experimental distribution to the Wigner distribution.
!
  dismax = 100.
  do j = 0, numJ
    spincumth = spindis(j) * (ilev - 1)
    deltaJ = spincum(j) - spincumth
    if (deltaJ < dismax) then
      dismax = deltaJ
      rjassign = real(j) + 0.5 * mod(ia, 2)
    endif
  enddo
  if (firstJ .and. lisomer > 1) then
    rjassign = jisomer + 1.
    firstJ = .false.
  endif
  jdis(ilev) = rjassign
  return
end subroutine spinassign
! Copyright A.J. Koning 2025
