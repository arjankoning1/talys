subroutine parityassign(iz, ia, parlev, ilev, lisomer, pisomer, firstP, passign)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Assignment of parity
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-10   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
  use A0_structure_mod
  implicit none
  logical            :: firstP             !
  integer            :: i                  ! level
  integer            :: ia                 ! mass number from abundance table
  integer            :: ilev               ! counter for discrete levels
  integer            :: in                 ! counter for neutrons
  integer            :: iz                 ! charge number of residual nucleus
  integer            :: lisomer            !
  integer            :: parlev(0:numlev)   ! parity of level
  integer            :: parmin             !
  integer            :: parplus            !
  integer            :: passign            ! flag for assignment of parity
  integer            :: pisomer            !
!
! ******* Determine parity by assuming equiparity distribution *********
!
  if (ilev == 0) then
    in = ia - iz
    if (parityhfb(3, iz, in) == 9) then
      passign = 1
    else
      passign = parityhfb(3, iz, in)
    endif
    return
  endif
!
! Make sure levels of the ground state rotational bands have the same
! parity.
!
  if (ilev <= 8) then
    passign = parlev(ilev - 1)
    return
  endif
  parplus = 0.
  parmin = 0.
  do i = 0, ilev - 1
    if (parlev(i) == 1) parplus = parplus + 1
    if (parlev(i) ==  - 1) parmin = parmin + 1
  enddo
  if (parplus > parmin) passign = - 1
  if (parmin > parplus) passign = 1
  if (parmin == parplus) passign = parlev(1)
  if (firstP .and. lisomer > 0) then
    if (pisomer == 1) passign = - 1
    if (pisomer == - 1) passign = 1
    firstP = .false.
  endif
  return
end subroutine parityassign
! Copyright A.J. Koning 2025
