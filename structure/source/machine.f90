subroutine machine
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Machine dependent statements
!
! Author    : Arjan Koning
!
! 2025-12-10: Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
!
  use A0_structure_mod
!
! *** Declaration of local data
!
  implicit none
  character(len=132) :: home
!
! ************************ Set directories *****************************
!
  home = '/Users/koning/talys/'
  path = trim(home)//'structure/'
  return
end subroutine machine
! Copyright A.J. Koning 2025
