module A0_structure_mod
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : General module with all global variables       
!
! Author    : Arjan Koning
!
! 2025-12-10: Current version
!-----------------------------------------------------------------------------------------------------------------------------------
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Definition of single and double precision variables        
!-----------------------------------------------------------------------------------------------------------------------------------
!
  integer, parameter :: sgl = selected_real_kind(6,37)   ! single precision kind
  integer, parameter :: dbl = selected_real_kind(15,307) ! double precision kind
!
!-----------------------------------------------------------------------------------------------------------------------------------
! All global dimensions 
!-----------------------------------------------------------------------------------------------------------------------------------
!
  integer, parameter :: numZ = 124     ! maximum charge number
  integer, parameter :: numN = 300     ! maximum neutron number
  integer, parameter :: nummodel = 3   ! number of models for discrete levels
  integer, parameter :: numlev=1000                          ! maximum number of included discrete levels
  integer, parameter :: numlevT=1200                         !
  integer, parameter :: numlev2=20                           ! maximum number of levels
  integer, parameter :: nummode=3                            !
!
! Global variables
!
  character(len=132)                             :: path      ! path
  character(len=2), dimension(0:numZ)            :: nuc       ! symbol of nucleus
  integer, dimension(numZ)                       :: mainis    ! main isotope
  integer, dimension(nummodel, 0:numZ, 0:numN)   :: parityhfb ! parity
  real(dbl), dimension(nummodel, 0:numZ, 0:numN) :: spinhfb   ! spin
  real(dbl), dimension(0:numZ, 0:numN)           :: abun      ! abundance
  real(dbl)                                      :: amu       ! atomic mass unit
end module A0_structure_mod 
! Copyright A.J. Koning 2025
