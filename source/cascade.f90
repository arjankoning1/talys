subroutine cascade(Zcomp, Ncomp, nex)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Gamma-ray cascade
!
! Author    : Arjan Koning
!
! 2021-12-30: Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
!
  use A0_talys_mod
  use A1_egaf_interface_mod, only: egaf_branch_ratio, egaf_applied
!
! Definition of single and double precision variables
!   dbl             ! double precision kind
! All global variables
!   numNchan        ! maximum number of outgoing neutron in individual channel description
!   numZchan        ! maximum number of outgoing protons in individual channel description
! Variables for discrete levels
!   flagelectron    ! flag for application of electron conversion coefficient
! Variables for output
!   flaggamdis      ! flag for output of discrete gamma - ray intensities
! Variables for multiple emission
!   mcontrib        ! contribution to emission spectrum
!   xsgamdis        ! discrete gamma - ray cross section
!   xsgamdistot     ! total discrete gamma - ray cross section
!   xspartial       ! emitted cross section flux per energy bin
! Variables for incident channel
!   popdecay        ! decay from population
!   xspop           ! population cross section
!   xspopex         ! population cross section summed over spin and parity
! Variables for levels
!   branchlevel     ! level to which branching takes place
!   branchratio     ! gamma - ray branching ratio to level
!   conv            ! conversion coefficient
!   jdis            ! spin of level
!   nbranch         ! number of branching levels
!   parlev          ! parity of level
!
! *** Declaration of local data
!
  implicit none
  integer   :: i       ! counter
  integer   :: J       ! spin of level
  integer   :: Jres    ! spin of level
  integer   :: k       ! designator for particle
  integer   :: Ncomp   ! neutron number index for compound nucleus
  integer   :: nex     ! excitation energy bin of compound nucleus
  integer   :: parity  ! parity
  integer   :: Pres    ! parity
  integer   :: Zcomp   ! proton number index for compound nucleus
  real(dbl) :: intens  ! total gamma intensity
  real(dbl) :: xsgamma ! help variable
  real(dbl) :: xsJP    ! population cross section for spin and parity
!
! ******************* Gamma-ray cascade ********************************
!
  J = int(jdis(Zcomp, Ncomp, nex))
  parity = parlev(Zcomp, Ncomp, nex)
  xsJP = pop(Zcomp,Ncomp)%xspop(J, parity, nex)
  do i = 1, nbranch(Zcomp, Ncomp, nex)
    k = branchlevel(Zcomp, Ncomp, nex, i)
    Jres = int(jdis(Zcomp, Ncomp, k))
    Pres = parlev(Zcomp, Ncomp, k)
    intens = xsJP * branchratio(Zcomp, Ncomp, nex, i)
    if (egaf_applied .and. egafmodel >= 3 .and. k0 == 1 .and. Zcomp == 0 .and. Ncomp == 0) &
 &    intens = xsJP * egaf_branch_ratio(Zcomp, Ncomp, nex, i)
    pop(Zcomp,Ncomp)%xspop(Jres, Pres, k) = pop(Zcomp,Ncomp)%xspop(Jres, Pres, k) + intens
    if (flagpop) popdecay(Jres, Pres, k, 0) = popdecay(Jres, Pres, k, 0) + intens
    pop(Zcomp,Ncomp)%xspopex(k) = pop(Zcomp,Ncomp)%xspopex(k) + intens
    pop(Zcomp,Ncomp)%xspopex(nex) = pop(Zcomp,Ncomp)%xspopex(nex) - intens
    xspartial(0, nex) = xspartial(0, nex) + intens
    if (Zcomp <= numZchan .and. Ncomp <= numNchan) mcontrib(0, nex, k) = mcontrib(0, nex, k) + intens
!
! ************ Storage of discrete gamma line intensities **************
!
    if (flaggamdis .or. flagffruns) then
      if (flagelectron) then
        xsgamma = intens / (1. + conv(Zcomp, Ncomp, nex, i))
      else
        xsgamma = intens
      endif
      xsgamdistot(Zcomp, Ncomp) = xsgamdistot(Zcomp, Ncomp) + xsgamma
      if (flaggamdis .or. (flagffruns .and. flagspec)) xsgamdis(Zcomp, Ncomp, nex, k) = xsgamdis(Zcomp, Ncomp, nex, k) + xsgamma
    endif
  enddo
  return
end subroutine cascade
! Copyright A.J. Koning 2021
