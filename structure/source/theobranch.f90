subroutine theobranch(Z, A, Nlev, Elev, Jlev, Plev, Nbr, brl, br)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Theoretical branhcing ratios
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-10   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_structure_mod
!
! *** Declaration of local data
!
  implicit none
  integer, parameter :: numpsf=3000           !
  integer, parameter :: Nbrmax=4              !
  integer, parameter :: numl=20               ! maximum l-value (set in talys.cmb)
  logical            :: lexist                ! logical to determine existence
  character(len=6)   :: psfchar               !
  character(len=80)  :: psffile               !
  character(len=80)  :: string                ! line with parameter value
  integer            :: A                     ! mass number of target nucleus
  integer            :: brl(0:numlev)
  integer            :: brltmp                !
  integer            :: ia                    ! mass number from abundance table
  integer            :: iNbr                  !
  integer            :: irad                  ! variable to indicate M(=0) or E(=1) radiation
  integer            :: istat                 ! logical for file access
  integer            :: k                     ! designator for particle
  integer            :: l                     ! multipolarity
  integer            :: Nbr                   !
  integer            :: nen                   ! energy counter
  integer            :: Nlev                  !
  integer            :: Nqrpa                 !
  integer            :: P0                    !
  integer            :: P1                    !
  integer            :: Plev(0:Nlev)          !
  integer            :: Z                     ! charge number of target nucleus
  real(sgl)          :: br(0:numlev)      ! branching ratio multiplied by initial flux
  real(sgl)          :: brtmp                 ! help variable
  real(sgl)          :: E1                    ! incident energy for MF1 (in ENDF-6 format)
  real(sgl)          :: E2                    ! incident energy for MF2
  real(sgl)          :: Elev(0:Nlev)          ! excitation energy in the target nucleus
  real(sgl)          :: Epsf(0:numpsf)        !
  real(sgl)          :: Egam(0:numlev)      ! gamma energy
  real(sgl)          :: fgam(0:1, 0:numlev)
  real(sgl)          :: f1                    ! help variable
  real(sgl)          :: f2                    ! help variable
  real(sgl)          :: fg                    !
  real(sgl)          :: fqrpa(0:numpsf)       ! tabulated QRPA strength function
  real(sgl)          :: J0                    !
  real(sgl)          :: J1                    !
  real(sgl)          :: Jlev(0:Nlev)          !
  real(sgl)          :: pi                    ! pi
  real(sgl)          :: sgn(20)               ! +1 for even argument, -1 for odd argument
  real(sgl)          :: sum                   ! help variable
  real(sgl)          :: Tgam                  ! gamma transmission coefficients
!
! *************************** Read PSF *********************************
!
  do l = 2, numl, 2
    sgn(l) = 1.
    sgn(l - 1) = - 1.
  enddo
  pi = 3.1415926535
  fgam = 0.
  Egam = 0.
  do irad = 0, 1
    psfchar = trim(nuc(Z))//'.psf'
    if (irad == 0) then
      psffile = trim(path)//'gamma/gognyM1/'//psfchar
    else
      psffile = trim(path)//'gamma/gogny/'//psfchar
    endif
    Epsf = 0.
    fqrpa = 0.
    Nqrpa = 0
    inquire (file = psffile, exist = lexist)
    if ( .not. lexist) cycle
    open (unit = 2, status = 'unknown', file = psffile)
    do
      read(2, '(a)', iostat = istat) string
      if (istat == - 1) exit
      if (string(2:2) == 'Z') then
        read(string(11:14), '(i4)') ia
        if (A /= ia) cycle
        read(2, '()')
        nen = 1
        do
          if (nen > numpsf) exit
          read(2, * , iostat = istat) Epsf(nen), fqrpa(nen)
          if (istat /= 0) exit
          nen = nen + 1
        enddo
        Nqrpa = nen - 1
        exit
      endif
    enddo
    close(2)
    do k = 0, Nlev - 1
      Egam(k) = Elev(Nlev) - Elev(k)
    
      if (Egam(k) <= 0.) cycle
      if (Egam(k) > Epsf(Nqrpa)) cycle
    
      call locate(Epsf, 0, Nqrpa, Egam(k), nen)
      nen = max(0, min(nen, Nqrpa - 1))
    
      E1 = Epsf(nen)
      E2 = Epsf(nen + 1)
      f1 = fqrpa(nen)
      f2 = fqrpa(nen + 1)
    
      if (E2 <= E1) error stop 'Invalid PSF energy grid'
    
      call pol1(E1, E2, f1, f2, Egam(k), fg)
    
      fgam(irad, k) = max(0., fg)
    enddo
  enddo
!
! Calculate transition probability with M and E selection rules
!
  J0 = Jlev(Nlev)
  P0 = Plev(Nlev)
  iNbr = 0
  Nbr = 0

  do k = 0, Nlev - 1
    J1 = Jlev(k)
    P1 = Plev(k)
  
    if (Egam(k) <= 0.) cycle
    if (abs(J1 - J0) > 1.) cycle
    if (J1 + J0 < 1.) cycle
  
    irad = 0
    if (P0 /= P1) irad = 1
  
    if (fgam(irad, k) <= 0.) cycle
  
    Tgam = 2. * pi * fgam(irad, k) * Egam(k)**3
  
    iNbr = iNbr + 1
    br(iNbr) = Tgam
    brl(iNbr) = k
  enddo
!
! Only include the Nbrmax largest transitions
!
  do k = 1, iNbr
    do l = k + 1, iNbr
      if (br(k) < br(l)) then
        brltmp = brl(k)
        brtmp = br(k)
        brl(k) = brl(l)
        br(k) = br(l)
        brl(l) = brltmp
        br(l) = brtmp
      endif
    enddo
  enddo
  Nbr = min(iNbr, Nbrmax)
  sum = 0.
  do k = 1, Nbr
    sum = sum + br(k)
  enddo
  if (sum > 0.) then
    do k = 1, Nbr
      br(k) = br(k) / sum
    enddo
  endif
  do k = 1, Nbr
    do l = k + 1, Nbr
      if (brl(k) < brl(l)) then
        brltmp = brl(k)
        brtmp = br(k)
        brl(k) = brl(l)
        br(k) = br(l)
        brl(l) = brltmp
        br(l) = brtmp
      endif
    enddo
  enddo
  return
end subroutine theobranch
! Copyright A.J. Koning 2025
