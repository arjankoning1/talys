subroutine resonancemaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for s-wave resonance parameters
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-13   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_structure_mod
!
! *** Declaration of local data
!
  implicit none
  character(len=1)  :: ch                               ! character
  character(len=7)  :: resfile                          ! file with residual production cross sections
  character(len=10) :: tstring(4)
  character(len=200):: line                             ! input line
  integer           :: ia                               ! mass number from abundance table
  integer           :: in                               ! counter for neutrons
  integer           :: iz                               ! charge number of residual nucleus
  integer           :: l                                ! multipolarity
  integer           :: istat
  integer           :: type
  integer           :: Liso
  integer           :: Nmax                             ! maximum N of residual nucleus
  integer           :: Nr(0:numZ, 0:numN)               ! neutron number index for residual nucleus
  integer           :: Nrf                              !
  integer           :: resexist(0:numZ, 0:numN, 0:1)    ! logical to determine existence of residual production file
  integer           :: resZexist(0:numZ)                !
  integer           :: Zmax                             ! maximum Z of residual nucleus
  real(sgl)         :: D(0:numZ, 0:numN, 0:1)           !
  real(sgl)         :: dD(0:numZ, 0:numN, 0:1)          !
  real(sgl)         :: R(0:numZ, 0:numN)           !
  real(sgl)         :: dR(0:numZ, 0:numN)          !
  real(sgl)         :: dxf                              !
  real(sgl)         :: xf                               ! determinant
  real(sgl)         :: dgamgam(0:numZ, 0:numN, 0:1)     ! uncertainty in gamgam
  real(sgl)         :: dS(0:numZ, 0:numN, 0:1)          !
  real(sgl)         :: gamgam(0:numZ, 0:numN, 0:1)      ! total radiative width in eV
  real(sgl)         :: S(0:numZ, 0:numN, 0:1)           ! separation energy
!
! * Read experimental D0, average radiative width and strength function
!
  resZexist = 0
  resexist = 0
  D = 0.
  dD = 0.
  S = 0.
  dS = 0.
  R = 0.
  dR = 0.
  gamgam = 0.
  dgamgam = 0.
  Nr = 0
  Zmax = 0
  Nmax = 0
  tstring(1) = 'D'
  tstring(2) = 'S'
  tstring(3) = 'gamgam'
  tstring(4) = 'R'
  do type = 1, 4
    do l = 0, 1
      if (type == 4 .and. l == 1) cycle
      ch = ' '
      if (type <= 3) write(ch(1:1), '(i1)') l
      open (unit = 22, status = 'unknown', file = trim(path)//'data/resonances/selected_'//trim(tstring(type))//trim(ch)//'.txt')
      do
        read(22, '(a)', iostat = istat) line
        if (istat == -1) exit
        if (line(1:1) == '#') cycle
        read(line, *, iostat = istat) iz, ia, Liso, xf, dxf
        if (istat /= 0) error stop 'Invalid resonance record'
        if (ia == 0) cycle
        if (Liso /= 0) cycle
        ia = ia + 1
        resZexist(iz) = 1
        in = ia - iz
        resexist(iz, in, l) = 1
        if (type == 1) then
          if (xf /= 0.) D(iz, in, l) = xf
          if (dxf /= 0.) dD(iz, in, l) = dxf
          if (dxf == 0. .and. xf /= 0.) dD(iz, in, l) = 0.2 * xf
        endif
        if (type == 2) then
          if (xf /= 0.) S(iz, in, l) = xf
          if (dxf /= 0.) dS(iz, in, l) = dxf
          if (dxf == 0. .and. xf /= 0.) dS(iz, in, l) = 0.2 * xf
        endif
        if (type == 3) then
          if (xf /= 0.) gamgam(iz, in, l) = 0.001 * xf
          if (dxf /= 0.) dgamgam(iz, in, l) = 0.001 * dxf
          if (dxf == 0. .and. xf /= 0.) dgamgam(iz, in, l) = 0.001 * 0.2 * xf
        endif
        if (type == 4) then
          if (xf /= 0.) R(iz, in) = xf
          if (dxf /= 0.) dR(iz, in) = dxf
          if (dxf == 0. .and. xf /= 0.) dR(iz, in) = 0.2 * xf
        endif
        Zmax = max(Zmax, iz)
        Nmax = max(Nmax, in)
      enddo
      close (unit = 22)
    enddo
  enddo
!
! Obtain number of resonances from obninsk.dat
!
  open (unit = 23, status = 'unknown', file = trim(path)//'data/resonances/obninsk.dat')
  read(23, '(/)')
  do
    read(23, '(i4, 3x, i4, 11x, i4)', iostat = istat) iz, ia, Nrf
    if (istat == -1) exit
    in = ia - iz
    Nr(iz, in) = Nrf
  enddo
  close (unit = 23)
!
! ****************** Create resonance files ****************************
!
  do iz = 1, Zmax
    resfile = trim(nuc(iz))//'.res'
    if (resZexist(iz) /= 1) cycle
    open (unit = 1, status = 'unknown', file = trim(path)//'resonances/'//resfile)
    write(1,'("# Z   A    l     D[eV]          dD[eV]         S[e-4]        dS[e-4]       gamgam[keV]    dgamgam[keV] ", &
 &    "    R[fm]          dR[fm]    numres nuclide")')       
    do in = 0, Nmax
      do l = 0, 1
        if (resexist(iz, in, l) /= 0.) then
          line = ''
          ia = iz + in
          write(line(1:12), '(3i4)') iz, ia, l
          if (D(iz, in, l) /= 0) write(line(13:27), '(es15.6)') D(iz, in, l)
          if (dD(iz, in, l) /= 0) write(line(28:42), '(es15.6)') dD(iz, in, l)
          if (S(iz, in, l) /= 0) write(line(43:57), '(es15.6)') S(iz, in, l)
          if (dS(iz, in, l) /= 0) write(line(58:72), '(es15.6)') dS(iz, in, l)
          if (gamgam(iz, in, l) /= 0) write(line(73:87), '(es15.6)') gamgam(iz, in, l)
          if (dgamgam(iz, in, l) /= 0) write(line(88:102), '(es15.6)') dgamgam(iz, in, l)
          if (l == 0) write(line(103:117), '(es15.6)') R(iz, in)
          if (l == 0) write(line(118:132), '(es15.6)') dR(iz, in)
          if (l == 0 .and. Nr(iz, in) /= 0) write(line(134:137), '(i4)') Nr(iz, in)
          write(line(139:143), '(a, i3.3)') trim(nuc(iz)), ia
          write(1, '(a)') trim(line)
        endif
      enddo
    enddo
    close (unit = 1)
  enddo
  return
end subroutine resonancemaker
! Copyright A.J. Koning 2025
