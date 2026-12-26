subroutine gammamaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for GDR parameters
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
  character(len=80) :: line                         ! input line
  character(len=1)  :: isosym                       !
  character(len=10) :: gamfile                      ! giant resonance parameter file
  integer           :: gamexist(0:numZ, 0:numN)     ! flag for existence of gamma production cross section
  integer           :: gamZexist(0:numZ)            !
  integer           :: ia                           ! mass number from abundance table
  integer           :: in                           ! counter for neutrons
  integer           :: istat                        ! logical for file access
  integer           :: ix                           ! help variable
  integer           :: iz                           ! charge number of residual nucleus
  integer           :: Nmax                         ! maximum N of residual nucleus
  integer           :: Zmax                         ! maximum Z of residual nucleus
  real(sgl)         :: dmacs(0:numZ, 0:numN)        ! uncertainty of MACS
  real(sgl)         :: dxs                          ! uncertainty of experimental cross section
  real(sgl)         :: e1                           ! first energy
  real(sgl)         :: e2                           ! square of elementary charge in MeV.fm
  real(sgl)         :: egr1(0:numZ, 0:numN)         ! energy of GR
  real(sgl)         :: egr2(0:numZ, 0:numN)         ! help variable
  real(sgl)         :: g1                           !
  real(sgl)         :: g2                           !
  real(sgl)         :: ggr1(0:numZ, 0:numN)         ! width of GR
  real(sgl)         :: ggr2(0:numZ, 0:numN)         ! help variable
  real(sgl)         :: macs(0:numZ, 0:numN)         ! Maxwellian cross section
  real(sgl)         :: s1                           ! variable for final GOE calculation
  real(sgl)         :: s2                           ! variable for final GOE calculation
  real(sgl)         :: sgr1(0:numZ, 0:numN)         ! strength of GR
  real(sgl)         :: sgr2(0:numZ, 0:numN)         !
  real(sgl)         :: xs                           ! help variable
!
! *************************** GDR parameters ***************************
!
! Read Beijing table
!
  Zmax = 0
  Nmax = 0
  gamZexist = 0
  gamexist = 0
  open (unit = 31, status = 'unknown', file = trim(path)//'data/gamma/beijing.gam')
  do
   read(31, '(i3, 3x, i4, 6x, 2(f7.2, f7.1, f6.2))', iostat = istat) iz, ia, e1, s1, g1, e2, s2, g2
   if (istat == -1) exit
    gamZexist(iz) = 1
    if (ia == 0) ia = mainis(iz)
    in = ia - iz
    egr1(iz, in) = e1
    sgr1(iz, in) = s1
    ggr1(iz, in) = g1
    egr2(iz, in) = e2
    sgr2(iz, in) = s2
    ggr2(iz, in) = g2
    gamexist(iz, in) = 1
    Zmax = max(Zmax, iz)
    Nmax = max(Nmax, in)
  enddo
  close (unit = 31)
!
! ****************** Create gamma GDR files ****************************
!
  do iz = 1, Zmax
    gamfile = trim(nuc(iz))//'.gdr'
    if (gamZexist(iz) /= 1) cycle
    open (unit = 1, status = 'unknown', file = trim(path)//'gamma/gdr/'//gamfile)
    do in = 0, Nmax
      if (gamexist(iz, in) /= 0.) then
        write(line(1:80), '(80(" "))')
        ia = iz + in
        write(line(1:8), '(2i4)') iz, ia
        write(line(9:16), '(f8.2)') egr1(iz, in)
        write(line(17:24), '(f8.2)') sgr1(iz, in)
        write(line(25:32), '(f8.2)') ggr1(iz, in)
        if (egr2(iz, in) /= 0) write(line(33:40), '(f8.2)') egr2(iz, in)
        if (sgr2(iz, in) /= 0) write(line(41:48), '(f8.2)') sgr2(iz, in)
        if (ggr2(iz, in) /= 0) write(line(49:56), '(f8.2)') ggr2(iz, in)
        write(line(76:80), '(a, i3.3)') trim(nuc(iz)), ia
        write(1, '(a80)') line
      endif
    enddo
    close (unit = 1)
  enddo
!
! ****************** Maxwellian Averaged Cross sections ****************
!
! Read Kadonis table
!
  Zmax = 0
  Nmax = 0
  gamZexist = 0
  gamexist = 0
  macs = 0.
  dmacs = 0.
  open (unit = 32, status = 'unknown', file = trim(path)//'data/gamma/kadonis.macs')
  read(32, '()')
  read(32, '()')
  do
    read(32, '(i4, i5, a1, 7x, 60x, e12.4, 60x, e12.4)', iostat = istat) iz, ia, isosym, xs, dxs
    if (istat == -1) exit
    if (istat /= 0) error stop 'Invalid KADoNiS record'
    if (isosym /= ' ') cycle
    gamZexist(iz) = 1
    in = ia - iz
    macs(iz, in) = xs
    dmacs(iz, in) = dxs
    gamexist(iz, in) = 1
    Zmax = max(Zmax, iz)
    Nmax = max(Nmax, in)
  enddo
  close (unit = 32)
!
! Overrule with Astral table
!
  open (unit = 32, status = 'unknown', file = trim(path)//'data/gamma/astral_macs.txt')
  do
    read(32, '(a)', iostat = istat) line
    if (istat == -1) exit
    if (line(1:1) == '#') cycle
    ix = index(line, '_')
    if (ix > 0) cycle
    read(line, * ) iz, ia
    read(line(40:80), * ) xs, dxs
    gamZexist(iz) = 1
    in = ia - iz
    macs(iz, in) = xs
    dmacs(iz, in) = dxs
    gamexist(iz, in) = 1
    Zmax = max(Zmax, iz)
    Nmax = max(Nmax, in)
  enddo
  close (unit = 32)
!
! ****************** Create MACS files *********************************
!
  do iz = 1, Zmax
    gamfile = trim(nuc(iz))//'.macs'
    if (gamZexist(iz) /= 1) cycle
    open (unit = 1, status = 'unknown', file = trim(path)//'gamma/macs/'//gamfile)
    do in = 0, Nmax
      if (gamexist(iz, in) /= 0.) then
        write(line(1:80), '(80(" "))')
        ia = iz + in
        write(line(1:8), '(2i4)') iz, ia
        write(line(11:20), '(es10.4)') macs(iz, in)
        write(line(23:32), '(es10.4)') dmacs(iz, in)
        write(line(76:80), '(a, i3.3)') trim(nuc(iz)), ia
        write(1, '(a80)') line
      endif
    enddo
    close (unit = 1)
  enddo
  return
end subroutine gammamaker
! Copyright A.J. Koning 2025
