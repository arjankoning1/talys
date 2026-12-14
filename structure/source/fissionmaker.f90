subroutine fissionmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for fission parameters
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
  character(len=2) :: s1                           ! variable for final GOE calculation
  character(len=2) :: s2                           ! variable for final GOE calculation
  character(len=2) :: Syma(0:numZ, 0:numN)         !
  character(len=2) :: Symb(0:numZ, 0:numN)         !
  character(len=7) :: fisfile                      ! fission file
  integer          :: fisexist(0:numZ, 0:numN)     ! flag for existence of fission cross section
  integer          :: fisZexist(0:numZ)            !
  integer          :: ia                           ! mass number from abundance table
  integer          :: in                           ! counter for neutrons
  integer          :: iz                           ! charge number of residual nucleus
  integer          :: Nmax                         ! maximum N of residual nucleus
  integer          :: Zmax                         ! maximum Z of residual nucleus
  integer          :: istat
  real(sgl)        :: a1                           ! Myers-Swiatecki parameter
  real(sgl)        :: a2                           ! Myers-Swiatecki parameter
  real(sgl)        :: ain(0:numZ, 0:numN)          !
  real(sgl)        :: aout(0:numZ, 0:numN)         !
  real(sgl)        :: b1                           ! help variable
  real(sgl)        :: b2                           ! beta2
  real(sgl)        :: Bin(0:numZ, 0:numN)          !
  real(sgl)        :: Bout(0:numZ, 0:numN)         !
  real(sgl)        :: c1                           ! help variable
  real(sgl)        :: c2                           ! help variable
  real(sgl)        :: cin(0:numZ, 0:numN)          !
  real(sgl)        :: cout(0:numZ, 0:numN)         !
  real(sgl)        :: deltaF(0:numZ, 0:numN)       ! help variable
  real(sgl)        :: df                           !
  real(sgl)        :: e1                           ! first energy
  real(sgl)        :: e2                           ! square of elementary charge in MeV.fm
  real(sgl)        :: Ea(0:numZ, 0:numN)           ! start energy of local adjustment
  real(sgl)        :: Eb(0:numZ, 0:numN)           ! end energy of local adjustment
  real(sgl)        :: h1                           ! help variable
  real(sgl)        :: h2                           ! help variable
  real(sgl)        :: hin(0:numZ, 0:numN)          !
  real(sgl)        :: hout(0:numZ, 0:numN)         !
  real(sgl)        :: hw1                          ! inner and outer barrier curvatures
  real(sgl)        :: hw2                          ! inner and outer barrier curvatures
  real(sgl)        :: hwa(0:numZ, 0:numN)          !
  real(sgl)        :: hwb(0:numZ, 0:numN)          !
!
! ************************ Read fission parameters *********************
!
! Goriely table
!
  Zmax = 0
  Nmax = 0
  fisZexist = 0
  fisexist = 0
  open (unit = 41, status = 'unknown', file = trim(path)//'data/fission/fisbar-etfsi.dat')
  read(41, '(///)')
  do
    read(41, '(2i4, 4x, 2(4f9.2, 9x))', iostat = istat) iz, ia, c1, h1, a1, b1, c2, h2, a2, b2
    if (istat == -1) exit
    if (iz > numZ) cycle
    fisZexist(iz) = 1
    in = ia - iz
    fisexist(iz, in) = 1
    cin(iz, in) = c1
    hin(iz, in) = h1
    ain(iz, in) = a1
    Bin(iz, in) = b1
    cout(iz, in) = c2
    hout(iz, in) = h2
    aout(iz, in) = a2
    Bout(iz, in) = b2
    Zmax = max(Zmax, iz)
    Nmax = max(Nmax, in)
  enddo
  close (unit = 41)
!
! ********************* Create fission files ***************************
!
  do iz = 1, Zmax
    fisfile = trim(nuc(iz))//'.bar'
    if (fisZexist(iz) /= 1) cycle
    open (unit = 1, status = 'unknown', file = trim(path)//'fission/mamdouh/'//fisfile)
    do in = 0, Nmax
      if (fisexist(iz, in) /= 0) then
        ia = iz + in
        write(1, '(2i4, 8f8.2, 5x, a, i3.3)') iz, ia, cin(iz, in), hin(iz, in), ain(iz, in), Bin(iz, in), cout(iz, in), &
 &        hout(iz, in), aout(iz, in), Bout(iz, in), trim(nuc(iz)), ia
      endif
    enddo
    close (unit = 1)
  enddo
!
! Maslov table
!
! ************************ Read fission parameters *********************
!
! deltaf,df: correlation function for saddle points
!            used for fission level density calculation in [MeV]
!
  Zmax = 0
  Nmax = 0
  fisZexist = 0
  fisexist = 0
  open (unit = 42, status = 'unknown', file = trim(path)//'data/fission/fisbar-experimental.dat')
  read(42, '(///)')
  do
    read(42, '(2i4, 4x, 2(3x, a2, 2f8.2), f9.3)', iostat = istat) iz, ia, s1, e1, hw1, s2, e2, hw2, df
    if (istat == -1) exit
    if (iz > numZ) cycle
    fisZexist(iz) = 1
    in = ia - iz
    fisexist(iz, in) = 1
    Syma(iz, in) = s1
    Ea(iz, in) = e1
    hwa(iz, in) = hw1
    Symb(iz, in) = s2
    Eb(iz, in) = e2
    hwb(iz, in) = hw2
    deltaF(iz, in) = df
    Zmax = max(Zmax, iz)
    Nmax = max(Nmax, in)
  enddo
  close (unit = 42)
!
! ********************* Create fission files ***************************
!
  do iz = 1, Zmax
    fisfile = trim(nuc(iz))//'.bar'
    if (fisZexist(iz) /= 1) cycle
    open (unit = 1, status = 'unknown', file = trim(path)//'fission/barrier/'//fisfile)
    do in = 0, Nmax
      if (fisexist(iz, in) /= 0) then
        ia = iz + in
        write(1, '(2i4, 2(3x, a2, 2f8.2), f9.3, 16x, a, i3.3)') iz, ia, &
 &        Syma(iz, in), Ea(iz, in), hwa(iz, in), Symb(iz, in), Eb(iz, in), &
 &        hwb(iz, in), deltaF(iz, in), trim(nuc(iz)), ia
      endif
    enddo
    close (unit = 1)
  enddo
  return
end subroutine fissionmaker
! Copyright A.J. Koning 2025
