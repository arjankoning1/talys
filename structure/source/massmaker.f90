subroutine massmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Nuclear masses, deformation and ground state spin/parities
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-10   A.J. Koning    A     Original code
!    2     2026-12-14   A.J. Koning    A     Read AME2026 mass.mas26.txt
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_structure_mod
!
! *** Declaration of local data
!
  implicit none
  integer, parameter :: numratio=200                        !
  logical            :: massZexist(nummodel, 0:numZ)        !
  character(len=7)   :: masschar                            ! help variable
  character(len=80)  :: massfile                            ! mass file
  character(len=160) :: header                              ! AME table header
  character(len=14)  :: excess_text                         ! mass excess (keV), including possible #
  character(len=13)  :: fraction_text                       ! atomic mass fraction (micro-u)
  integer            :: i                                   ! level
  integer            :: ia                                  ! mass number from abundance table
  integer            :: imin                                ! help variable
  integer            :: in                                  ! counter for neutrons
  integer            :: iz                                  ! charge number of residual nucleus
  integer            :: j                                   ! counter
  integer            :: k                                   ! character position
  integer            :: L                                   ! counter for Legendre coefficients
  integer            :: m3                                  ! m value
  integer            :: N                                   ! neutron number of residual nucleus
  integer            :: nrest                               ! help variable
  integer            :: p                                   ! particle number
  integer            :: istat
  integer            :: za(0:numratio)                      !
  real(dbl)          :: b2                                  ! beta2
  real(dbl)          :: b4                                  ! beta4
  real(dbl)          :: beta2(nummodel, 0:numZ, 0:numN)     ! deformation parameter
  real(dbl)          :: beta4(nummodel, 0:numZ, 0:numN)     ! deformation parameters
  real(dbl)          :: excmass(nummodel, 0:numZ, 0:numN)   ! mass excess of particle in a.m.u.
  real(dbl)          :: exm                                 !
  real(dbl)          :: gs                                  ! single-particle level density parameter
  real(dbl)          :: mass(nummodel, 0:numZ, 0:numN)      !
  real(dbl)          :: neumass                             !
  real(dbl)          :: nucmass                             ! mass of nucleus
  real(dbl)          :: ratio(0:numratio)                   ! if 0<ratio<1 then x is between xl1 and xl2
  real(dbl)          :: rm4                                 !
!
! ************************ Read nuclear masses *************************
!
  massZexist = .false.
  excmass = 0.
  mass = 0.
  beta2 = 0.
  beta4 = 0.
  spinhfb = 99.9
  parityhfb = 9
!
! 1. Atomic Mass Evaluation (2026)
!
! Read the mass excess in keV and the atomic mass as its integer part
! plus a fractional part in micro-u. A # denotes an estimated value
! and replaces its decimal point in the AME2026 table.
!
  open (unit = 1, status = 'old', action = 'read', file = trim(path)//'data/masses/mass.mas26.txt', iostat = istat)
  if (istat /= 0) error stop 'Cannot open AME2026 mass.mas26.txt'
  do
    read(1, '(a)', iostat = istat) header
    if (istat /= 0) error stop 'AME2026 mass table header not found'
    if (index(header, '1N-Z') == 1) exit
  enddo
  read(1, '(a)', iostat = istat) header
  if (istat /= 0) error stop 'AME2026 mass table has no data'
  do
    read(1, '(4x, 2i5, 14x, a14, 54x, i3, 1x, a13)', iostat = istat) &
 &    in, iz, excess_text, m3, fraction_text
    if (istat == -1) exit
    if (istat /= 0) error stop 'Invalid AME2026 mass table row'
    if (iz < 0 .or. iz > numZ .or. in < 0 .or. in > numN) cycle
    do k = 1, len(excess_text)
      if (excess_text(k:k) == '#') excess_text(k:k) = '.'
    enddo
    do k = 1, len(fraction_text)
      if (fraction_text(k:k) == '#') fraction_text(k:k) = '.'
    enddo
    read(excess_text, *, iostat = istat) exm
    if (istat /= 0) error stop 'Invalid AME2026 mass excess'
    read(fraction_text, *, iostat = istat) rm4
    if (istat /= 0) error stop 'Invalid AME2026 atomic mass'
    excmass(1, iz, in) = exm * 1.d-3
    mass(1, iz, in) = dble(m3) + rm4 * 1.d-6
    massZexist(1, iz) = .true.
  enddo
  close (unit = 1)
!
! 3. HFB mass and deformation table with Gogny-D1M force (2009)
! Also read HFB ground state spin and parity predictions, to be put in
! the mass database
!
  open (unit = 1, status = 'unknown', file = trim(path)//'data/masses/hfbd1m-dat')
  read(1, '(///)')
  do
    read(1, '(2i4, 2f6.2, 39x, f9.2, 17x, f5.1, 5x, i5)', iostat = istat) iz, ia, b2, b4, exm, gs, p
    if (istat == -1) exit
    if (iz > numZ) cycle
    in = ia - iz
    excmass(3, iz, in) = exm
    mass(3, iz, in) = dble(ia) + exm / amu
    beta2(3, iz, in) = b2
    beta4(3, iz, in) = b4
    spinhfb(3, iz, in) = gs
    parityhfb(3, iz, in) = p
    massZexist(3, iz) = .true.
  enddo
  close (unit = 1)
!
! Prevent confusion between blanks and real zeroes in the mass excess.
!
  do iz = 1, numZ
    do in = 1, numN - 1
      if (excmass(2, iz, in) == 0. .and. excmass(2, iz, in - 1) /= 0. .and. excmass(2, iz, in + 1) /= 0.) then
        excmass(2, iz, in) = 0.01
        ia = iz + in
        mass(2, iz, in) = dble(ia) + excmass(2, iz, in) / amu
      endif
      do i = 3, nummodel
        if (excmass(i, iz, in) == 0. .and. excmass(i, iz, in - 1) /= 0. .and. excmass(i, iz, in + 1) /= 0.) &
 &        excmass(i, iz, in) = 0.00001
      enddo
    enddo
  enddo
!
! ****************** Create mass files *********************************
!
  do i = 1, nummodel
    if (i == 2) cycle
    do iz = 1, numZ
      if ( .not. massZexist(i, iz)) cycle
      masschar = trim(nuc(iz))//'.mass'
      if (i == 1) massfile = trim(path)//'masses/ame2026/'//masschar
      if (i == 3) massfile = trim(path)//'masses/hfbd1m/'//masschar
      open (unit = 3, status = 'unknown', file = massfile)
      do in = 0, numN
        exm = excmass(i, iz, in)
        nucmass = mass(i, iz, in)
        b2 = beta2(i, iz, in)
        b4 = beta4(i, iz, in)
        gs = spinhfb(i, iz, in)
        p = parityhfb(i, iz, in)
        if (nucmass /= 0.) then
          ia = iz + in
          if (i == 1) write(3, '(2i4, 2f12.6, 43x, a, i3.3)') iz, ia, nucmass, exm, trim(nuc(iz)), ia
          if (i > 2) write(3, '(2i4, 2f12.6, 2f8.4, 20x, f4.1, i2, 1x, a, i3.3)') &
 &          iz, ia, nucmass, exm, b2, b4, gs, p, trim(nuc(iz)), ia
        endif
      enddo
    enddo
    close (unit = 3)
  enddo
!
! Read spins and parities for super heavy nuclides
!
  do iz = 111, numZ
    masschar = trim(nuc(iz))//'.mass'
    massfile = trim(path)//'masses/hfb/'//masschar
    open (unit = 3, status = 'unknown', file = massfile)
    do
      read(3, '(4x, i4, 60x, f4.1, i2)', iostat = istat) ia, gs, p
      if (istat == -1) exit
      in = ia - iz
      spinhfb(3, iz, in) = gs
      parityhfb(3, iz, in) = p
    enddo
    close (unit = 3)
  enddo
!
! ****************** Atomic weight ratios for MCNP *********************
!
  neumass = 1.008664904
  open (unit = 4, status = 'unknown', file = trim(path)//'data/masses/xsdir')
  write(4, '("atomic weight ratios")')
  write(4, '("     1    1.000000")')
  do iz = 1, numZ
    if ( .not. massZexist(1, iz)) cycle
    ratio = 0.
    za = 0
    i = 0
    za(0) = iz * 1000
    do in = 0, numN
      nucmass = mass(1, iz, in)
      if (nucmass > 0.) then
        i = i + 1
        ia = iz + in
        ratio(i) = nucmass / neumass
        za(i) = iz * 1000 + ia
        if (abun(iz, in) > 0.) ratio(0) = ratio(0) + 0.01 * abun(iz, in) * ratio(i)
      endif
    enddo
    if (ratio(0) == 0.) then
      in = mainis(iz) - iz
      if (in >= 0 .and. in <= numN) then
        if (mass(1, iz, in) > 0.d0) then
          ratio(0) = mass(1, iz, in) / neumass
        endif
      endif
      if (ratio(0) == 0.) then
        write(*, '("No reference isotope mass for Z=", i4)') iz
      endif
    endif
    N = i
    imin = min(N, 3)
    write(4, '(i6, f12.6, 3(i8, f12.6))') za(0), ratio(0), (za(j), ratio(j), j = 1, imin)
    L = N / 3
    do i = 1, L - 1
      write(4, '(18x, 3(i8, f12.6))') (za(j), ratio(j), j = 3*i+1, 3*i+3)
    enddo
    nrest = N - 3 * L
    if (nrest == 1) write(4, '(18x, i8, f12.6)') za(3*L+1), ratio(3*L+1)
    if (nrest == 2) write(4, '(18x, 2(i8, f12.6))') za(3 * L + 1), ratio(3 * L + 1), za(3 * L + 2), ratio(3 * L + 2)
  enddo
  close (unit = 4)
  return
end subroutine massmaker
! Copyright A.J. Koning 2025
