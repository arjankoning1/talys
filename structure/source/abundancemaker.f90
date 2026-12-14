subroutine abundancemaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for isotopic abundances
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
  character(len=7) :: abfile                        ! isotopic abundance file
  integer          :: abunexist(0:numZ, 0:numN)     !
  integer          :: abZexist(0:numZ)              !
  integer          :: ia                            ! mass number from abundance table
  integer          :: in                            ! counter for neutrons
  integer          :: iz                            ! charge number of residual nucleus
  integer          :: Nmax                          ! maximum N of residual nucleus
  integer          :: Zmax                          ! maximum Z of residual nucleus
  integer          :: istat
  real(dbl)        :: ab                            ! isotopic abundance
  real(dbl)        :: abunerr(0:numZ, 0:numN)       !
  real(dbl)        :: err                           ! error
!
! ********************* Abundance parameters ***************************
!
! Read wallet cards
!
  Zmax = 0
  Nmax = 0
  abZexist = 0
  abunexist = 0
  abunerr = 0
  open (unit = 1, status = 'unknown', file = trim(path)//'data/abundance/abundance.dat')
  do
   read(1, '(2i4, 3x, f11.6, 2x, f8.6)',  iostat = istat) iz, ia, ab, err
   if (istat == -1) exit
    abZexist(iz) = 1
    in = ia - iz
    abun(iz, in) = ab
    abunerr(iz, in) = err
    abunexist(iz, in) = 1
    Zmax = max(Zmax, iz)
    Nmax = max(Nmax, in)
  enddo
  close (unit = 1)
!
! ****************** Create abundance files ****************************
!
  do iz = 1, numZ
    abfile = trim(nuc(iz))//'.abun'
    if (abZexist(iz) /= 1) cycle
    open (unit = 2, status = 'unknown', file = trim(path)//'abundance/'//abfile)
    do in = 0, numN
      if (abunexist(iz, in) /= 0.) then
        ia = iz + in
        write(2, '(2i4, f11.6, f10.6, 46x, a, i3.3)') iz, ia, abun(iz, in), abunerr(iz, in), trim(nuc(iz)), ia
      endif
    enddo
    close (unit = 2)
  enddo
  return
end subroutine abundancemaker
! Copyright A.J. Koning 2025
