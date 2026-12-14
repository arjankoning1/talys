subroutine densitymaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for level density parameters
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
  integer, parameter :: numden=7                   !
  character(len=3)   :: ext                        ! filename extension
  character(len=6)   :: denchar                    ! string for level density file
  character(len=80)  :: denfile(numden, 2)         ! level density parameter file
  character(len=80)  :: ofile                      ! output file
  character(len=80)  :: outfile(numden)            ! output file
  integer            :: denexist(0:numZ, 0:numN)   !
  integer            :: denZexist(0:numZ)          !
  integer            :: i                          ! level
  integer            :: ia                         ! mass number from abundance table
  integer            :: in                         ! counter for neutrons
  integer            :: iz                         ! charge number of residual nucleus
  integer            :: j                          ! counter
  integer            :: k                          ! designator for particle
  integer            :: nlow(0:numZ, 0:numN, 2)    !
  integer            :: nlow0                      !
  integer            :: Nmax                       ! maximum N of residual nucleus
  integer            :: ntop(0:numZ, 0:numN, 2)    !
  integer            :: ntop0                      !
  integer            :: istat
  integer            :: Zmax                       ! maximum Z of residual nucleus
  real(sgl)          :: bin                        !
  real(sgl)          :: p1                         ! help variable
  real(sgl)          :: p2                         ! second parameter
  real(sgl)          :: par1(0:numZ, 0:numN, 2)    !
  real(sgl)          :: par2(0:numZ, 0:numN, 2)    !
!
! ********************** Read level density parameters *****************
!
  outfile(1) = trim(path)//'density/ground/ctm/'
  outfile(2) = trim(path)//'density/ground/bfm/'
  outfile(3) = trim(path)//'density/ground/gsm/'
  outfile(4) = trim(path)//'density/ground/goriely/'
  outfile(5) = trim(path)//'density/ground/hilaire/'
  outfile(6) = trim(path)//'density/ground/hilaireD1M/'
  outfile(7) = trim(path)//'density/ground/bskg3/'
  do k = 1, 10
    bin = k * 0.2
    write(ext, '(f3.1)') bin
    denfile(1, 1) = trim(path)//'data/density/'//ext//'/ld.ctm'
    denfile(1, 2) = trim(path)//'data/density/'//ext//'/ld_col.ctm'
    denfile(2, 1) = trim(path)//'data/density/'//ext//'/ld.bfm'
    denfile(2, 2) = trim(path)//'data/density/'//ext//'/ld_col.bfm'
    denfile(3, 1) = trim(path)//'data/density/'//ext//'/ld.gsm'
    denfile(3, 2) = trim(path)//'data/density/'//ext//'/ld_col.gsm'
    denfile(4, 1) = trim(path)//'data/density/'//ext//'/ld.gor'
    denfile(5, 1) = trim(path)//'data/density/'//ext//'/ld.hil'
    denfile(6, 1) = trim(path)//'data/density/'//ext//'/ld.hilD1M'
    denfile(7, 1) = trim(path)//'data/density/'//ext//'/ld.bskg3'
    do i = 1, numden
      Zmax = 0
      Nmax = 0
      denZexist = 0
      denexist = 0
      nlow = 0
      ntop = 0
      par1 = 0.
      par2 = 0.
      do j = 1, 2
        if (i > 3 .and. j == 2) cycle
        open (unit = 41, status = 'unknown', file = denfile(i, j))
        do
          read(41, '(4i4, 2f12.5)', iostat= istat) iz, ia, nlow0, ntop0, p1, p2
          if (istat == -1) exit
          denZexist(iz) = 1
          in = ia - iz
          denexist(iz, in) = 1
          nlow(iz, in, j) = nlow0
          ntop(iz, in, j) = ntop0
          par1(iz, in, j) = p1
          par2(iz, in, j) = p2
          Zmax = max(Zmax, iz)
          Nmax = max(Nmax, in)
        enddo
        close (unit = 41)
      enddo
!
! ****************** Create level density files ************************
!
      do iz = 1, Zmax
        denchar = trim(nuc(iz))//'.ld'
        if (denZexist(iz) /= 1) cycle
        ofile = trim(outfile(i))//trim(denchar)//'_'//ext
        open (unit = 1, status = 'unknown', file = trim(ofile))
        if (i <= 3) then
          do in = 0, Nmax
            if (denexist(iz, in) /= 0) then
              ia = iz + in
              write(1, '(2i4, 2(2i4, 2f12.5), 3x, a, i3.3)') iz, ia, &
 &              (nlow(iz, in, j), ntop(iz, in, j), par1(iz, in, j), par2(iz, in, j), j = 1, 2), trim(nuc(iz)), ia
            endif
          enddo
          close (unit = 1)
        else
          do in = 0, Nmax
            if (denexist(iz, in) /= 0) then
              ia = iz + in
              write(1, '(2i4, 2i4, 2f12.5, 35x, a, i3.3)') iz, ia, &
 &              nlow(iz, in, 1), ntop(iz, in, 1), par1(iz, in, 1), par2(iz, in, 1), trim(nuc(iz)), ia
            endif
          enddo
          close (unit = 1)
        endif
      enddo
    enddo
  enddo
  return
end subroutine densitymaker
! Copyright A.J. Koning 2025
