subroutine thermalmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Experimental thermal cross sections
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-14   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_structure_mod
!
! *** Declaration of local data
!
  implicit none
  character(len=4)   :: reac(7)                             !
  character(len=7)   :: thfile                              ! thermal cross section file
  character(len=200) :: line                                ! input line
  character(len=132) :: thermfile                           !
  integer            :: ia                                  ! mass number from abundance table
  integer            :: in                                  ! counter for neutrons
  integer            :: isoF                                !
  integer            :: isoT                                !
  integer            :: istat                               ! logical for file access
  integer            :: iz                                  ! charge number of residual nucleus
  integer            :: Nmax                                ! maximum N of residual nucleus
  integer            :: thexist(0:numZ, 0:numN, 0:2, -1:2)  !
  integer            :: thZexist(0:numZ)                    !
  integer            :: type                                ! particle type
  integer            :: Zmax                                ! maximum Z of residual nucleus
  real(sgl)          :: dxs                                 ! uncertainty of experimental cross section
  real(sgl)          :: dxsna(0:numZ, 0:numN, 0:2, -1:2)     !
  real(sgl)          :: dxsnf(0:numZ, 0:numN, 0:2, -1:2)     !
  real(sgl)          :: dxsng(0:numZ, 0:numN, 0:2, -1:2)    !
  real(sgl)          :: dxsnp(0:numZ, 0:numN, 0:2, -1:2)     !
  real(sgl)          :: xs                                  ! help variable
  real(sgl)          :: xsna(0:numZ, 0:numN, 0:2, -1:2)      !
  real(sgl)          :: xsnf(0:numZ, 0:numN, 0:2, -1:2)      !
  real(sgl)          :: xsng(0:numZ, 0:numN, 0:2, -1:2)     !
  real(sgl)          :: xsnp(0:numZ, 0:numN, 0:2, -1:2)      !
!
! * Read experimental thermal cross sections for (n,g), (n,p) and (n,a)
!
  thZexist = 0
  thexist = 0
  xsng = 0.
  dxsng = 0.
  xsnp = 0.
  dxsnp = 0.
  xsna = 0.
  dxsna = 0.
  xsnf = 0.
  dxsnf = 0.
  Zmax = 0
  Nmax = 0
!
! Read values from resonancetables
!
  reac(1) = 'ng'
  reac(2) = 'ng-g'
  reac(3) = 'ng-m'
  reac(4) = 'ng-n'
  reac(5) = 'np'
  reac(6) = 'na'
  reac(7) = 'nf'
  do type = 1, 7
    isoF = -1
    thermfile = trim(path) // 'data/thermal/selected_'//trim(reac(type))//'.txt'
    open (unit = 22, status = 'unknown', file = thermfile)
    do
      xs = 0.
      dxs = 0.
      read(22, '(a)', iostat = istat) line
      if (istat == - 1) exit
      if (line(1:1) == '#') cycle
      read(line, '(3i15, 2es15.6)') iz, ia, isoT, xs, dxs
      if (ia == 0) cycle
      in = ia - iz
      thZexist(iz) = 1
      if (type == 2) isoF = 0
      if (type == 3) isoF = 1
      if (type == 4) isoF = 2
      thexist(iz, in, isoT, isoF) = 1
      if (type <= 4) then
        xsng(iz, in, isoT, isoF) = 1000. * xs
        dxsng(iz, in, isoT, isoF) = 1000. * dxs
      endif
      if (type == 5) then
        xsnp(iz, in, isoT, isoF) = 1000. * xs
        dxsnp(iz, in, isoT, isoF) = 1000. * dxs
      endif
      if (type == 6) then
        xsna(iz, in, isoT, isoF) = 1000. * xs
        dxsna(iz, in, isoT, isoF) = 1000. * dxs
      endif
      if (type == 7) then
        xsnf(iz, in, isoT, isoF) = 1000. * xs
        dxsnf(iz, in, isoT, isoF) = 1000. * dxs
      endif
      Zmax = max(Zmax, iz)
      Nmax = max(Nmax, in)
    enddo
    close (unit = 22)
  enddo
!
! ****************** Create thermal cross section files ****************
!
  do iz = 1, Zmax
    thfile = trim(nuc(iz))//'.ther'
    if (thZexist(iz) /= 1) cycle
    open (unit = 1, status = 'unknown', file = trim(path)//'thermal/'//thfile)
    write(1,'("# Z   A  Tiso Riso   xs(n,g)        dxs(n,g)       xs(n,p)        dxs(n,p)       xs(n,a)        dxs(n,a)", &
 &    "       xs(n,f)        dxs(n,f)   nuclide")')
    do in = 0, Nmax
      do isoT = 0, 2
        do isoF = -1, 2
          if (thexist(iz, in, isoT, isoF) /= 0.) then
            line = ''
            ia = iz + in
            write(line(1:16), '(4i4)') iz, ia, isoT, isoF
            if (xsng(iz, in, isoT, isoF) /= 0.) write(line(17:31), '(es15.6)') xsng(iz, in, isoT, isoF)
            if (dxsng(iz, in, isoT, isoF) /= 0.) write(line(32:46), '(es15.6)') dxsng(iz, in, isoT, isoF)
            if (xsnp(iz, in, isoT, isoF) /= 0.) write(line(47:61), '(es15.6)') xsnp(iz, in, isoT, isoF)
            if (dxsnp(iz, in, isoT, isoF) /= 0.) write(line(62:76), '(es15.6)') dxsnp(iz, in, isoT, isoF)
            if (xsna(iz, in, isoT, isoF) /= 0.) write(line(77:91), '(es15.6)') xsna(iz, in, isoT, isoF)
            if (dxsna(iz, in, isoT, isoF) /= 0.) write(line(92:106), '(es15.6)') dxsna(iz, in, isoT, isoF)
            if (xsnf(iz, in, isoT, isoF) /= 0.) write(line(107:121), '(es15.6)') xsnf(iz, in, isoT, isoF)
            if (dxsnf(iz, in, isoT, isoF) /= 0.) write(line(122:136), '(es15.6)') dxsnf(iz, in, isoT, isoF)
            write(line(138:142), '(a, i3.3)') trim(nuc(iz)), ia
            write(1, '(a142)') line
          endif
        enddo
      enddo
    enddo
    close (unit = 1)
  enddo
  return
end subroutine thermalmaker
! Copyright A.J. Koning 2025
