subroutine npxsmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for TENDL n and p cross sections
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2025-12-10   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Declaration of local data
!
  use A0_structure_mod
  implicit none
  character(len=1)  :: proj       !
  character(len=3)  :: Zstring    !
  character(len=8)  :: pname      !
  character(len=80) :: ENHfile    !
  character(len=80) :: fname      ! filename
  character(len=80) :: line       ! input line
  integer           :: i          ! level
  integer           :: ifile      ! file
  integer           :: istat      ! logical for file access
  integer           :: k          ! designator for particle
  integer           :: NE         ! number of incident energies
  integer           :: ZA         ! standard charge parameter
!
!
!
  do k = 1, 2
    if (k == 1) then
      proj = 'N'
      pname = 'neutrons'
    else
      proj = 'P'
      pname = 'protons '
    endif
    ENHfile = trim(path)//'data/breakup/ENHratio'//proj//'.dat'
    open (unit = 1, status = 'unknown', file = ENHfile)
    do i = 1, 100
      Zstring = '000'
      write(Zstring, '(i3.3)') i
      ifile = 100 + i
      fname = trim(path)//'breakup/'//trim(pname)//'/ENHratio'// proj//'.'//Zstring
      open (ifile, status = 'unknown', file = fname)
    enddo
    do
      read(1, '(a)', iostat = istat) line
      if (istat == - 1) exit
      read(line, '(i4)') ZA
      if (ZA > 0) then
        read(line(15:18), '(i4)') NE
        ifile = 100 + ZA
        write(ifile, '(a)') trim(line)
        do i = 1, NE
          read(1, '(a)') line
          write(ifile, '(a)') trim(line)
        enddo
        write(ifile, '()')
      endif
    enddo
    close (1)
    do i = 1, 100
      ifile = 100 + i
      close (ifile)
    enddo
  enddo
  return
end subroutine npxsmaker
! Copyright A.J. Koning 2025
