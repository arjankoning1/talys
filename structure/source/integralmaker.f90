subroutine integralmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for integral effective cross sections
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
  integer, parameter :: numint=100                      ! number of integration points
  character(len=1)   :: isochar                         ! symbol of isomer
  character(len=2)   :: elem                            !
  character(len=3)   :: Astr                            !
  character(len=5)   :: channel                         !
  character(len=11)  :: intfile                         !
  character(len=15)  :: spectrum                        !
  character(len=24)  :: reaction                        !
  character(len=200) :: intstring(numZ, numN, numint)   !
  integer            :: ia                              ! mass number from abundance table
  integer            :: ii                              ! counter
  integer            :: in                              ! counter for neutrons
  integer            :: indexhyph                       !
  integer            :: indexleft                       !
  integer            :: indexright                      !
  integer            :: intexist(numZ, numN)            !
  integer            :: intnuc(numZ, numN)              !
  integer            :: intZexist(numZ)                 !
  integer            :: istat                           ! logical for file access
  integer            :: iz                              ! charge number of residual nucleus
  integer            :: k                               ! designator for particle
  integer            :: lenreac                         !
  integer            :: mass                            !
  real(sgl)          :: dxs                             ! uncertainty of experimental cross section
  real(sgl)          :: xs                              ! help variable
!
! *** Read lines with integral experimental effective cross sections ***
!
  intZexist = 0
  intexist = 0
  intnuc = 0
  intstring = '                                                      '
  open (unit = 21, status = 'unknown', file = trim(path)//'data/integral/sacs.list')
  read(21, '()')
  Loop1: do
    read(21, '(a24, a15, es9.2, 7x, es9.2)', iostat = istat) reaction, spectrum, xs, dxs
    if (istat == - 1) exit
    indexhyph = index(reaction, '-')
    indexleft = index(reaction, '(')
    indexright = index(reaction, ')')
    elem = reaction(1:indexhyph - 1)
    read(reaction(indexhyph + 1:indexleft - 1), * ) mass
    channel = reaction(indexleft + 1:indexright - 1)
    lenreac = len_trim(reaction)
    isochar = 't'
    if (reaction(lenreac:lenreac) == 'g') isochar = 'g'
    if (reaction(lenreac:lenreac) == 'm') isochar = 'm'
    if (reaction(lenreac:lenreac) == 'n') isochar = 'n'
    do iz = 1, numZ
      if (elem(1:2) == nuc(iz)(1:2)) then
        intZexist(iz) = 1
        do in = 1, numN
          ia = iz + in
          if (mass == ia) then
            intnuc(iz, in) = intnuc(iz, in) + 1
            k = intnuc(iz, in)
            intstring(iz, in, k)(1:2) = elem(1:2)
            write(intstring(iz, in, k)(6:8), '(i3)') mass
            intstring(iz, in, k)(14:18) = channel(1:5)
            intstring(iz, in, k)(20:20) = isochar
            intstring(iz, in, k)(23:37) = spectrum
            write(intstring(iz, in, k)(41:49), '(es9.2)') xs
            write(intstring(iz, in, k)(51:59), '(es9.2)') dxs
            intexist(iz, in) = 1
            cycle Loop1
          endif
        enddo
      endif
    enddo
  enddo Loop1
  close (unit = 21)
!
! ****************** Create effective cross section files **************
!
  do iz = 1, numZ
    if (intZexist(iz) /= 1) cycle
    do in = 1, numN
      if (intexist(iz, in) /= 1) cycle
      ia = iz + in
      Astr = '   '
      write(Astr(1:3), '(i3.3)') ia
      intfile = trim(nuc(iz))//Astr//'.sacs'
      open (unit = 1, status = 'unknown', file = trim(path)//'integral/sacs/'//intfile)
      do ii = 1, intnuc(iz, in)
        write(1, '(a)') trim(intstring(iz, in, ii))
      enddo
      close (unit = 1)
    enddo
  enddo
  return
end subroutine integralmaker
! Copyright A.J. Koning 2025
