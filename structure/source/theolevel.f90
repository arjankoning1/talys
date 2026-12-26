subroutine theolevel(Z, A, Elev, Jlev, Plev, Nlev)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Theoretical discrete levels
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
  integer, parameter :: numdens=60                       !
  integer, parameter :: numdis=1200                      !
  integer, parameter :: numspin=30                       !
  logical            :: ldexist                          ! flag for existence of level density table
  logical            :: lexist                           ! logical to determine existence
  character(len=9)   :: levelfile                        ! discrete level file
  character(len=80)  :: denfile                          ! level density parameter file
  integer            :: A                                ! mass number of target nucleus
  integer            :: Atab                             !
  integer            :: i                                ! level
  integer            :: ia                               ! mass number from abundance table
  integer            :: J                                ! spin of level
  integer            :: lev                              ! level number
  integer            :: nen                              ! energy counter
  integer            :: nendens                          ! number of energies for level density grid
  integer            :: nex                              ! excitation energy bin of compound nucleus
  integer            :: Nlev                             !
  integer            :: parity                           ! parity
  integer            :: Plev(0:numdis)                   !
  integer            :: ptmp                             ! help variable
  integer            :: Z                                ! charge number of target nucleus
  integer            :: Ztab                             !
  real(sgl)          :: dE                               ! help variable
  real(sgl)          :: E                                ! incident energy
  real(sgl)          :: Ea                               ! start energy of local adjustment
  real(sgl)          :: Eb                               ! end energy of local adjustment
  real(sgl)          :: Elev(0:numdis)                   ! excitation energy in the target nucleus
  real(sgl)          :: etmp                             ! help variable
  real(sgl)          :: Ex(0:numdens)                    ! excitation energy
  real(sgl)          :: Jlev(0:numdis)                   !
  real(sgl)          :: jtmp                             !
  real(sgl)          :: Na                               !
  real(sgl)          :: Nb                               ! number of solutions
  real(sgl)          :: Nend(0:numdens)                  ! maximal neutron number
  real(sgl)          :: oddA                             !
  real(sgl)          :: oddZ                             ! help variable
  real(sgl)          :: Rlev                             !
  real(dbl)          :: ld(numdens, 0:numspin, -1:1)   !
!
! *************************** Read level density ***********************
!
  oddZ = 0.5 * mod(Z, 2)
  oddA = 0.5 * mod(A, 2)
  Ztab = Z
  Atab = A
  if (Z > 110) then
    if (oddZ == 0.5) then
      Ztab = 109
    else
      Ztab = 110
    endif
    if (A > 360) then
      if (oddA == 0.5) then
        Atab = 359
      else
        Atab = 360
      endif
    endif
  endif
  Elev = 0.
  Jlev = 0.
  Plev = 0
  Nlev = 0
  Jlev(0) = 0.5 * mod(A, 2)
  Plev(0) = 1
  if (Z <= 8) return
  levelfile = trim(nuc(Ztab))//'.tab'
  denfile = trim(path)//'density/ground/bskg3/'//levelfile
  inquire (file = denfile, exist = lexist)
  if ( .not. lexist) return
  open (unit = 2, status = 'unknown', file = denfile)
  dE = 0.25
  nendens = 60
  Ex = 0.
  ld = 0.
  ldexist = .false.
  do parity = 1, - 1, - 2
   15   read(2, '(/31x, i3//)', err = 100, end = 100) ia
    if (Atab /= ia) then
      do nex = 1, nendens + 1
        read(2, '()', err = 100, end = 100)
      enddo
      goto 15
    else
      do nex = 1, nendens
        read(2, '(f7.2, 35x, 30e9.2)') Ex(nex), (ld(nex, J, parity), J = 0, 29)
      enddo
      read(2, '()')
      ldexist = .true.
    endif
  enddo
  100 close (2)
  if ( .not. ldexist) return
!
! ******************** Create levels from level density ****************
!
  i = 0
  do parity = 1, - 1, - 2
    do J = 0, 29
      Nend = 0.
      do nex = 1, nendens
        dE = Ex(nex) - Ex(nex - 1)
        if (dE <= 0.) error stop 'Invalid level density energy grid'
        Nend(nex) = Nend(nex - 1)
        if (ld(nex, J, parity) >= 0.d0 .and. ld(nex, J, parity) <= 1.d30) then
          Nend(nex) = Nend(nex - 1) + real(ld(nex, J, parity), sgl) * dE
        endif
      enddo
      do lev = 1, 20
        Rlev = real(lev)
        if (Rlev > Nend(nendens)) exit
        call locate(Nend, 0, nendens, Rlev, nen)
        if (nen < 0 .or. nen >= nendens) cycle
        Na = Nend(nen)
        Nb = Nend(nen + 1)
        if (Na == Nb) cycle
        Ea = Ex(nen)
        Eb = Ex(nen + 1)
        call pol1(Na, Nb, Ea, Eb, Rlev, E)
        i = i + 1
        Elev(i) = E
        Jlev(i) = real(J) + oddA
        Plev(i) = parity
      enddo
    enddo
  enddo
  Nlev = i
!
! ******************************** Sort levels *************************
!
  do i = 1, Nlev
    do j = 1, i
      if (Elev(i) >= Elev(j)) cycle
      etmp = Elev(i)
      jtmp = Jlev(i)
      ptmp = Plev(i)
      Elev(i) = Elev(j)
      Jlev(i) = Jlev(j)
      Plev(i) = Plev(j)
      Elev(j) = etmp
      Jlev(j) = jtmp
      Plev(j) = ptmp
    enddo
  enddo
  do i = 1, Nlev
    if (Elev(i) - Elev(i - 1) < 0.001) Elev(i) = Elev(i - 1) + 0.001
  enddo
  return
end subroutine theolevel
! Copyright A.J. Koning 2025
