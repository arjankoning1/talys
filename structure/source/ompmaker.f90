subroutine ompmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Create data files for optical model parameters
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
  integer          :: model                             ! string for level density model
  character(len=1) :: ptype(6)                          ! particle type
  character(len=9) :: ompfile                           ! optical model parameter file
  integer          :: Zmax                              ! maximum Z of residual nucleus
  integer          :: Nmax                              ! maximum N of residual nucleus
  integer          :: iz                                ! charge number of residual nucleus
  integer          :: in                                ! counter for neutrons
  integer          :: ia                                ! mass number from abundance table
  integer          :: type                              ! particle type
  integer          :: istat
  integer          :: ompZexist(0:numZ)                 !
  integer          :: ompexist(0:numZ, 0:numN)          !
  integer          :: modelexist(0:numZ, 0:numN, 2)     !
  integer          :: nomp(0:numZ, 0:numN)              ! number of particles for optical model parameters
  real(sgl)        :: AA                                ! mass number of residual nucleus
  real(sgl)        :: av(0:numZ, 0:numN, 2)             !
  real(sgl)        :: avd(0:numZ, 0:numN, 2)            !
  real(sgl)        :: avso(0:numZ, 0:numN, 2)           !
  real(sgl)        :: d1(0:numZ, 0:numN, 2)             ! equidistant radial increment
  real(sgl)        :: d2(0:numZ, 0:numN, 2)             !
  real(sgl)        :: d3(0:numZ, 0:numN, 2)             !
  real(sgl)        :: ef(0:numZ, 0:numN, 2)             ! Fermi energy
  real(sgl)        :: p1                                ! help variable
  real(sgl)        :: p10                               !
  real(sgl)        :: p11                               !
  real(sgl)        :: p12                               !
  real(sgl)        :: p13                               !
  real(sgl)        :: p14                               !
  real(sgl)        :: p15                               !
  real(sgl)        :: p16                               !
  real(sgl)        :: p17                               !
  real(sgl)        :: p18                               !
  real(sgl)        :: p19                               !
  real(sgl)        :: p2                                ! second parameter
  real(sgl)        :: p3                                !
  real(sgl)        :: p4                                !
  real(sgl)        :: p5                                !
  real(sgl)        :: p6                                !
  real(sgl)        :: p7                                !
  real(sgl)        :: p8                                !
  real(sgl)        :: p9                                !
  real(sgl)        :: rc                                ! Coulomb radius
  real(sgl)        :: rv(0:numZ, 0:numN, 2)             ! radial coordinate for the double folding potential
  real(sgl)        :: rvd(0:numZ, 0:numN, 2)            !
  real(sgl)        :: rvso(0:numZ, 0:numN, 2)           !
  real(sgl)        :: v1(0:numZ, 0:numN, 2)             ! components for V
  real(sgl)        :: v2(0:numZ, 0:numN, 2)             ! random number
  real(sgl)        :: v3(0:numZ, 0:numN, 2)             !
  real(sgl)        :: vso1(0:numZ, 0:numN, 2)           ! components for Vso
  real(sgl)        :: vso2(0:numZ, 0:numN, 2)           ! components for Vso
  real(sgl)        :: w1(0:numZ, 0:numN, 2)             ! components for W
  real(sgl)        :: w2(0:numZ, 0:numN, 2)             ! components for W
  real(sgl)        :: wso1(0:numZ, 0:numN, 2)           ! components for Wso
  real(sgl)        :: wso2(0:numZ, 0:numN, 2)           ! components for Wso
!
! ***************** Read optical model parameters **********************
!
  ptype(1) = 'n'
  ptype(2) = 'p'
  do type = 1, 2
    Zmax = 0
    Nmax = 0
    ompZexist = 0
    ompexist = 0
    nomp = 0
    modelexist = 0
    do model = 1, 2
      if (type == 1) then
        if (model == 1) open (unit = 51, status = 'unknown', file = trim(path)//'data/optical/omp.n')
        if (model == 2) open (unit = 51, status = 'unknown', file = trim(path)//'data/optical/ompdisp.n')
      else
        if (model == 1) open (unit = 51, status = 'unknown', file = trim(path)//'data/optical/omp.p')
        if (model == 2) cycle
      endif
      do
        read(51, * , iostat = istat) ia, iz, p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12, p13, p14, p15, p16, p17, p18, p19
        if (istat == -1) exit
        ompZexist(iz) = 1
        in = ia - iz
        ompexist(iz, in) = 1
        nomp(iz, in) = nomp(iz, in) + 1
        modelexist(iz, in, model) = 1
        rv(iz, in, model) = p1
        av(iz, in, model) = p2
        v1(iz, in, model) = p3
        v2(iz, in, model) = p4
        v3(iz, in, model) = p5
        w1(iz, in, model) = p6
        w2(iz, in, model) = p7
        rvd(iz, in, model) = p8
        avd(iz, in, model) = p9
        d1(iz, in, model) = p10
        d2(iz, in, model) = p11
        d3(iz, in, model) = p12
        rvso(iz, in, model) = p13
        avso(iz, in, model) = p14
        vso1(iz, in, model) = p15
        vso2(iz, in, model) = p16
        wso1(iz, in, model) = p17
        wso2(iz, in, model) = p18
        ef(iz, in, model) = p19
        Zmax = max(Zmax, iz)
        Nmax = max(Nmax, in)
      enddo
      close (unit = 51)
    enddo
!
! ****************** Create optical model files ************************
!
    do iz = 0, Zmax
      ompfile = ptype(type)//'-'//trim(nuc(iz))//'.omp'
      if (ompZexist(iz) /= 1) cycle
      if (type == 1) then
        open (unit = 1, status = 'unknown', file = trim(path)//'optical/neutron/'//ompfile)
      else
        open (unit = 1, status = 'unknown', file = trim(path)//'optical/proton/'//ompfile)
      endif
      do in = 0, Nmax
        if (ompexist(iz, in) == 0) cycle
        ia = iz + in
        write(1, '(3i4, 62x, a, i3.3)') iz, ia, nomp(iz, in), trim(nuc(iz)), ia
        do model = 1, 2
          if (modelexist(iz, in, model) == 0) cycle
          if (type == 1) then
            rc = 0.
          else
            AA = real(ia)
            rc = 1.198 + 0.697 * AA **( - 2. / 3.) + 12.994 * AA **( - 5. / 3.)
          endif
          write(1, '(i4, f7.2, f8.3)') model, ef(iz, in, model), rc
          write(1, '(2f8.3, f6.1, f10.4, f9.6, f6.1, f7.1)') rv(iz, in, model), av(iz, in, model), v1(iz, in, model), &
 &          v2(iz, in, model), v3(iz, in, model), w1(iz, in, model), w2(iz, in, model)
          write(1, '(2f8.3, f6.1, f10.4, f7.2)') rvd(iz, in, model), &
 &          avd(iz, in, model), d1(iz, in, model), d2(iz, in, model), d3(iz, in, model)
          write(1, '(2f8.3, f6.1, f10.4, f6.1, f7.1)') rvso(iz, in, model), &
 &          avso(iz, in, model), vso1(iz, in, model), vso2(iz, in, model), wso1(iz, in, model), wso2(iz, in, model)
        enddo
      enddo
      close (unit = 1)
    enddo
  enddo
  return
end subroutine ompmaker
! Copyright A.J. Koning 2025
