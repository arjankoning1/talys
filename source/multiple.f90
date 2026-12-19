subroutine multiple
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Multiple emission
!
! Author    : Arjan Koning and Stephane Hilaire
!
! 2021-12-30: Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
!
  use A0_talys_mod
  use A1_egaf_interface_mod, only: egaf_continuum_report, egaf_applied, egaf_check_capture
!
! Definition of single and double precision variables
!   sgl             ! single precision kind
! All global variables
!   numen           ! maximum number of outgoing energies
!   numex           ! maximum number of excitation energies
!   numJ            ! maximum J - value
!   numNchan        ! maximum number of outgoing neutron in individual channel description
!   numpar          ! number of particles
!   numZchan        ! maximum number of outgoing protons in individual channel description
! Variables for numerics
!   maxN            ! maximal number of neutrons away from initial compound nucleus
!   maxNrp          ! maximal number of neutrons away from the initial compound nucleus
!   maxZ            ! maximal number of protons away from initial compound nucleus
!   maxZrp          ! maximal number of protons away from the initial compound nucleus
!   nanglecont      ! number of angles for continuum
!   popeps          ! limit for population cross sections
! Variables for basic reaction
!   flagchannels    ! flag for exclusive channels calculation
!   flagendf        ! flag for information for ENDF - 6 file
!   flagrecoil      ! flag for calculation of recoils
!   flagrpevap      ! flag for evaporation of residual products at high incident energies
! Variables for input energies
!   flaginitpop     ! flag for initial population distribution
! Variables for main input
!   Atarget         ! mass number of target nucleus
!   k0              ! index of incident particle
!   Ntarget         ! neutron number of target nucleus
!   Ztarget         ! charge number of target nucleus
! Variables for output
!   flagcompo       ! flag for output of cross section components
!   flagbinspec     ! flag for output of emission spectrum per excitation bin
!   flagcheck       ! flag for output of numerical checks
!   flagdecay       ! flag for output of decay of each population bin
!   flagddx         ! flag for output of double - differential cross sections
!   flagpop         ! flag for output of population
!   flagspec        ! flag for output of spectra
! Variables for compound reactions
!   adjustTJ        ! logical for energy-dependent TJ adjustment
!   TJadjust        ! adjustable factor for TJ (default 1.)
!   flagcomp        ! flag for compound angular distribution calculation
!   skipCN          ! flag to skip compound nucleus in evaporation chain
! Variables for preequilibrium
!   flag2comp       ! flag for two - component pre - equilibrium model
! Variables for fission
!   flagfisfeed     ! flag for output of fission per excitation bin
!   flagfisout      ! flag for output of fission information
!   flagfission     ! flag for fission
! Variables for discrete levels
!   flaglevels      ! flag for output of discrete level information
! Variables for level density
!   filedensity     ! flag for level densities on separate files
!   flagdensity     ! flag for output of level densities
! Variables for OMP
!   flagompall      ! flag for new optical model calculation for all residual
!   flagomponly     ! flag to execute ONLY an optical model calculation
! Variables for gamma rays
!   fisominit       ! correction factor for isospin forbidden transitions for multiple emission
! Variables for gamma rays
!   fisom           ! correction factor for isospin forbidden transitions for multiple emission
! Variables for energy grid
!   anglecont       ! angle in degrees for continuum
!   deltaE          ! energy bin around outgoing energies
!   ebegin          ! first energy point of energy grid
!   egrid           ! outgoing energy grid
!   Einc            ! incident energy in MeV
! Variables for energies
!   eend            ! last energy point of energy grid
!   eendhigh        ! last energy point for energy grid for any particle
!   mulpreZN        ! logical for multiple pre - equilibrium per nucleus
! Variables for excitation energy grid
!   deltaEx         ! excitation energy bin for population arrays
!   Ex              ! excitation energy
!   Exmax           ! maximum excitation energy for residual nucleus
!   fisfeedJP       ! fission contribution from excitation energy bin per J, P
!   maxex           ! maximum excitation energy bin for residual nucleus
!   maxJ            ! maximal J - value
!   nexmax          ! maximum excitation energy bin for residual nucleus
! Variables for multiple emission
!   Dmulti          ! depletion factor for multiple preequilibrium
!   Eaveragemul     ! average outgoing energy
!   Fcomp           ! compound population fraction per nucleus
!   Fdir            ! direct population fraction per nucleus
!   feedexcl        ! feeding terms from compound excitation ene
!   fisfeedex       ! fission contribution from excitation energy bin
!   Fpreeq          ! preequilibrium population fraction per nucleus
!   mcontrib        ! contribution to emission spectrum
!   mpecontrib      ! contribution to multiple pre - equilibrium emission spectr
!   popexcl         ! population cross section of bin just before decay
!   xsbinspec       ! emission spectrum from compound nucleus per bin
!   xsfeed          ! cross section from compound to residual nucleus
!   xsmpe           ! multiple - preequilibrium cross section per energy bin
!   xsmpeemis       ! multiple - preequilibrium emission spectrum from compound n
!   xsmpetot        ! total multiple - preequilibrium cross section
!   xsmpreeq        ! multiple pre - equilibrium emission spectrum
!   xsmpreeqad      ! multiple preequilibrium angular distribution
!   xsngn           ! total (projectile, gamma - ejectile) cross section
!   xsngnspec       ! total (projectile, gamma - ejectile) spectrum
!   xspartial       ! emitted cross section flux per energy bin
!   xspopcomp       ! compound population cross section per nucleus
!   xspopnuc0       ! population cross section per nucleus
!   xspoppreeq      ! preequilibrium population cross section per nucleus
! Variables for binary reactions
!   feedbinary      ! feeding from first compound nucleus
!   xspopdir        ! direct population cross section per nucleus
! Variables for binary emission spectra
!   xscomp          ! compound elastic cross section
!   xscompad        ! compound emission angular distribution
!   xsemis          ! cross section for emission from compound nucleus
! Variables for compound nucleus from target
!   dExinc          ! excitation energy bin for mother nucleus
!   Exinc           ! excitation energy of entrance bin
!   Fnorm           ! multiplication factor
! Variables for incident channel
!   partdecay       ! total decay per particle
!   popdecay        ! decay from population
!   preeqpopex      ! pre - equilibrium population
!   xsbinary        ! cross section from initial compound to residual nucleus
!   xsngnsum        ! sum over total (projectile, gamma - ejectile) cross section
!   xspop           ! population cross section
!   xspopex         ! population cross section summed over spin and parity
!   xspopexP        ! population cross section per parity
!   xspopnuc        ! population cross section per nucleus
!   xspopnucP       ! population cross section per nucleus per parity
!   xsreacinc       ! reaction cross section for incident channel
! Variables for nuclides
!   AA              ! mass number of residual nucleus
!   Nindex          ! neutron number index for residual nucleus
!   NN              ! neutron number of residual nucleus
!   parinclude      ! logical to include outgoing particle
!   parskip         ! logical to skip outgoing particle
!   primary         ! flag to designate primary (binary) reaction
!   strucexist      ! flag to state whether structure info for this nucleus exists
!   strucwrite      ! flag for output of nuclear structure info
!   Zindex          ! charge number index for residual nucleus
!   ZZ              ! charge number of residual nucleus
! Constants
!   deg2rad         ! conversion factor for degrees to radians
!   fourpi          ! 4. * pi
!   nuc             ! symbol of nucleus
!   parname         ! name of particle
! Variables for levels
!   tau             ! lifetime of state in seconds
! Variables for fission parameters
!   nfisbar         ! number of fission barrier parameters
! Variables for level density
!   Nlast           ! last discrete level
! Variables for masses
!   S               ! separation energy
! Variables for preequilibrium
!   xspopph         ! population cross section p
!   xspopph2        ! population cross section p
!
! *** Declaration of local data
!
  implicit none
  character(len=2)  :: parstring !  
  character(len=3)  :: massstring !  
  character(len=6)  :: finalnuclide ! 
  character(len=18) :: reaction   ! reaction
  character(len=80)  :: fisfile               ! fission file
  character(len=80)  :: popfile               ! population file
  character(len=13)  :: rpfile                ! file with residual production cross sections
  character(len=12)  :: Estr
  character(len=15) :: col(2*numJ+6)    ! header
  character(len=15) :: un(2*numJ+6)    ! units
  character(len=80) :: quantity   ! quantity
  character(len=60)  :: form2                 ! format
  character(len=132) :: key                   ! keyword
  character(len=132) :: topline    ! topline
  integer            :: A                     ! mass number of target nucleus
  integer            :: Ares                  ! mass number of residual nucleus
  integer            :: h                     ! help variable
  integer            :: iang                  ! running variable for angle
  integer            :: idensfis              ! identifier to activate possible fission level densities
  integer            :: J                     ! spin of level
  integer            :: J2                    ! 2 * J
  integer            :: Jfis                  ! spin of fissioning system
  integer            :: Jres                  ! spin of residual nucleus
  integer            :: N                     ! neutron number of residual nucleus
  integer            :: Ncomp                 ! neutron number index for compound nucleus
  integer            :: nen                   ! energy counter
  integer            :: nex                   ! excitation energy bin of compound nucleus
  integer            :: nexout                ! energy index for outgoing energy
  integer            :: Nix                   ! neutron number index for residual nucleus
  integer            :: Ncol
  integer            :: NL                    ! last discrete level
  integer            :: NT                    ! Ntop
  integer            :: Nres                  ! neutron number of residual nucleus
  integer            :: odd                   ! odd (1) or even (0) nucleus
  integer            :: oddres                ! odd (1) or even (0) residual nucleus
  integer            :: p                     ! particle number
  integer            :: Pres                  ! parity of residual nucleus
  integer            :: parity                ! parity
  integer            :: type                  ! particle type
  integer            :: Z                     ! charge number of target nucleus
  integer            :: Zcomp                 ! proton number index for compound nucleus
  integer            :: Zix                   ! charge number index for residual nucleus
  integer            :: Zres                  ! charge number of residual nucleus
  integer            :: indent
  integer            :: id2
  integer            :: id4
  integer :: ppi
  integer :: pnu
  integer :: Jmaxsave
  real(sgl)          :: ang                   ! angle
  real(sgl)          :: dEx                   ! excitation energy bin for population arrays
  real(sgl)          :: Eaveragesum           ! help variable
  real(sgl)          :: emissum(0:numpar)     ! integrated binary emission spectrum
  real(sgl)          :: Eout                  ! outgoing energy
  real(sgl)          :: Exm                   ! maximal attainable energy
  real(sgl)          :: Exmin                 ! help variable
  real(sgl)          :: factor                ! help variable
  real(sgl)          :: kalbach               ! Kalbach function
  real(sgl)          :: Smax                  ! separation energy
  real(sgl)          :: Smin                  ! minimal separation energy
  real(sgl)          :: sumxs                 ! sum over emission channels
  real(sgl)          :: xsdif                 ! difference between in-flux and out-flux per bin
  real(sgl)          :: xsmax                 ! maximum cross sections
  real(sgl)          :: rJ                    ! help variable
  real(sgl)          :: xspopsave(0:numex)    ! help variable for diagnosis
  real(sgl)          :: xspopE
  real(dbl)          :: xsp                   ! help variable
  real(sgl)          :: popmax
  real(sgl)          :: popabs
  real(sgl)          :: budget
  real(sgl)          :: cut
  real(sgl)          :: cutnuc
  real(sgl)          :: losttry
  real(sgl)          :: cutgoodE
  real(sgl)          :: budgetE               ! population budget for skipped energy bins
  real(sgl)          :: lostE                 ! population of skipped energy bins
  real(sgl)          :: popnuc                ! population of nucleus before decay
  real(sgl)          :: cutgoodJP
  real(sgl)          :: xspopnorm
!
! ******************** Loop over nuclei ********************************
!
! Loop over all residual nuclei, starting with the initial compound nucleus (Zcomp=0, Ncomp=0),
! and then according to decreasing Z and N.
!
! excitation : subroutine for excitation energy population
!
  if (flagomponly) return
  if (flaginitpop) then
    call excitation
    xspopnorm = xsinitpop
  else
    xspopnorm = xsreacinc
  endif
  indent = 0
  id2 = indent + 2
  id4 = indent + 4
  primary = .false.
! Retain the absolute population limits used by the reference calculation.
! Relative budgets below are calibrated for samples/a-Ho165-omp1.
  popabs = poprelnuc * xspopnorm
  if (xspopnorm > 0.) then
    cutnuc = popabs
  else
    cutnuc = 0.
  endif
  if (flagpop) write(*, '(/" ########## MULTIPLE EMISSION ##########")')
  do Zcomp = 0, maxZ
    do Ncomp = 0, maxN
!
! Continue for this compound nucleus only when it contains sufficient reaction flux.
! If so, determine the nuclear structure for the residual nuclei.
! Initialize emission spectrum for this compound nucleus.
! Determine excitation energy grid for residual nuclei.
!
! structure : subroutine for nuclear structure parameters
! exgrid    : subroutine to set excitation energy grid
!
      col = ''
      un = ''
      if (skipCN(Zcomp, Ncomp) == 1) cycle
      if (xspopnuc(Zcomp, Ncomp) < cutnuc) then
        nucpruned(Zcomp,Ncomp) = .true.
        xspopnuc(Zcomp, Ncomp) = 0.
        goto 500
      endif
      Z = ZZ(Zcomp, Ncomp, 0)
      N = NN(Zcomp, Ncomp, 0)
      A = AA(Zcomp, Ncomp, 0)
      if (flagrpevap .and. (Zcomp >= maxZrp .or. Ncomp >= maxNrp)) then
        xspopnuc0(Z, A) = xspopnuc(Zcomp, Ncomp)
        rpfile = 'rp000000.ex'
        write(rpfile(3:5), '(i3.3)') Z
        write(rpfile(6:8), '(i3.3)') A
        Jmaxsave = maxval(maxJ(0:maxex(Zcomp,Ncomp), Ncomp, Zcomp))
        Jmaxsave = min(Jmaxsave,numJ)
        open (unit = 2, file = rpfile, status = 'replace')
        write(2, * ) maxex(Zcomp, Ncomp) + 1, Jmaxsave + 1, 2, " xs= ", xspopnuc(Zcomp, Ncomp)
        do nex = 0, maxex(Zcomp, Ncomp)
          do parity = - 1, 1, 2
            write(2, '(f10.5, 41es12.5)') Ex(nex, Ncomp, Zcomp), (pop(Zcomp,Ncomp)%xspop(J, parity, nex), J = 0, Jmaxsave)
          enddo
        enddo
        close(unit=2)
        cycle
      endif
      do type = 0, 6
        if (flagspec) then
          do nen = 0, numen
            xsemis(type, nen) = 0.
            xsmpeemis(type, nen) = 0.
            do nex = 0, nexalloc + 1
              xsbinspec(type, nex, nen) = 0.
            enddo
          enddo
        endif
        do nex = 0, nexalloc + 1
          xspartial(type, nex) = 0.
          xsmpe(type, nex) = 0.
          do nexout = 0, nexalloc + 1
            mcontrib(type, nex, nexout) = 0.
            mpecontrib(type, nex, nexout) = 0.
          enddo
        enddo
        xsmpetot(type) = 0.
        if (parskip(type)) cycle
        Zix = Zindex(Zcomp, Ncomp, type)
        Nix = Nindex(Zcomp, Ncomp, type)
        if ( .not. strucexist(Zix, Nix)) then
          call structure(Zix, Nix)
          strucexist(Zix, Nix) = .true.
        endif
      enddo
      do nex = 0, nexalloc
        xspopsave(nex) = 0.
        Dmulti(nex) = 0.
      enddo
      call exgrid(Zcomp, Ncomp)
!
! If a new set of transmission coefficients for each residual nuclide is requested, we calculate inverse cross sections and
! transmission coefficients for this compound nucleus here.
!
! basicxs   : subroutine for basic cross sections and transmission coefficients
!
      if (flagompall) call basicxs(Zcomp, Ncomp)
!
! Write population of compound nucleus before its decay
!
! levelsout    : subroutine for output of discrete levels
! densityout   : subroutine for output of level density parameters
! fissionparout: subroutine for output for fission parameters
!
      dExinc = deltaEx(maxex(Zcomp, Ncomp), Ncomp, Zcomp)
      odd = mod(A, 2)
      if (flagpop) then
        if ( .not. strucwrite(Zcomp, Ncomp)) then
          if (flaglevels) call levelsout(Zcomp, Ncomp)
          if (flagdensity .or. filedensity) call densityout(Zcomp, Ncomp)
          if (flagfisout) call fissionparout(Zcomp, Ncomp)
          strucwrite(Zcomp, Ncomp) = .true.
        endif
        if (flagblock) then
          popfile = 'population.out'
          if (nin == Ninclow + 1 .and. Zcomp == 0 .and. Ncomp == 0) then
            open (unit = 1, file = popfile, status = 'unknown')
          else
            open (unit = 1, file = popfile, status = 'unknown', position = 'append')
          endif
        else
          if (flagblockZA) then
            popfile = 'populationE0000.000.out'
            write(popfile(12:19), '(f8.3)') Einc
            write(popfile(12:15), '(i4.4)') int(Einc)
            if (Zcomp == 0 .and. Ncomp == 0) then
              open (unit = 1, file = popfile, status = 'unknown')
            else
              open (unit = 1, file = popfile, status = 'unknown', position = 'append')
            endif
          else
            popfile = 'population000000E0000.000.out'
            write(popfile(11:13), '(i3.3)') Z
            write(popfile(14:16), '(i3.3)') A
            write(popfile(18:25), '(f8.3)') Einc
            write(popfile(18:21), '(i4.4)') int(Einc)
            open (unit = 1, file = popfile, status = 'replace')
          endif
        endif
        massstring='   '
        write(massstring,'(i3)') A
        finalnuclide=trim(nuc(Z))//adjustl(massstring)
        reaction='('//parsym(k0)//',x)'
        quantity='population'
        Estr=''
        write(Estr,'(es12.6)') Einc
        do parity = - 1, 1, 2
          if (parity == -1) then
            topline=trim(targetnuclide)//trim(reaction)//' '//trim(quantity)//' of '//trim(finalnuclide)//' at '//Estr//' MeV'
            call write_header(indent,topline,source,user,date,oformat)
            call write_target(indent)
            call write_reaction(indent,reaction,0.D0,0.D0,0,0)
            call write_residual(id2,Z,A,finalnuclide)
            call write_char(id2,'parameters','')
            call write_real(id4,'E-incident [MeV]',Einc)
            call write_double(id4,'total population [mb]',xspopnuc(Zcomp, Ncomp))
            call write_real(id4,'maximum excitation energy [MeV]',Exmax(Zcomp, Ncomp))
            NL = Nlast(Zcomp, Ncomp, 0)
            NT = Ntop(Zcomp, Ncomp, 0)
            call write_integer(id4,'number of discrete levels (NL)',NL)
            call write_integer(id4,'highest discrete level for level density matching (Ntop)',NT)
            call write_real(id4,'normalization factor for levels between Ntop and NL',discfactor(Zcomp, Ncomp))
            if (maxex(Zcomp, Ncomp) > NL) then
              call write_integer(id4,'number of continuum bins',maxex(Zcomp, Ncomp) - NL)
              call write_real(id4,'continuum bin size [MeV]',dExinc)
            endif
          endif
          col(1)='level/bin'
          col(2)='Ex'
          col(3)='Population'
          if (parity == -1) then
            col(4)='Population P=-1'
          else
            col(4)='Population P=+1'
          endif
          do J = 0, numJ
            if (parity == -1) then
              col(J+5)='JP=    -'
            else
              col(J+5)='JP=    +'
            endif
            write(col(J+5)(4:7),'(f4.1)') J+0.5*odd
          enddo
          un='mb'
          un(1)=''
          un(2)='MeV'
          Ncol=numJ+5
          call write_quantity(id2,quantity)
          call write_integer(id4,'parity',parity)
          call write_double(id4,'population [mb]',xspopnucP(parity, Ncomp, Zcomp))
          call write_datablock(id2,Ncol,maxex(Zcomp, Ncomp)+1,col,un)
          do nex = 0, maxex(Zcomp, Ncomp)
            write(1, '(i6, 9x, 44es15.6)') nex, Ex(nex, Ncomp, Zcomp), pop(Zcomp,Ncomp)%xspopex(nex), &
 &            pop(Zcomp,Ncomp)%xspopexP(nex, parity), (pop(Zcomp,Ncomp)%xspop(J, parity, nex), J = 0, numJ)
          enddo
        enddo
        write(*, '(/" Population of Z=", i3, " N=", i3, " (", i3, a2, ") before decay:", es12.5)') Z, N, A, nuc(Z), &
 &        xspopnuc(Zcomp, Ncomp)
      endif
!
! Optional adjustment factors
!
      call isotrans(Z, N)
      do type = -1, 6
        if (adjustTJ(Zcomp, Ncomp, type)) then
          key = 'tjadjust'
          call adjust(Einc, key, Zcomp, Ncomp, type, 0, factor)
        else
          factor = 1.
        endif
        Fnorm(type) = factor * TJadjust(Zcomp, Ncomp, type) / fisom(type)
      enddo
      if (flagpop) then
        quantity='Isospin factors to reduce emission'
        un = ''
        col(1)='particle'
        col(2)='isospin factor'
        Ncol = 2
        call write_quantity(id2,quantity)
        call write_datablock(id2,Ncol,7,col,un)
        do type = 0, 6
          write(1, '(3x, a8, 4x, es15.6)') parname(type), fisom(type)
        enddo
      endif
      do type = -1, 6
        fisom(type) = fisominit(type)
      enddo
!
! Loop: De-excitation of nucleus, starting at the highest excitation energy bin.
!
! Continue for this (Zcomp,Ncomp,nex) only when there is sufficient reaction flux in the excitation energy bin.
! The fission transmission coefficients and level densities only need to be calculated once, at the highest excitation energy.
!
      idensfis = 1
      if (flagpop) then
        quantity='population per bin before decay'
        col(2)='Parity'
        un(2)=''
        col(3)='Ex'
        un(3)='MeV'
        col(4)='Tot. population'
        col(5)='Population'
        Ncol=numJ+6
        do J = 0, numJ
          col(J+6)='JP=     '
          write(col(J+6)(4:7),'(f4.1)') J+0.5*odd
        enddo
        call write_quantity(id2,quantity)
        call write_datablock(id2,Ncol,2*(maxex(Zcomp, Ncomp)+1),col,un)
      endif
      Smin = S(Zcomp, Ncomp, 1)
!
! Continue for a (Zcomp,Ncomp,nex) only when there is sufficient reaction flux in the excitation energy bin.
!
      popnuc = xspopnuc(Zcomp,Ncomp)
      budgetE = max(popabs, poprelE * popnuc)
      popmax = 0.
      do nex = 1, maxex(Zcomp, Ncomp)
        popmax = max(popmax, pop(Zcomp,Ncomp)%xspopex(nex))
      enddo
      cut = popmax * 1.e-12
      if (poprelE > 0. .and. popmax > 0.) then
        cutgoodE = cut
      else
        cutgoodE = 0.
      endif
      do
        losttry = 0.
        do nex = 1, maxex(Zcomp, Ncomp)
          if (pop(Zcomp,Ncomp)%xspopex(nex) < cut) losttry = losttry + pop(Zcomp,Ncomp)%xspopex(nex)
        enddo
        if (losttry > budgetE) exit
        if (cut <= 0. .or. cut >= popmax) exit
        cutgoodE = cut
        cut = 2. * cut
      enddo
      lostE = 0.
      do nex = maxex(Zcomp, Ncomp), 1, - 1
        dExinc = deltaEx(nex, Ncomp, Zcomp)
        xspopE = pop(Zcomp,Ncomp)%xspopex(nex)
        if (flagpop) then
          xspopsave(nex) = xspopE
          do parity = - 1, 1, 2
            write(1, '(2(i6, 9x), 46es15.6)') nex, parity, Ex(nex, Ncomp, Zcomp), xspopE, &
 &            pop(Zcomp,Ncomp)%xspopexP(nex, parity), (pop(Zcomp,Ncomp)%xspop(J, parity, nex), J = 0, numJ)
          enddo
        endif
!
! For exclusive channel cross section calculations, some variables need to be stored in extra arrays.
!
        if (flagchannels) popexcl(Zcomp, Ncomp, nex) = xspopE
!
! Discrete levels decay by gamma cascade. Isomers are excluded from gamma cascade.
! Note that we assume that discrete levels cannot particle decay.
! This needs to be added (for light nuclei) in a future version.
!
! cascade: subroutine for gamma-ray cascade
!
        Exinc = Ex(nex, Ncomp, Zcomp)
        if (nex <= Nlast(Zcomp, Ncomp, 0) .and. Exinc <= Smin) then
          if (tau(Zcomp, Ncomp, nex) == 0.) call cascade(Zcomp, Ncomp, nex)
          cycle
        endif
!
! The cut is based on the population before decay, but bins are also fed by the decay of higher bins.
! A bin is only skipped as long as the total skipped population stays within the budget.
! Bins below the neutron separation energy decay (practically) only by gamma emission to this nucleus, as is also
! assumed for the discrete levels above. Skipping them would remove their population from the residual production,
! so they are always decayed.
! The continuum of the initial compound nucleus only holds the gamma decay of the entrance channel. Its population is
! small compared with the absolute limit popabs, while the capture cross section is a small part of it, so this nucleus
! is never cut.
!
        if (xspopE < cutgoodE .and. lostE + xspopE <= budgetE .and. Exinc + 0.5 * dExinc > Smin .and. &
          (Zcomp > 0 .or. Ncomp > 0)) then
          lostE = lostE + xspopE
          cycle
        endif
!
! For each mother excitation energy bin, determine the highest possible excitation energy bin nexmax for the residual nuclei.
! As reference, we take the top of the mother bin.
! The maximal residual excitation energy Exm is obtained by subtracting the separation energy from this.
! The bin in which this Exm falls is denoted by nexmax.
!
Loop1:  do type = 1, 6
          if (parskip(type)) cycle
          Exm = Exinc + 0.5 * dExinc - S(Zcomp, Ncomp, type)
          if (type > 1) Exm = Exm - egrid(ebegin(type))
          Zix = Zindex(Zcomp, Ncomp, type)
          Nix = Nindex(Zcomp, Ncomp, type)
          do nexout = maxex(Zix, Nix), 0, - 1
            dEx = deltaEx(nexout, Nix, Zix)
            Exmin = Ex(nexout, Nix, Zix) - 0.5 * dEx
            if (Exmin < Exm) then
              nexmax(type) = nexout
              cycle Loop1
            endif
          enddo
          nexmax(type) = - 1
        enddo Loop1
        nexmax(0) = nex - 1
!
! Prepare transmission coefficients and level densities.
! This can be done outside the loops over spin and parity.
!
! densprepare: subroutine to prepare energy grid and level density information for compound nucleus
!
        call densprepare(Zcomp, Ncomp, idensfis)
        idensfis = 0
!
! Deplete excitation energy bin by multiple pre-equilibrium.
!
! multipreeq2: subroutine for two-component multiple preequilibrium
! multipreeq : subroutine for multiple preequilibrium
!
        if (mulpreZN(Zcomp, Ncomp)) then
          if (flag2comp) then
            call multipreeq2(Zcomp, Ncomp, nex)
          else
            call multipreeq(Zcomp, Ncomp, nex)
          endif
        endif
!
! Compound nucleus decay of mother excitation energy/spin/parity bin.
!
        if (flagcomp) then
!
! Continue for a (Zcomp,Ncomp,nex,J,P) only when there is sufficient reaction flux in the excitation energy bin.
! The absolute limit popabs applies to the nucleus as a whole. It is shared over the bins according to their population,
! so that the population skipped in all bins together stays within popabs plus the relative limit.
!
          budget = poprelJP * xspopE
          if (popnuc > 0.) budget = max(budget, popabs * xspopE / popnuc)
          popmax = 0.
          do parity = -1,1,2
            do J = 0,maxJ(nex, Ncomp, Zcomp)
              popmax = max(popmax, pop(Zcomp,Ncomp)%xspop(J, parity, nex))
            enddo
          enddo
          cut = popmax * 1.e-12
          if (poprelJP > 0. .and. popmax > 0.) then
            cutgoodJP = cut
          else
            cutgoodJP = 0.
          endif
!
! Spin-parity bins of a bin below the neutron separation energy, or of the initial compound nucleus, are always decayed
! (see above).
!
          if (Exinc + 0.5 * dExinc <= Smin .or. (Zcomp == 0 .and. Ncomp == 0)) then
            cutgoodJP = 0.
            cut = 0.
          endif
          do
            losttry = 0.
            do parity = -1,1,2
              do J = 0,maxJ(nex, Ncomp, Zcomp)
                if (pop(Zcomp,Ncomp)%xspop(J, parity, nex) < cut) losttry = losttry + pop(Zcomp,Ncomp)%xspop(J, parity, nex)
              enddo
            enddo
            if (losttry > budget) exit
            if (cut <= 0. .or. cut >= popmax) exit
            cutgoodJP = cut
            cut = 2. * cut
          enddo
          do parity = - 1, 1, 2
            do J = 0, maxJ(nex, Ncomp, Zcomp)
!
! The correct value for J is determined.
!
! tfission   : subroutine for fission transmission coefficients
! compound   : subroutine for Hauser-Feshbach model for multiple emission
! tfissionout: subroutine for output of fission transmission coefficients
!
              if (pop(Zcomp,Ncomp)%xspop(J, parity, nex) < cutgoodJP) cycle
              if (flagpop) popdecay = 0.
              partdecay = 0.
              partdecaytot = 0.
              xsp = pop(Zcomp,Ncomp)%xspop(J, parity, nex)
              J2 = 2 * J + odd
              if (flagfission .and. nfisbar(Zcomp, Ncomp) /= 0) call tfission(Zcomp, Ncomp, nex, J2, parity)
              call compound(Zcomp, Ncomp, nex, J2, parity)
              if (flagpop) then
                rJ=0.5*J2
                quantity='particle decay from this bin'
                call write_char(id2,'parameters','')
                call write_integer(id4,'bin',nex)
                call write_real(id4,'excitation energy [MeV]',Exinc)
                call write_real(id4,'bin width [MeV]',dExinc)
                call write_real(id4,'spin',rJ)
                call write_integer(id4,'parity',parity)
                call write_double(id4,'population [mb]',xsp)
                col(1)='Particle'
                un(1)=''
                col(2)='Decay'
                un(2)='mb'
                Ncol=2
                call write_quantity(id2,quantity)
                call write_datablock(id2,Ncol,7,col,un)
                do type = 0, 6
                  write(1,'(a8,7x,es15.6)') parname(type),partdecaytot(type)
                enddo
                if (flagdecay) then
                  col(1)='bin'
                  un(1)=''
                  col(2)='Ex'
                  un(2)='MeV'
                  do Jres = 0, numJ
                    col(Jres+3)='JP=     '
                    write(col(Jres+3)(4:7),'(f4.1)') Jres+0.5*odd
                  enddo
                  Ncol=numJ+3
                  do type = 0, 6
                    if (parskip(type)) cycle
                    parstring='  '
                    do Pres = - 1, 1, 2
                      call write_char(id2,'parameters','')
                      call write_real(id4,'spin',rJ)
                      call write_integer(id4,'parity',parity)
                      call write_double(id4,'population [mb]',xsp)
                      call write_double(id4,trim(parname(type))//' decay [mb]',partdecaytot(type))
                      write(parstring,'(i2)') Pres
                      call write_double(id4,trim(parname(type))//' decay to P='//parstring//' [mb]',partdecay(Pres, type))
                      quantity=trim(parname(type))//" decay from J,P bin to residual J',P' bin"
                      Zix = Zindex(Zcomp, Ncomp, type)
                      Nix = Nindex(Zcomp, Ncomp, type)
                      Zres = ZZ(Zcomp, Ncomp, type)
                      Nres = NN(Zcomp, Ncomp, type)
                      Ares = AA(Zcomp, Ncomp, type)
                      oddres = mod(Ares, 2)
                      call write_quantity(id2,quantity)
                      call write_datablock(id2,Ncol,nexmax(type)+1,col,un)
                      do nexout = 0, nexmax(type)
                        write(1, '(i6, 9x, 42es15.6)') nexout, Ex(nexout, Nix, Zix), &
 &                        (popdecay(Jres, Pres, nexout, type), Jres = 0, numJ)
                      enddo
                    enddo
                  enddo
                endif
              endif
            enddo
          enddo
          if (flagfisout) call tfissionout(Zcomp, Ncomp, nex)
        endif
      enddo
!
! Make new population cross section per nucleus
!
      if (egaf_applied .and. egafmodel >= 2 .and. k0 == 1 .and. Zcomp == 0 .and. Ncomp == 0) &
 &      call egaf_continuum_report(Zcomp, Ncomp)
      xspopnuc(Zcomp, Ncomp) = pop(Zcomp,Ncomp)%xspopex(0)
      do nex = 1, min(Nlast(Zcomp, Ncomp, 0), ubound(pop(Zcomp,Ncomp)%xspopex, 1))
        if (tau(Zcomp, Ncomp, nex) /= 0.) xspopnuc(Zcomp, Ncomp) = xspopnuc(Zcomp, Ncomp) + pop(Zcomp,Ncomp)%xspopex(nex)
      enddo
      if (egaf_applied .and. k0 == 1 .and. Zcomp == 0 .and. Ncomp == 0) call egaf_check_capture(Zcomp, Ncomp)
      if (flagcompo) then
        xsmax = 0.
        Smax = 0.
        do type = 1, 6
          if (xsfeed(Zcomp, Ncomp, type) > xsmax) then
            xsmax = xsfeed(Zcomp, Ncomp, type)
            Smax = S(Zcomp, Ncomp, type)
          endif
        enddo
        if (Zcomp <= numZph .and. Ncomp <= numNph) then
          do nex = 0, maxex(Zcomp, Ncomp)
            if (Ex(nex, Ncomp, Zcomp) > Smax) exit
            xspoppreeq(Zcomp, Ncomp) = xspoppreeq(Zcomp, Ncomp) + pop(Zcomp,Ncomp)%preeqpopex(nex)
          enddo
        endif
        xspoppreeq(Zcomp, Ncomp) = min(dble(xspoppreeq(Zcomp, Ncomp)), xspopnuc(Zcomp, Ncomp) - dble(xspopdir(Zcomp, Ncomp)))
        xspopcomp(Zcomp, Ncomp) = max(xspopnuc(Zcomp, Ncomp) - dble(xspoppreeq(Zcomp, Ncomp) - xspopdir(Zcomp, Ncomp)), 0.d0)
        if (xspopnuc(Zcomp, Ncomp) > 0.) then
          Fdir(Zcomp, Ncomp) = xspopdir(Zcomp, Ncomp) / xspopnuc(Zcomp, Ncomp)
          Fpreeq(Zcomp, Ncomp) = xspoppreeq(Zcomp, Ncomp) / xspopnuc(Zcomp, Ncomp)
          Fcomp(Zcomp, Ncomp) = xspopcomp(Zcomp, Ncomp) / xspopnuc(Zcomp, Ncomp)
        endif
      endif
!
! For exclusive channel calculation: Determine feeding terms.
!
      if (flagchannels .and. Zcomp <= numZchan .and. Ncomp <= numNchan) then
        do nex = maxex(Zcomp, Ncomp), 1, - 1
          do type = 0, 6
            if (parskip(type)) cycle
            if (Zcomp == 0 .and. Ncomp == 0 .and. type > 0 .and. .not. flaginitpop) cycle
            Zix = Zindex(Zcomp, Ncomp, type)
            Nix = Nindex(Zcomp, Ncomp, type)
            do nexout = 0, maxex(Zix, Nix)
              feedexcl(Zcomp, Ncomp, type, nex, nexout) = mcontrib(type, nex, nexout)
            enddo
          enddo
        enddo
      endif
      if (Zcomp == 0 .and. Ncomp == 0 .and. flagfission) fisfeedex(0, 0, maxex(0, 0) + 1) = xsbinary( - 1)
!
! Increase emission spectra after decay of mother excitation energy bin.
!
! compemission: subroutine compound emission spectra for continuum
! kalbach     : Kalbach function
!
      if (flagspec) then
        call compemission(Zcomp, Ncomp)
        do type = 0, 6
          if (parskip(type)) cycle
          emissum(type) = 0.
          Eaveragemul(Zcomp, Ncomp, type) = 0.
          Eaveragesum = 0.
          do nen = ebegin(type), eend(type)
            xscomp(type, nen) = xscomp(type, nen) + xsemis(type, nen)
            xsmpreeq(type, nen) = xsmpreeq(type, nen) + xsmpeemis(type, nen)
            if (flagddx .or. flagrecoil) then
              Eout = egrid(nen)
              do iang = 0, nanglecont
                ang = anglecont(iang) * deg2rad
                xscompad(type, nen, iang) = xscompad(type, nen, iang) + xsemis(type, nen) / fourpi
                xsmpreeqad(type, nen, iang) = xsmpreeqad(type, nen, iang) + &
                  xsmpeemis(type, nen) * kalbach(type, Einc, Eout, ang)
              enddo
            endif
            emissum(type) = emissum(type) + (xsemis(type, nen) + xsmpeemis(type, nen)) * deltaE(nen)
            Eaveragesum = Eaveragesum + egrid(nen) * (xsemis(type, nen) + xsmpeemis(type, nen)) * deltaE(nen)
          enddo
          if (emissum(type) > 0.) Eaveragemul(Zcomp, Ncomp, type) = Eaveragesum / emissum(type)
!
! For ENDF-6 files, exclusive (n,gn), (n,gp) ... (n,ga) spectra are required. This is stored here.
!
          if (flagendf .and. parinclude(0) .and. Zcomp == 0 .and. Ncomp == 0) then
              do nen = ebegin(0), eendhigh
                xsngnspec(type, nen) = xsemis(type, nen) + xsmpeemis(type, nen)
              enddo
          endif
        enddo
!
! Output of emission spectrum per bin
!
        if (flagbinspec) then
          do nex = maxex(Zcomp, Ncomp), 1, - 1
            write(*, '(/" Emission spectra from Z=", i3, " N=", i3, " (", i3, a2, "), Ex=", f12.5, " MeV"/)') &
 &            Z, N, A, nuc(Z), Ex(nex, Ncomp, Zcomp)
            write(*, '("  Energy ", 7(2x, a8, 2x)/)') (parname(type), type = 0, 6)
            do nen = ebegin(0), eendhigh
              write(*, '(1x, f8.3, 7es12.5)') egrid(nen), (xsbinspec(type, nex, nen), type = 0, 6)
            enddo
          enddo
        endif
      endif
!
! **** Write partial emission channels and production cross sections ***
!
! Particles
!
      Z = ZZ(Zcomp, Ncomp, 0)
      N = NN(Zcomp, Ncomp, 0)
      A = AA(Zcomp, Ncomp, 0)
      if (flagpop) then
        quantity='particle decay per excitation energy bin'
        do type = 0, 6
          col(type+3)=parname(type)
        enddo
        col(10)='Total'
        col(11)='In - out'
        Ncol=11
        call write_quantity(id2,quantity)
        call write_datablock(id2,Ncol,maxex(Zcomp, Ncomp)+1,col,un)
        do nex = 0, maxex(Zcomp, Ncomp)
          sumxs = 0.
          do type = 0, 6
            sumxs = sumxs + xspartial(type, nex)
          enddo
          xsdif = xspopsave(nex) - sumxs
          write(1, '(i6, 9x, 10es15.6)') nex, Ex(nex, Ncomp, Zcomp), (xspartial(type, nex), type = 0, 6), sumxs, xsdif
        enddo
!
! Fission
!
        if (flagfission) then
          write(*, '(/" Fission contribution from Z=", i3, " N=", i3, " (", i3, a2, "):"/)') Z, N, A, nuc(Z)
          write(*, '("   Ex    Popul. "/)')
          do nex = 0, maxex(Zcomp, Ncomp)
            write(*, '(1x, f8.3, es12.5)') Ex(nex, Ncomp, Zcomp), fisfeedex(Zcomp, Ncomp, nex)
          enddo
        endif
!
! Multiple pre-equilibrium emission
!
        if (mulpreZN(Zcomp, Ncomp)) then
          write(*, '(/" Multiple preequilibrium emission from ", "Z=", i3, " N=", i3, " (", i3, a2, "):"/)') Z, N, A, nuc(Z)
          write(*, '(61x, "Feeding terms from previous ", "particle-hole configuration"/)')
          if ( .not. flag2comp) then
            write(*,'(" bin    Ex  Mpe ratio  neutron   proton")')
            write(*,'("                      emission  emission")')
            do nex = Nlast(Zcomp,Ncomp,0) + 1, maxex(Zcomp,Ncomp)
              write(*,'(1x,i3,f8.3,f8.5,2es10.3)') nex, Ex(nex, Ncomp, Zcomp), Dmulti(nex), xsmpe(1,nex), xsmpe(2,nex)
              write(*,'("     xspopph (p):")')
              write(*,'("       ",7es10.3)') (xspopph(Zcomp,Ncomp,nex,p), p=0,min(4,maxpar))
              Dmulti(nex) = 0.
            enddo
          else
            write(*,'(" bin    Ex  Mpe ratio  neutron   proton")')
            write(*,'("                      emission  emission")')
            do nex = Nlast(Zcomp,Ncomp,0) + 1, maxex(Zcomp,Ncomp)
              write(*,'(1x,i3,f8.3,f8.5,2es10.3)') nex, Ex(nex, Ncomp, Zcomp), Dmulti(nex), xsmpe(1,nex), xsmpe(2,nex)
              write(*,'("     xspopph2 (ppi,pnu):")')
              do pnu = 0, min(2,maxpar)
                write(*,'("       pnu=",i1,7es10.3)') pnu, (xspopph2(Zcomp,Ncomp,nex,ppi,pnu), ppi=0,min(2,maxpar))
              enddo
              Dmulti(nex) = 0.
            enddo
          endif
          write(*, '(/"  Total             ", 2es10.3)') xsmpetot(1), xsmpetot(2)
        endif
!
! Total decay from mother nucleus
!
        quantity='particle decay from this nuclide'
        call write_residual(id2,Z,A,finalnuclide)
        call write_char(id2,'properties','')
        call write_double(id4,'population [mb]',xsp)
        col(1)='Particle'
        un(1)=''
        col(2)='Decay'
        un(2)='mb'
        Ncol=2
        call write_quantity(id2,quantity)
        call write_datablock(id2,Ncol,7,col,un)
        do type = 0, 6
          if (parskip(type)) cycle
          write(1,'(a8,7x,es15.6)') parname(type),xsfeed(Zcomp, Ncomp, type)
        enddo
!       write(*, '(/" Emission cross sections to residual ", "nuclei from Z=", i3, " N=", i3, " (", i3, a2, "):"/)') Z, N, A, nuc(Z)
        if (flagfission) write(*, '(" fission  channel", 23x, ":", es12.5)') xsfeed(Zcomp, Ncomp, - 1)
!       do type = 0, 6
!         if (parskip(type)) cycle
!         Z = ZZ(Zcomp, Ncomp, type)
!         N = NN(Zcomp, Ncomp, type)
!         A = AA(Zcomp, Ncomp, type)
!         write(*, '(1x, a8, " channel to Z=", i3, " N=", i3, " (", i3, a2, "):", es12.5)') &
!&          parname(type), Z, N, A, nuc(Z), xsfeed(Zcomp, Ncomp, type)
!       enddo
!
! Total emission spectra from mother nucleus.
!
        Z = ZZ(Zcomp, Ncomp, 0)
        N = NN(Zcomp, Ncomp, 0)
        A = AA(Zcomp, Ncomp, 0)
        if (flagspec) then
          quantity='emission spectra'
          un='mb'
          un(1)='MeV'
          col(1)='E-out'
          do type = 0, 6
            col(type+2)=parname(type)
          enddo
          Ncol=8
          call write_quantity(id2,quantity)
          call write_datablock(id2,Ncol,eendhigh-ebegin(0)+1,col,un)
          do nen = ebegin(0), eendhigh
            write(1, '(8es15.6)') egrid(nen), (xsemis(type, nen) + xsmpeemis(type, nen), type = 0, 6)
          enddo
          if (flagcheck) then
            write(*, '(/" ++++++++++ CHECK OF INTEGRATED ", "EMISSION SPECTRA ++++++++++"/)')
            write(*, '(13x, "Cross section   Integrated spectrum", "  Average emission energy"/)')
            do type = 0, 6
              if (parskip(type)) cycle
              write(*, '(1x, a8, 2(4x, es12.5), 10x, f8.3)') parname(type), xsfeed(Zcomp, Ncomp, type), emissum(type), &
 &              Eaveragemul(Zcomp, Ncomp, type)
            enddo
          endif
        endif
!
! Final production cross section for ground state and isomer of nucleus after decay.
!
        write(*, '(/" Final production cross section of Z=", i3, " N=", i3, " (", i3, a2, "):"/)') Z, N, A, nuc(Z)
        write(*, '(" Total       :", es12.5)') xspopnuc(Zcomp, Ncomp)
        write(*, '(" Ground state:", es12.5)') pop(Zcomp,Ncomp)%xspopex(0)
        do nex = 1, min(Nlast(Zcomp, Ncomp, 0), ubound(pop(Zcomp,Ncomp)%xspopex, 1))
          if (tau(Zcomp, Ncomp, nex) /= 0.) write(*, '(" Level", i3, "    :", es12.5)') levnum(Zcomp, Ncomp, nex), &
 &          pop(Zcomp,Ncomp)%xspopex(nex)
        enddo
      endif
      if (flagpop) then
        close (unit = 1)
        write(* ,'()')
        call write_outfile(popfile,flagoutall)
      endif
!
! Fission
!
      if (flagfission .and. flagfisfeed) then
        fisfile = 'fis000000E0000.000.feed'
        write(fisfile(4:6), '(i3.3)') Z
        write(fisfile(7:9), '(i3.3)') A
        write(fisfile(11:18), '(f8.3)') Einc
        write(fisfile(11:14), '(i4.4)') int(Einc)
        massstring='   '
        write(massstring,'(i3)') A
        finalnuclide=trim(nuc(Z))//adjustl(massstring)
        reaction='('//parsym(k0)//',f)'
        quantity='fission contribution'
        Estr=''
        write(Estr,'(es12.6)') Einc
        topline=trim(targetnuclide)//trim(reaction)//' '//trim(quantity)//' of '//trim(finalnuclide)//' at '//Estr//' MeV'
        open (unit = 1, file = fisfile, status = 'replace')
        call write_header(indent,topline,source,user,date,oformat)
        call write_target(indent)
        call write_reaction(indent,reaction,0.D0,0.D0,0,0)
        call write_char(id2,'parameters','')
        call write_real(id4,'E-incident [MeV]',Einc)
        call write_residual(id2,Z,A,finalnuclide)
        if (Zcomp == 0 .and. Ncomp == 0) then
          nen = maxex(Zcomp, Ncomp) + 1
        else
          nen = maxex(Zcomp, Ncomp)
        endif
        Jfis = 0
        do nex = 0, nen
          do parity = - 1, 1, 2
            do J = 0, numJ
              if (pop(Zcomp,Ncomp)%fisfeedJP(nex, J, parity) > 0.) Jfis = max(Jfis, J)
            enddo
          enddo
        enddo
        un='mb'
        un(1)='MeV'
        col(1)='Ex'
        col(2)='Population'
        do J = 0, Jfis
          col(2+2*J+1)='JP=    -'
          write(col(2+2*J+1)(4:7),'(f4.1)') J+0.5*odd
          col(2+2*J+2)='JP=    +'
          write(col(2+2*J+2)(4:7),'(f4.1)') J+0.5*odd
        enddo
        Ncol=2+2*(Jfis+1)
        call write_quantity(id2,quantity)
        call write_datablock(id2,Ncol,nen+1,col,un)
        form2='(xxx(es15.6))'
        write(form2(2:4), '(i3.3)') 2+2*(Jfis+1)
        do nex = 0, nen
          write(1, fmt = form2) Ex(nex, Ncomp, Zcomp), fisfeedex(Zcomp, Ncomp, nex), &
 &          ((pop(Zcomp,Ncomp)%fisfeedJP(nex, J, parity), parity = - 1, 1, 2), J = 0, Jfis)
        enddo
        close (unit = 1)
      endif
!
! ******* Add binary cross sections to initial compound nucleus ********
!
! This is done to keep proper track of exclusive cross sections and channels such as (n,gn).
!
  500 if (Zcomp == 0 .and. Ncomp == 0 .and. .not. flaginitpop) then
        xsngnsum = 0.
        do type = - 1, 6
          if (parinclude(type)) then
            xsngn(type) = xsfeed(0, 0, type)
            if (type /= 0) xsngnsum = xsngnsum + xsngn(type)
            xsfeed(0, 0, type) = xsfeed(0, 0, type) + xsbinary(type)
          endif
        enddo
        if (flagchannels) then
          popexcl(0, 0, maxex(0, 0) + 1) = xsreacinc
          if (flagfission) fisfeedex(0, 0, maxex(0, 0) + 1) = xsbinary( - 1)
          do type = 0, 6
            if (parskip(type)) cycle
            Zix = Zindex(Zcomp, Ncomp, type)
            Nix = Nindex(Zcomp, Ncomp, type)
            do nexout = 0, maxex(Zix, Nix)
              feedexcl(0, 0, type, maxex(0, 0) + 1, nexout) = feedbinary(type, nexout)
            enddo
          enddo
        endif
      endif
    enddo
! Release the completed mother's large arrays.

  if (allocated(pop(Zcomp,Ncomp)%xspop)) deallocate(pop(Zcomp,Ncomp)%xspop)
  if (allocated(pop(Zcomp,Ncomp)%rhogrid)) deallocate(pop(Zcomp,Ncomp)%rhogrid)
  if (allocated(pop(Zcomp,Ncomp)%xspopexP)) deallocate(pop(Zcomp,Ncomp)%xspopexP)
  if (allocated(pop(Zcomp,Ncomp)%preeqpop)) deallocate(pop(Zcomp,Ncomp)%preeqpop)
  if (allocated(pop(Zcomp,Ncomp)%preeqpopex)) deallocate(pop(Zcomp,Ncomp)%preeqpopex)
  if (.not.flagmassdis .and. allocated(pop(Zcomp,Ncomp)%fisfeedJP)) deallocate(pop(Zcomp,Ncomp)%fisfeedJP)
  enddo
  return
end subroutine multiple
! Copyright A.J. Koning 2021
