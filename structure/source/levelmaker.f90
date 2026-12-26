subroutine levelmaker
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Discrete levels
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
  logical            :: firstJ                               !
  logical            :: firstP                               !
  logical            :: flagpsf                              !
  logical            :: levelskip(numlev)                    !
  logical            :: levexist(nummode)                    !
  logical            :: lexist                               ! logical to determine existence
  logical            :: lstmp                                !
  character(len=1), allocatable ::  bassign(:,:,:,:)
  integer, allocatable :: branchlevel(:,:,:,:)
  real, allocatable :: branchp(:,:,:,:),conv(:,:,:,:),branchratio(:,:,:,:)
  character(len=1)   :: ident(nummode, 0:numN, 0:numlev)     ! exclusive channel identifier
  character(len=1)   :: identR(numlev)                       !
  character(len=1)   :: passign(nummode, 0:numN, 0:numlev)   ! flag for assignment of parity
  character(len=1)   :: E2                                   ! incident energy for MF2
  character(len=1)   :: E3                                   ! incident energy for MF3 (in ENDF-6 format)
  character(len=1)   :: jassign(nummode, 0:numN, 0:numlev)   ! flag for assignment of spin
  character(len=1)   :: Eassign(nummode, 0:numN, 0:numlev)   !
  character(len=1)   :: itmp                                 ! help variable
  character(len=1)   :: batmp                                ! help variable
  character(len=2)   :: E23                                  !
  character(len=3)   :: Eband(nummode, 0:numN, 0:numlev)     ! help variable
  character(len=3)   :: EbandR(numlev)                       !
  character(len=3)   :: Ebtmp                                !
  character(len=4)   :: levelfile                            ! discrete level file
  character(len=6)   :: dir(nummode)                         !
  character(len=7)   :: newlevelfile                         !
  character(len=10)  :: taustring                            !
  character(len=18)  :: string(nummode, 0:numN, 0:numlev)    ! line with parameter value
  character(len=18)  :: stringR(numlev)                      !
  character(len=18)  :: stmp                                 !
  character(len=80)  :: levfile                              ! level file
  character(len=80)  :: skipfile                             !
  integer            :: askip                                !
  integer            :: branchlevelR(numlev, numlev2)        !
  integer            :: brl(0:numlev)                        !
  integer            :: brlevtmp                             !
  integer            :: brltmp(numlev)                       !
  integer            :: brltmp0                              !
  integer            :: i                                    ! level
  integer            :: ia                                   ! mass number from abundance table
  integer            :: iass                                 !
  integer            :: ii                                   ! counter
  integer            :: in                                   ! counter for neutrons
  integer            :: istat                                ! logical for file access
  integer            :: iz                                   ! charge number of residual nucleus
  integer            :: j                                    ! counter
  integer            :: j1                                   ! J value
  integer            :: j2                                   ! J value
  integer            :: jdif                                 !
  integer            :: orgmode
  integer            :: k                                    ! designator for particle
  integer            :: lb                                   ! help variable
  integer            :: level(nummode, 0:numN, 0:numlev)     !
  integer            :: levelR(numlev)                       !
  integer            :: lisomer                              !
  integer            :: ltmp                                 !
  integer            :: mode                                 ! experimental
  integer            :: nbeg                                 ! first outgoing energy
  integer            :: Nbr                                  !
  integer            :: nbranch(nummode, 0:numN, 0:numlev)   ! number of branching levels
  integer            :: nbranchR(numlev)                     !
  integer            :: nend                                 ! help variable
  integer            :: NL                                   ! last discrete level
  integer            :: nlev(nummode, 0:numN)                ! number of levels for nucleus
  integer            :: nlevmin                              !
  integer            :: NlevR                                !
  integer            :: nlevT                                !
  integer            :: nlines(nummode, 0:numN)              ! number of input lines
  integer            :: Nmode                                !
  integer            :: Ntheo(0:numN)                        !
  integer            :: ntmp                                 !
  integer            :: parity(0:numlev)                     ! parity
  integer            :: parnew                               !
  integer            :: pdif                                 !
  integer            :: pdis(nummode, 0:numN, 0:numlev)      !
  integer            :: pdisR(numlev)                        !
  integer            :: pdisT(0:numlevT)                     !
  integer            :: pisomer                              !
  integer            :: Plev(0:numlev)                       !
  integer            :: ptheo(0:numN, 0:numlevT)             !
  integer            :: ptmp                                 ! help variable
  integer            :: seedfirst                            ! first level in extrapolation pattern
  integer            :: seedlast                             ! last level with source spin and parity
  integer            :: zskip                                !
  real(sgl)          :: bp                                   !
  real(sgl)          :: bra(0:numlev)                        ! gamma-ray branching ratio to level
  real(sgl)          :: branchpR(numlev, numlev2)            !
  real(sgl)          :: brptmp(numlev)                       !
  real(sgl)          :: brptmp0                              !
  real(sgl)          :: convR(numlev, numlev2)               !
  real(sgl)          :: ctmp(numlev)                         !
  real(sgl)          :: ctmp0                                !
  real(sgl)          :: cv                                   !
  real(sgl)          :: dE                                   ! help variable
  real(sgl)          :: edif                                 !
  real(sgl)          :: edisT(0:numlevT)                     !
  real(sgl)          :: ee                                   ! energy
  real(sgl)          :: Elev(0:numlev)                       ! excitation energy in the target nucleus
  real(sgl)          :: elevel                               !
  real(sgl)          :: eprev                                !
  real(sgl)          :: jdis(nummode, 0:numN, 0:numlev)      ! spin of level
  real(sgl)          :: jdisR(numlev)                        !
  real(sgl)          :: jdisT(0:numlevT)                     !
  real(sgl)          :: jisomer                              !
  real(sgl)          :: Jlev(0:numlev)                       !
  real(sgl)          :: jnew                                 !
  real(sgl)          :: jtheo(0:numN, 0:numlevT)             !
  real(sgl)          :: jtmp                                 !
  real(sgl)          :: brtmp
  real(sgl)          :: spin(0:numlev)                       ! spin of incident particle
  real(sgl)          :: estep                                ! extrapolated level spacing
  real(sgl)          :: tau(nummode, 0:numN, 0:numlev)       ! lifetime of state in seconds
  real(sgl)          :: tauR(numlev)                         !
  real(sgl)          :: totbranch                            !
  real(sgl)          :: ttmp                                 !
  real(dbl)          :: edis(nummode, 0:numN, 0:numlev)      ! energy of level
  real(dbl)          :: edisR(numlev)                        !
  real(dbl)          :: etheo(0:numN, 0:numlevT)             !
  real(dbl)          :: etmp                                 ! help variable
!
! ********************* Read discrete levels from file *****************
!
  Nmode = 3
  dir(1) = 'exp/'
  dir(2) = 'hfb/'
  dir(3) = 'final/'
!
! mode 1: experimental
! mode 2: theoretical
! mode 3: merged
!
  do iz = 1, numZ
    nlevmin = 100
    if (iz <= 8) nlevmin = 0
    write( * , * ) " Z = ", iz
    levexist = .false.
    nbeg = 0
    nend = 40
    if (iz >= 10) then
      do in = 0, numN
        if (int(spinhfb(3, iz, in)) /= 99) then
          nbeg = in
          exit
        endif
      enddo
      do in = numN, 0, -1
        if (int(spinhfb(3, iz, in)) /= 99) then
          nend = in
          exit
        endif
      enddo
    endif
    allocate(bassign(3, nbeg:nend, 0:numlev, 0:numlev2))
    allocate(branchratio(3, nbeg:nend, 0:numlev, 0:numlev2))
    allocate(conv(3, nbeg:nend, 0:numlev, 0:numlev2))
    allocate(branchp(3, nbeg:nend, 0:numlev, 0:numlev2))
    allocate(branchlevel(3, nbeg:nend, 0:numlev, 0:numlev2))
    levelR = 0
    etheo = 0.
    Ntheo = 0
    jtheo = -1.
    ptheo = 0
    edis = 0.
    jdis = -1.
    pdis = 0
    tau = 0.
    nlev = -1
    nbranch = 0
    ident = ' '
    Eband = '   '
    string = '                  '
    Eassign = ' '
    jassign = ' '
    passign = ' '
    bassign = ' '
    branchlevel = 0
    branchp = 0.
    conv = 0.
!
! 1. Read experimental levels
!
    levelfile = 'z   '
    write(levelfile(2:4), '(i3.3)') iz
    levfile = trim(path)//'data/levels/'//levelfile//'.dat'
    inquire (file = levfile, exist = lexist)
    if ( .not. lexist) goto 500
    open (unit = 11, status = 'unknown', file = levfile)
    do 
      read(11, '(2(5x, i5))', iostat = istat) ia, nlevR
      if (istat ==-1) exit
      if (istat > 0) write(*,'("Error reading level for ", a)') trim(levfile)
      if (nlevR <= 0) cycle
      in = ia - iz
      levelR = 0
      edisR = 0.
      jdisR = -1.
      pdisR = 0
      tauR = 0.
      levelskip = .false.
      nbranchR = 0
      branchlevelR = 0
      branchpR = 0.
      convR = 0.
      identR = ' '
      EbandR = '   '
      stringR = '                  '
      do i = 1, nlevR
        read(11, '(i3, 2x, f9.6, 1x, f5.1, i3, 1x, e10.2, i3, 1x, a1, a3, 3x, a18)', iostat = istat) &
          levelR(i), edisR(i), jdisR(i), pdisR(i), tauR(i), nbranchR(i), identR(i), EbandR(i), stringR(i)
        if (istat > 0) write(*,'("Error reading level for ", a, i4)') trim(levfile), levelR(i)
        do j = 1, nbranchR(i)
          read(11, '(39x, i4, 22x, 2e11.3)', iostat = istat) lb, bp, cv
          if (istat > 0) write(*,'("Error reading BR for ", a, i4)') trim(levfile), lb
          if (j <= numlev2) then
            branchlevelR(i, j) = abs(lb)
            branchpR(i, j) = bp
            convR(i, j) = cv
          endif
        enddo
        nbranchR(i) = min(nbranchR(i), numlev2)
      enddo
!
! Skip nuclides with spurious first level
!
      skipfile = trim(path)//'data/levels/skip.dat'
      inquire (file = skipfile, exist = lexist)
      if (lexist) then
        open (unit = 13, status = 'unknown', file = skipfile)
        do
          read(13, * , iostat = istat) zskip, askip
          if (istat == -1) exit
          if (iz == zskip .and. ia == askip) then
            nlevR = 1
            exit
          endif
        enddo
        close(13)
      endif
!
! Identify energy bands
!
      do i = 1, nlevR
        E2 = EbandR(i)(2:2)
        E3 = EbandR(i)(3:3)
        E23 = EbandR(i)(2:3)
        dE = 0.
        if (E2 == 'X' .or. E3 == 'X') dE = 0.1
        if (E2 == 'Y' .or. E3 == 'Y') dE = 0.2
        if (E2 == 'Z' .or. E3 == 'Z') dE = 0.3
        if (E2 == 'W' .or. E3 == 'W') dE = 0.4
        if (E2 == 'V' .or. E3 == 'V') dE = 0.5
        if (E2 == 'U' .or. E3 == 'U') dE = 0.6
        if (E2 == 'T' .or. E3 == 'T') dE = 0.7
        if (E2 == 'S' .or. E3 == 'S') dE = 0.8
        if (E2 == 'R' .or. E3 == 'R') dE = 0.9
        if (E2 == 'Q' .or. E3 == 'Q') dE = 1.0
        if (E2 == 'P' .or. E3 == 'P') dE = 1.1
        if (E2 == 'O' .or. E3 == 'O') dE = 1.2
        if (E2 == 'N' .or. E3 == 'N') dE = 1.3
        if (E2 == 'M' .or. E3 == 'M') dE = 1.4
        if (E2 == 'L' .or. E3 == 'L') dE = 1.5
        if (E2 == 'K' .or. E3 == 'K') dE = 1.6
        if (E2 == 'J' .or. E3 == 'J') dE = 1.7
        if (E2 == 'I' .or. E3 == 'I') dE = 1.8
        if (E2 == 'H' .or. E3 == 'H') dE = 1.9
        if (E2 == 'G' .or. E3 == 'G') dE = 2.0
        if (E2 == 'F' .or. E3 == 'F') dE = 2.1
        if (E2 == 'E' .or. E3 == 'E') dE = 2.2
        if (E2 == 'D' .or. E3 == 'D') dE = 2.3
        if (E2 == 'C' .or. E3 == 'C') dE = 2.4
        if (E2 == 'B' .or. E3 == 'B') dE = 2.5
        if (E2 == 'A' .or. E3 == 'A') dE = 2.6
        if (i == 1) dE = 0.
        if (dE > 0..and.tauR(i) < 1.) then
          levelskip(i) = .true.
        else
          edisR(i) = edisR(i) + dE
          if (E23 /= '  ') stringR(i) = EbandR(i)(1:3)
        endif
      enddo
!
! Sort branching ratios to decreasing level
!
      do i = 1, nlevR
        do j = 1, nbranchR(i)
          do k = j + 1, nbranchR(i)
            if (branchlevelR(i, j) < branchlevelR(i, k)) then
              brltmp0 = branchlevelR(i, j)
              brptmp0 = branchpR(i, j)
              ctmp0 = convR(i, j)
              branchlevelR(i, j) = branchlevelR(i, k)
              branchpR(i, j) = branchpR(i, k)
              convR(i, j) = convR(i, k)
              branchlevelR(i, k) = brltmp0
              branchpR(i, k) = brptmp0
              convR(i, k) = ctmp0
            endif
          enddo
        enddo
      enddo
!
! Sort levels to increasing energy
!
      do i = 1, nlevR
        do j = i + 1, nlevR
          if (edisR(i) > edisR(j)) then
            etmp = edisR(i)
            ltmp = levelR(i)
            lstmp = levelskip(i)
            jtmp = jdisR(i)
            ptmp = pdisR(i)
            ttmp = tauR(i)
            ntmp = nbranchR(i)
            do k = 1, ntmp
              brltmp(k) = branchlevelR(i, k)
              brptmp(k) = branchpR(i, k)
              ctmp(k) = convR(i, k)
            enddo
            itmp = identR(i)
            Ebtmp = EbandR(i)
            stmp = stringR(i)
            edisR(i) = edisR(j)
            levelR(i) = levelR(j)
            levelskip(i) = levelskip(j)
            jdisR(i) = jdisR(j)
            pdisR(i) = pdisR(j)
            tauR(i) = tauR(j)
            nbranchR(i) = nbranchR(j)
            do k = 1, nbranchR(i)
              branchlevelR(i, k) = branchlevelR(j, k)
              branchpR(i, k) = branchpR(j, k)
              convR(i, k) = convR(j, k)
            enddo
            identR(i) = identR(j)
            EbandR(i) = EbandR(j)
            stringR(i) = stringR(j)
            edisR(j) = etmp
            levelR(j) = ltmp
            levelskip(j) = lstmp
            jdisR(j) = jtmp
            pdisR(j) = ptmp
            tauR(j) = ttmp
            nbranchR(j) = ntmp
            do k = 1, nbranchR(j)
              branchlevelR(j, k) = brltmp(k)
              branchpR(j, k) = brptmp(k)
              convR(j, k) = ctmp(k)
            enddo
            identR(j) = itmp
            EbandR(j) = Ebtmp
            stringR(j) = stmp
          endif
        enddo
      enddo
!
! Re-indexing of experimental levels
!
      i = -1
      do ii = 1, nlevR
        if (levelskip(ii)) cycle
        i = i + 1
        level(1, in, i) = levelR(ii)
        edis(1, in, i) = edisR(ii)
        jdis(1, in, i) = jdisR(ii)
        pdis(1, in, i) = pdisR(ii)
        tau(1, in, i) = max(tauR(ii), 0.)
        nbranch(1, in, i) = nbranchR(ii)
        ident(1, in, i) = identR(ii)
        Eband(1, in, i) = EbandR(ii)
        string(1, in, i) = stringR(ii)
      enddo
!
! Enforce zero energy for ground state
!
      edis(1, in, 0) = 0.
      nlev(1, in) = i
      i = -1
      do ii = 1, nlevR
        if (levelskip(ii)) cycle
        i = i + 1
        j1 = 0

        do j = 1, nbranchR(ii)

          lb = -1
        
          do k = 0, i - 1
            if (level(1, in, k) == branchlevelR(ii, j)) then
              lb = k
              exit
            endif
          enddo

          if (lb < 0) then
            write(*, '("Removed branch: Z=", i3, " A=", i3, &
         &    " level=", i4, " destination=", i4, " BR=", f10.6)') &
         &    iz, ia, levelR(ii), branchlevelR(ii, j), branchpR(ii, j)
            cycle
          endif

          j1 = j1 + 1

          branchlevel(1, in, i, j1) = lb
          branchp(1, in, i, j1) = branchpR(ii, j)
          conv(1, in, i, j1) = max(convR(ii, j), 0.)

          do k = 0, i - 1
            if (level(1, in, k) == branchlevelR(ii, j)) then
              branchlevel(1, in, i, j) = k
              exit
            endif
          enddo
        enddo
        nbranch(1, in, i) = j1
      enddo
    enddo
    close (11)
!
! Branching ratios
!
    do in = nbeg, nend
      if (nlev(1, in) ==  -1) cycle
      lisomer = 0
      jisomer = -1.
      pisomer = 0
      firstJ = .true.
      firstP = .true.
      ia = iz + in
      spin = -1.
      parity = 0
      do i = 0, nlev(1, in)
        totbranch = 0.
        do j = 1, nbranch(1, in, i)
          totbranch = totbranch + branchp(1, in, i, j)
        enddo
        if (totbranch == 0.) then
          do j = 1, nbranch(1, in, i)
            branchratio(1, in, i, j) = 1. / nbranch(1, in, i)
            bassign(1, in, i, j) = 'B'
          enddo
        else
          do j = 1, nbranch(1, in, i)
            branchratio(1, in, i, j) = branchp(1, in, i, j) / totbranch
          enddo
        endif
!
! Assignment of discrete level values if only energy known
!
! Check for assignment of spin/parity values
!
! spinassign  : subroutine for assignment of spin
! parityassign: subroutine for assignment of parity
!
! Store spin and parity of isomer
!
        if (tau(1, in, i) > 0.1) then
          lisomer = level(1, in, i)
          jisomer = jdis(1, in, i)
          pisomer = pdis(1, in, i)
        endif
        if (Eband(1, in, i)(2:3) /= '  ') Eassign(1, in, i) = 'E'
        spin(i) = jdis(1, in, i)
        parity(i) = pdis(1, in, i)
        if ((ident(1, in, i) == 'u' .and. spin(i) >= 0.) .or. ident(1, in, i) == 'c' .or. ident(1, in, i) == 'g') then
          if (ident(1, in, i) == 'c') jassign(1, in, i) = 'J'
          if (parity(i) == 0) then
            call parityassign(iz, ia, parity, i, 0, pisomer, firstP, parnew)
            pdis(1, in, i) = parnew
            passign(1, in, i) = 'P'
          endif
        endif
        if (nbranch(1, in, i) == 0) then
          iass = lisomer
        else
          iass = 0
        endif
        if (ident(1, in, i) == ' ' .or. spin(i) < 0.) then
          if (spin(i) < 0.) then
            call spinassign(iz, ia, spin, i, iass, jisomer, firstJ, jnew)
            jdis(1, in, i) = jnew
            jassign(1, in, i) = 'J'
          endif
          if (parity(i) == 0) then
            call parityassign(iz, ia, parity, i, iass, pisomer, firstP, parnew)
            pdis(1, in, i) = parnew
            passign(1, in, i) = 'P'
          endif
        endif
        if (ident(1, in, i) == 'n') then
          call spinassign(iz, ia, spin, i, iass, jisomer, firstJ, jnew)
          jdis(1, in, i) = jnew
          jassign(1, in, i) = 'J'
          call parityassign(iz, ia, parity, i, iass, pisomer, firstP, parnew)
          pdis(1, in, i) = parnew
          passign(1, in, i) = 'P'
        endif
        if (ident(1, in, i) == 't') then
          jassign(1, in, i) = 'J'
          passign(1, in, i) = 'P'
        endif
        spin(i) = jdis(1, in, i)
        parity(i) = pdis(1, in, i)
      enddo
    enddo
!
! 2. Determine theoretical levels
!
    do in = nbeg, nend
      ia = iz + in
      call theolevel(iz, ia, edisT, jdisT, pdisT, nlevT)
      Ntheo(in) = nlevT
      if (nlevT > 0) then
        do i = 0, nlevT
          etheo(in, i) = dble(edisT(i))
          jtheo(in, i) = jdisT(i)
          ptheo(in, i) = pdisT(i)
        enddo
        nlev(2, in) = min(nlevmin, nlevT)
        do i = 0, nlev(2, in)
          edis(2, in, i) = etheo(in, i)
          jdis(2, in, i) = jtheo(in, i)
          pdis(2, in, i) = ptheo(in, i)
          ident(2, in, i) = 't'
          Eassign(2, in, i) = 'E'
          jassign(2, in, i) = 'J'
          passign(2, in, i) = 'P'
          string(2, in, i) = '   level density  '
        enddo
      else if (nlev(1, in) >= 0) then
!       No theoretical table: use experimental levels as explicitly labelled seeds.
        nlev(2, in) = min(nlevmin, nlev(1, in))
        do i = 0, nlev(2, in)
          edis(2, in, i) = edis(1, in, i)
          jdis(2, in, i) = jdis(1, in, i)
          pdis(2, in, i) = pdis(1, in, i)
          string(2, in, i) = '   experimental   '
        enddo
      endif
!     Extend a short theoretical (or experimental-seeded) sequence to level 100.
!     The extrapolated records are labelled and should not be read as HFB predictions.
      if (nlev(2, in) >= 0 .and. nlev(2, in) < nlevmin) then
        seedlast = nlev(2, in)
        seedfirst = max(0, seedlast - 9)
        estep = 0.25_sgl
        if (seedlast > seedfirst) then
          estep = real((edis(2, in, seedlast) - edis(2, in, seedfirst)) / &
 &          (seedlast - seedfirst), sgl)
          estep = max(0.001_sgl, min(0.25_sgl, estep))
        endif
        do i = seedlast + 1, nlevmin
          k = seedfirst + mod(i - seedlast - 1, seedlast - seedfirst + 1)
          edis(2, in, i) = edis(2, in, i - 1) + dble(estep)
          jdis(2, in, i) = jdis(2, in, k)
          pdis(2, in, i) = pdis(2, in, k)
          Eassign(2, in, i) = 'E'
          jassign(2, in, i) = 'J'
          passign(2, in, i) = 'P'
          string(2, in, i) = '   extrapolated   '
        enddo
        nlev(2, in) = nlevmin
      endif
      Eassign(2, in, 0) = ' '
      if (int(spinhfb(3, iz, in)) /= 99) then
        jdis(2, in, 0) = spinhfb(3, iz, in)
        pdis(2, in, 0) = parityhfb(3, iz, in)
        string(2, in, 0) = '             HFB  '
      endif
    enddo
!
! 3. Create merged level database
!
    do in = nbeg, nend
!     Preserve all experimental records in the final file.
      NL = nlev(1, in)
      nlev(3, in) = NL
      do i = 0, NL
        edis(3, in, i) = edis(1, in, i)
        jdis(3, in, i) = jdis(1, in, i)
        pdis(3, in, i) = pdis(1, in, i)
        nbranch(3, in, i) = nbranch(1, in, i)
        Eassign(3, in, i) = Eassign(1, in, i)
        jassign(3, in, i) = jassign(1, in, i)
        passign(3, in, i) = passign(1, in, i)
        tau(3, in, i) = tau(1, in, i)
        string(3, in, i) = string(1, in, i)
        if (ident(1, in, 0) == ' ' .and. NL == 0 .and. Ntheo(in) > 0) then
          jdis(3, in, 0) = jdis(2, in, 0)
          pdis(3, in, 0) = pdis(2, in, 0)
          string(3, in, 0) = string(2, in, 0)
          jassign(3, in, 0) = jassign(2, in, 0)
          passign(3, in, 0) = passign(2, in, 0)
        endif
        do j = 1, nbranch(3, in, i)
          branchlevel(3, in, i, j) = branchlevel(1, in, i, j)
          branchratio(3, in, i, j) = branchratio(1, in, i, j)
          conv(3, in, i, j) = conv(1, in, i, j)
          bassign(3, in, i, j) = bassign(1, in, i, j)
        enddo
      enddo
      if (NL >= 0 .and. NL < nlevmin) then
        ee = edis(3, in, NL)
        do i = 1, Ntheo(in)
          if (etheo(in, i) > ee + 0.001) then
            NL = NL + 1
            edis(3, in, NL) = etheo(in, i)
            jdis(3, in, NL) = jtheo(in, i)
            pdis(3, in, NL) = ptheo(in, i)
            Eassign(3, in, NL) = 'E'
            jassign(3, in, NL) = 'J'
            passign(3, in, NL) = 'P'
            ident(3, in, NL) = 't'
            string(3, in, NL) = '   level density  '
          endif
          if (NL == nlevmin) exit
        enddo
        nlev(3, in) = NL
      endif
!     If the experimental spectrum extends beyond all theoretical energies,
!     continue above it using the spacing and spin/parity pattern from HFB.
      if (NL >= 0 .and. NL < nlevmin) then
        seedlast = nlev(2, in)
        seedfirst = max(0, seedlast - 9)
        estep = 0.25_sgl
        if (seedlast > seedfirst) then
          estep = real((edis(2, in, seedlast) - edis(2, in, seedfirst)) / &
 &          (seedlast - seedfirst), sgl)
          estep = max(0.001_sgl, min(0.25_sgl, estep))
        endif
        do i = NL + 1, nlevmin
          k = seedfirst + mod(i - NL - 1, seedlast - seedfirst + 1)
          edis(3, in, i) = edis(3, in, i - 1) + dble(estep)
          jdis(3, in, i) = jdis(2, in, k)
          pdis(3, in, i) = pdis(2, in, k)
          Eassign(3, in, i) = 'E'
          jassign(3, in, i) = 'J'
          passign(3, in, i) = 'P'
          ident(3, in, i) = 't'
          string(3, in, i) = '   extrapolated   '
        enddo
        nlev(3, in) = nlevmin
      endif
    enddo
!
! Final adjustment and assignment of missing data
!
    flagpsf = .true.
    do in = nbeg, nend
      ia = iz + in
      do mode = 1, Nmode
!
! Assign branching ratios
!
        if (nlev(mode, in) >= 0) levexist(mode) = .true.
        Loop1: do i = 1, nlev(mode, in)
          if (nbranch(mode, in, i) == 0) then
            Nbr = 0
!
! use PSF
!
            if (flagpsf) then
              do k = 0, i
                Elev(k) = edis(mode, in, k)
                Jlev(k) = jdis(mode, in, k)
                Plev(k) = pdis(mode, in, k)
              enddo
              Nbr = 0
              brl = 0
              bra = 0.
              call theobranch(iz, ia, i, Elev, Jlev, Plev, Nbr, brl, bra)
              if (Nbr > 0) then
                do j = 1, Nbr
                  branchlevel(mode, in, i, j) = brl(j)
                  branchratio(mode, in, i, j) = bra(j)
                  conv(mode, in, i, j) = 0.
                  bassign(mode, in, i, j) = 'B'
                enddo
                nbranch(mode, in, i) = Nbr
                cycle Loop1
              endif
            endif
!
! Use simple rule if PSF not available
!
            nbranch(mode, in, i) = 2
            j = 0
            do k = 0, i -1
              if (edis(mode, in, i) <= edis(mode, in, k)) cycle
              jdif = abs(int(jdis(mode, in, i)) - int(jdis(mode, in, k)))
              if (jdif > 2) cycle
              pdif = pdis(mode, in, i) * pdis(mode, in, k)
              if ((-1) ** jdif /= pdif) cycle
              j = j + 1
              branchlevel(mode, in, i, j) = k
              branchratio(mode, in, i, j) = 1. / nbranch(mode, in, i)
              conv(mode, in, i, j) = 0.
              bassign(mode, in, i, j) = 'B'
              if (j == nbranch(mode, in, i)) then
                do j1 = 1, nbranch(mode, in, i)
                  do j2 = j1 + 1, nbranch(mode, in, i)
                    if (branchlevel(mode, in, i, j1) < branchlevel(mode, in, i, j2)) then
                      brlevtmp = branchlevel(mode, in, i, j1)
                      branchlevel(mode, in, i, j1) = branchlevel(mode, in, i, j2)
                      branchlevel(mode, in, i, j2) = brlevtmp
                    endif
                  enddo
                enddo
                cycle Loop1
              endif
            enddo
            nbranch(mode, in, i) = 1
            if (j == 0) branchlevel(mode, in, i, 1) = 0
            branchratio(mode, in, i, 1) = 1.
            conv(mode, in, i, 1) = 0.
            bassign(mode, in, i, 1) = 'B'
          endif
        enddo Loop1
!
! Sort again
!
        do i = 1, nlev(mode, in)
          do j1 = 1, nbranch(mode, in, i)
            do j2 = j1 + 1, nbranch(mode, in, i)
              if (branchlevel(mode, in, i, j1) < &
                  branchlevel(mode, in, i, j2)) then
        
                brlevtmp = branchlevel(mode, in, i, j1)
                brtmp = branchratio(mode, in, i, j1)
                ctmp0 = conv(mode, in, i, j1)
                batmp = bassign(mode, in, i, j1)
        
                branchlevel(mode, in, i, j1) = branchlevel(mode, in, i, j2)
                branchratio(mode, in, i, j1) = branchratio(mode, in, i, j2)
                conv(mode, in, i, j1) = conv(mode, in, i, j2)
                bassign(mode, in, i, j1) = bassign(mode, in, i, j2)
        
                branchlevel(mode, in, i, j2) = brlevtmp
                branchratio(mode, in, i, j2) = brtmp
                conv(mode, in, i, j2) = ctmp0
                bassign(mode, in, i, j2) = batmp
        
              endif
            enddo
          enddo
        enddo
!
! Get rid of double energies
!
        do i = nlev(mode, in) -1, 1, -1
          elevel = edis(mode, in, i)
          eprev = edis(mode, in, i -1)
          edif = elevel - eprev
          if (elevel > 0.01 .and. edif <= 0.001) edis(mode, in, i) = 0.5 * (elevel + edis(mode, in, i + 1))
        enddo
!
! Get rid of double ground state
!
        if (edis(mode, in, 0) == 0..and.edis(mode, in, 1) == 0.) then
          if (nlev(mode, in) == 1) then
            edis(mode, in, 1) = 0.01
          else
            edis(mode, in, 1) = 0.5 * edis(mode, in, 2)
          endif
        endif
!
! Final numbers
!
        nlines(mode, in) = 0
        do i = 0, nlev(mode, in)
          nlines(mode, in) = nlines(mode, in) + 1 + nbranch(mode, in, i)
        enddo
      enddo
    enddo
!
! ******************** Create level data file **************************
!
    newlevelfile = trim(nuc(iz))//'.lev'
    do orgmode = 1, Nmode
      if ( .not. levexist(orgmode)) cycle
      open (unit = 12, status = 'unknown', file = trim(path)//'levels/'//trim(dir(orgmode))//newlevelfile)
      do in = nbeg, nend
!       if (nlev(mode, in) ==  -1) cycle
        mode = orgmode
        if (nlev(orgmode, in) ==  -1) then
          if (orgmode == 3) then
            if (nlev(2,in) == -1) cycle
            mode = 2
          else
            cycle
          endif
        endif
        ia = iz + in
        write(12, '(2i4, 2i5, 57x, a, i3.3)') iz, ia, nlines(mode, in), nlev(mode, in), trim(nuc(iz)), ia
        do i = 0, nlev(mode, in)
          if (tau(mode, in, i) /= 0.) then
            write(taustring, '(es10.3)') tau(mode, in, i)
          else
            taustring = '          '
          endif
          write(12, '(i4, f11.6, f6.1, 3x, i2, i3, 18x, a10, 3a1, a18)') &
 &          i, edis(mode, in, i), jdis(mode, in, i), pdis(mode, in, i), &
 &          nbranch(mode, in, i), taustring, Eassign(mode, in, i), &
            jassign(mode, in, i), passign(mode, in, i), string(mode, in, i)
          do j = 1, nbranch(mode, in, i)
            write(12, '(29x, i3, f10.6, es10.3, 5x, a1)') &
 &            branchlevel(mode, in, i, j), branchratio(mode, in, i, j), &
 &            conv(mode, in, i, j), bassign(mode, in, i, j)
          enddo
        enddo
      enddo
      close (unit = 12)
    enddo
  500   deallocate(bassign)
    deallocate(branchratio)
    deallocate(conv)
    deallocate(branchp)
    deallocate(branchlevel)
  enddo
  return
end subroutine levelmaker
! Copyright A.J. Koning 2025
