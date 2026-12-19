subroutine allocate_arrays
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Allocate dynamic arrays
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_talys_mod
  implicit none
  allocate(xsbranch(0:numZ,0:numN,0:numlev))
  xsbranch = 0.
!
  if (flagrescue) then
    allocate(Erescue(nummt,-1:numisom,numen6))
    allocate(frescue(nummt,-1:numisom,numen6))
    Erescue = 0.
    frescue = 0.
  endif
! Emission rates are required for both particle-hole state density models.
  if (flag2comp) then
    allocate(wemission2(0:numpar,0:numparx,0:numparx,0:numen))
    wemission2 = 0.
  else
    allocate(wemission(0:numpar,0:numparx,0:numen))
    wemission = 0.
  endif
  if (phmodel == 2) then
    if (flag2comp) then
      allocate(phexist2(0:numZ,0:numN,0:numexc,0:numexc,0:numexc,0:numexc))
      allocate(phtable2(0:min(numZ,numZph), 0:min(numN,numNph), 0:numexc, 0:numexc, 0:numexc, 0:numexc, 0:numdens))
      phexist2 = .false.
      phtable2 = 0.
    else
      allocate(phexist1(0:numZ,0:numN,0:numexc,0:numexc))
      allocate(phtable1(0:min(numZ,numZph), 0:min(numN,numNph), 0:numexc, 0:numexc, 0:numdens))
      phexist1 = .false.
      phtable1 = 0.
    endif
  endif
  if (flagracap) then
    allocate(phdensjp(0:numZ,0:numN,0:numdens,0:numJph,-1:1))
  endif
  if (flagfission) then
    allocate(rhofis(1:numbinfis,0:numJ,-1:1,1:numbar))
    rhofis = 0.d0
!
! Head-band transition states
!
    if (flaghbstate) then
      allocate(efistrhb(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numlev))
      allocate(jfistrhb(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numlev))
      allocate(pfistrhb(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numlev))

      efistrhb = 0.
      jfistrhb = 0.
      pfistrhb = 1
    endif
!
! Class-2 transition states
!
    if (flagclass2) then
      allocate(efisc2hb(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numlev))
      allocate(jfisc2hb(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numlev))
      allocate(pfisc2hb(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numlev))

      efisc2hb = 0.
      jfisc2hb = 0.
      pfisc2hb = 1
    endif
!
    allocate(efistrrot(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numrot))
    allocate(jfistrrot(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numrot))
    allocate(pfistrrot(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numrot))

    efistrrot = 0.
    jfistrrot = 0.
    pfistrrot = 1

    if (flagclass2) then
      allocate(efisc2rot(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numrot))
      allocate(jfisc2rot(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numrot))
      allocate(pfisc2rot(0:min(numZ,maxZ+2),0:min(numN,maxN+2),1:numbar,0:numrot))

      efisc2rot = 0.
      jfisc2rot = 0.
      pfisc2rot = 1
    endif
  endif
!
! Medical isotope production
!
  if (flagprod) then
    allocate(Nenrp(-1:numZ,-1:numN,-1:numisom))
    allocate(prate(-1:numZ,-1:numN,-1:numisom))

    allocate(Erp(-1:numZ,-1:numN,-1:numisom,1:numenrp))
    allocate(xsrp(-1:numZ,-1:numN,-1:numisom,1:numenrp))

    allocate(Tmaxactivity(0:numZ,0:numN,-1:numisom))
    allocate(Tp(0:numZ,0:numN,-1:numisom,1:5))

    allocate(Tgrid(0:numtime))

    allocate(Niso(0:numZ,0:numN,-1:numisom,0:numtime))
    allocate(activity(0:numZ,0:numN,-1:numisom,0:numtime))
    allocate(yield(0:numZ,0:numN,-1:numisom,0:numtime))
    allocate(Nisorel(0:numZ,0:numN,-1:numisom,0:numtime))

    allocate(Nisotot(0:numZ,0:numtime))
    allocate(Tmax(0:numZ,0:numN,-1:numisom))

    Nenrp = 0
    prate = 0.
    Erp = 0.
    xsrp = 0.
    Tmaxactivity = 0
    Tp = 0
    Tgrid = 0.
    Niso = 0.
    activity = 0.
    yield = 0.
    Nisorel = 0.
    Nisotot = 0.
    Tmax = 0.
  endif
!
! Astro
!
  if (flagastro) then
    allocate(macsastro(0:numZastro, 0:numNastro, numT))
    allocate(macsastroex(0:numZastro, 0:numNastro, numT, 0:numlev))
    allocate(rateastro(0:numZastro, 0:numNastro, numT))
    allocate(rateastroex(0:numZastro, 0:numNastro, numT, 0:numlev))
    allocate(xsastro(0:numZastro, 0:numNastro, 0:numenin))
    allocate(xsastroex(0:numZastro, 0:numNastro, 0:numenin, 0:numlev))
    macsastro = 0.
    macsastroex = 0.
    rateastro = 0.
    rateastroex = 0.
    xsastro = 0.
    xsastroex = 0.
  endif
  return
end subroutine allocate_arrays
