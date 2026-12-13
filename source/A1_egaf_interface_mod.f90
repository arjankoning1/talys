module A1_egaf_interface_mod
!
! Experimental constraints on capture-conditional HF flux.  No change to
! optical transmissions, total HF widths, or the TALYS level scheme.
!
  use A0_talys_mod, only: dbl, sgl, numJ, numlev, numex, egaf_data, egafmodel, k0, Ztarget, Atarget, &
 & Ltarget, Ninclow, nin, path, nuc, flagastro, flaginitpop, flagcompang, flagrecoil, flagddx, flagracap, &
 & flagfission, flagpop, nfisbar, maxex, Nlast, parlev, nbranch, branchlevel, edis, jdis, conv, branchratio, tau, &
 & xsdirdisctot, xspreeqtot, xsgrtot, eninc, Einc, xsbinary, contrib, xscompcont, S, specmass, parskip, &
 & parZ, parN, Ex, deltaEx, enumhf, xspopnucP, xspopnuc, pop, D0, D0theo, D0global, egafestart, egafeend
  use A0_egaf_window_mod, only: egaf_window, egaf_weight, egaf_first_resonance
  use A0_talys_mod, only: feedexcl, binemis, flagspec, idchannel, xschannel, xsgamchannel, &
 & fxschannel, fxsgamchannel
  use A0_talys_mod, only: cleg, fourpi
  use egaf_mod, only: egaf_dp, egaf_data_type, egaf_ok, egaf_ready, egaf_level_pos, &
 & egafmatch, egafread, egafprimary, egaffeed, egafbranch, ieee_is_finite
  implicit none
  private
  public :: egaf_initialize, egaf_begin, egaf_record, egaf_finish, egaf_active, egaf_applied, &
 & egaf_continuum_widths, egaf_continuum_report, egaf_branch_ratio, egaf_write_primary, egaf_reset, egaf_check_capture
  public :: egaf_collect_primary, egaf_primary_moments, egaf_output_capture_primary
  logical :: export_ready=.false., export_fixed(0:numlev)=.false.
  real(dbl) :: export_xs(0:numlev)=0.d0, export_e0(0:numlev)=0.d0
  real(dbl) :: export_gamma0=0.d0, export_weight=0.d0
  logical :: egaf_active = .false., egaf_applied = .false., feeding = .false.
  integer :: egaf_diag_unit = 0
  integer :: nl = -1, m = -1, jm = -1
  real(dbl) :: emin = 0.d0, emax = 0.d0
  logical :: window_ready = .false., window_valid = .false.
  real(dbl) :: weight = 0.d0, capture = 0.d0, remaining = 0.d0
  real(dbl), allocatable :: p(:), secondary(:), lower(:), b(:,:), demand(:), actual(:), primxs(:)
  logical, allocatable :: fixed(:), adopt(:)
  real(dbl), allocatable :: flux(:,:,:,:,:)
contains
  subroutine egaf_reset
    export_ready=.false.
    export_xs=0.d0
    export_weight=0.d0
    egaf_active=.false.
    egaf_applied=.false.
    feeding=.false.
    if (allocated(flux)) deallocate(flux)
  end subroutine

  subroutine egaf_initialize
    character(len=512) :: filename, message
    character(len=3) :: masschar
    integer :: ierr, iu, ios
    egaf_applied = .false.
    egaf_active = .false.
    feeding = .false.
    egaf_data%loaded=.false.
    window_ready=.false.
    window_valid=.false.
    if (egafmodel == 0 .or. k0 /= 1) return
    if (egaf_diag_unit /= 0) close(egaf_diag_unit)
    open(newunit=egaf_diag_unit,file='EGAF.diag',status='replace',action='write')
    write(masschar,'(i3.3)') Atarget
    filename = trim(path)//'egaf/'//trim(nuc(Ztarget))//masschar//'.egaf'
    call egafread(trim(filename),Ztarget,Atarget,egaf_data,ierr,message)
    if (ierr /= egaf_ok) then
      write(egaf_diag_unit,'(a)') ' EGAF: '//trim(message)
      return
    endif
    if (egaf_data%status /= 1) write(egaf_diag_unit,'(a)') ' EGAF: database flagged for review; using TALYS.'
    open(newunit=iu,file='egaf_primary.out',status='replace',iostat=ios)
    if (ios==0) close(iu)
  end subroutine

  subroutine egaf_set_window
! Called at the first HF calculation, AFTER resonancepar and densitymatch.
! D0(0,0) belongs to the compound nucleus and is in eV; Er1 is target-keyed.
    real(dbl) :: spacing, er1
    integer :: ierr, ir
    character(len=80) :: source, dsource
    window_ready = .true.
    window_valid = .false.
    spacing = real(D0(0,0),dbl)
    dsource = 'adopted D0'
    if (.not.ieee_is_finite(spacing) .or. spacing <= 0.d0) then
      spacing = real(D0theo(0,0),dbl)
      dsource = 'calculated D0theo'
    endif
    if (.not.ieee_is_finite(spacing) .or. spacing <= 0.d0) then
      spacing = real(D0global(0,0),dbl)
      dsource = 'tabulated D0global'
    endif
    if (.not.ieee_is_finite(spacing) .or. spacing <= 0.d0) then
      spacing = 0.d0
      dsource = 'unavailable'
    endif
    call egaf_first_resonance(trim(path)//'egaf/first_resonance.dat',Ztarget,Atarget,er1,ir)
    if (ir == 2 .and. egafeend == 0.d0) then
      error stop 'TALYS: malformed or duplicate entry in EGAF first_resonance.dat'
      STOP 1
    endif
    call egaf_window(spacing,er1,egafestart,egafeend,emin,emax,source,ierr)
    write(egaf_diag_unit,'(a,es14.6,2a)') ' EGAF: D0 [eV]=',spacing,' source=',trim(dsource)
    write(egaf_diag_unit,'(a,es14.6)') ' EGAF: Er1 [eV] (0=unavailable)=',er1
    write(egaf_diag_unit,'(a,2es14.6,2a)') ' EGAF: transition limits [MeV]=',emin,emax,' source=',trim(source)
    write(*,'(a,2es14.6,2a)') ' EGAF: transition limits [MeV]=',emin,emax,' source=',trim(source)
    if (ierr == 2) then
      write(egaf_diag_unit,'(a)') ' EGAF: automatic end at/below thermal energy; specify egafeend explicitly.'
      write(*,'(a)') ' EGAF: automatic end at/below thermal energy; using TALYS. Set egafeend to override.'
      return
    endif
    if (ierr /= 0) then
      error stop 'TALYS: invalid EGAF transition interval; check egafestart and egafeend'
      STOP 1
    endif
    ! thermal.f90 copies the reference cascade shape to the lower-energy grid.
    ! That is valid for this prescription only if the reference is fully EGAF.
    if (Ninclow > 0) then
      if (real(eninc(1),dbl) < emax .and. real(eninc(Ninclow+1),dbl) > emin*(1.d0+1.d-6)) then
        write(egaf_diag_unit,'(a,es14.6)') ' EGAF: first HF energy above fade start: ',eninc(Ninclow+1)
        write(*,'(a)') ' EGAF: lower elow AND include a calculated energy at/below egafestart.'
        error stop 'TALYS: EGAF thermal extrapolation reference lies in/above the fade interval'
        STOP 1
      endif
    endif
    window_valid = .true.
  end subroutine egaf_set_window

  subroutine egaf_begin(jmax)
    integer, intent(in) :: jmax
    integer :: i,j,k,l,r,ierr,iu,ios,idx
    real(dbl) :: raw,scale
    character(len=512) :: filename
    character(len=3) :: masschar
    type(egaf_data_type) :: work
    logical :: exists, bad
    logical, allocatable :: complete(:)
    real(dbl), allocatable :: topology(:,:)
    egaf_active = .false.
    egaf_applied = .false.
    feeding = .false.
    capture = 0.d0
    if (allocated(flux)) deallocate(flux)
    if (allocated(p)) deallocate(p,secondary,lower,b,demand,actual,primxs,fixed,adopt)
    if (egafmodel == 0 .or. k0 /= 1 .or. .not. egaf_data%loaded) return
    if (egaf_data%z/=Ztarget.or.egaf_data%a/=Atarget) return
    if (egaf_data%status /= 1 .or. Ltarget /= 0 .or. flagastro .or. flaginitpop) return
    ! Compound angular distributions are supported; recoil, DDX and direct capture are not.
    if (flagracap) then
      if (nin==Ninclow+1) write(egaf_diag_unit,'(a)') &
 &      ' EGAF: direct capture mode not yet supported.'
      return
    endif
    if (flagfission .and. nfisbar(0,0) /= 0) then
      if (nin==Ninclow+1) write(egaf_diag_unit,'(a)') ' EGAF: competing fission not yet supported.'
      return
    endif
    if (xsdirdisctot(0) > 0. .or. xspreeqtot(0) > 0. .or. xsgrtot(0) > 0.) return
    if (.not.window_ready) call egaf_set_window
    if (.not.window_valid) return
    weight = egaf_weight(real(Einc,dbl),emin,emax)
    if (weight <= 0.d0) return
    m = maxex(0,0)
    nl = min(Nlast(0,0,0),m)
    jm = min(jmax,numJ)
    if (nl < 0 .or. jm < 0) return
    if (nl > numlev .or. m > numex) return
    if (any(jdis(0,0,0:nl)<0.) .or. any(jdis(0,0,0:nl)>=real(numJ+1,sgl))) return
    if (any(abs(parlev(0,0,0:nl))/=1)) return
    if (int(numJ+1,8)*3_8*int(m+1,8)*int(jm+1,8)*3_8 > 12000000_8) then
      write(egaf_diag_unit,'(a)') ' EGAF: HF workspace limit exceeded; using TALYS.'
      return
    endif
    call egafmatch(egaf_data,nl,real(edis(0,0,0:nl),egaf_dp),real(jdis(0,0,0:nl),egaf_dp), &
 & parlev(0,0,0:nl),ierr)
    if (ierr /= egaf_ok .or. .not. egaf_ready(egaf_data)) return
    allocate(p(0:nl),secondary(0:nl),lower(0:nl),b(0:nl,0:nl),demand(0:nl),actual(0:nl), &
 & primxs(0:nl),fixed(0:nl),adopt(0:nl),complete(0:nl),topology(0:nl,0:nl))
    p=0; secondary=0; lower=0; b=0; demand=0; actual=0; primxs=0; fixed=.false.; adopt=.false.; topology=0
    ! Missing ICC: use existing TALYS coefficients for known discrete branches.
    ! For primaries above 1 MeV only, approximate unknown ICC by zero.
    ! Other unknown ICCs are deliberately excluded from probability constraints.
    work=egaf_data
    do k=1,size(work%gamma)
      associate(g=>work%gamma(k))
        g%alpha_override=-1.d0
        if (g%primary == 1) then
          ! Binary photons have no separate primary conversion channel.
          if (g%alpha > 0.001_dbl) g%candidate=0
          if (g%alpha < 0.d0 .and. g%egamma >= 1.d0) g%alpha_override=0.d0
          cycle
        endif
        i=egaf_level_pos(egaf_data,g%initial)
        j=egaf_level_pos(egaf_data,g%final)
        if (i == 0 .or. j == 0) cycle
        l=egaf_data%level(i)%talys
        r=egaf_data%level(j)%talys
        if (l > 0 .and. l <= nl .and. r >= 0 .and. r < l) then
          do idx=1,nbranch(0,0,l)
            if (branchlevel(0,0,l,idx) /= r) cycle
            g%alpha_override=real(conv(0,0,l,idx),dbl)
            exit
          enddo
        endif
      end associate
    enddo
    call egafprimary(work,.false.,0.02_dbl,p,fixed,raw,scale,ierr)
    if (ierr /= egaf_ok) return
    if (scale < 1.d0) write(egaf_diag_unit,'(a,f12.6)') ' EGAF: small primary excess, downward scale=',scale
    if (egafmodel >= 2) then
      ! Unknown ICC=0 here gives a conservative photon-based lower bound.
      call egaffeed(work,.true.,p,fixed,secondary,lower,ierr)
      if (ierr /= egaf_ok) then
        secondary=0.d0
        write(egaf_diag_unit,'(a)') ' EGAF: inconsistent external feeding; primary constraints only.'
      endif
    endif
    ! Only a separately certified complete EGAF decay scheme can replace branching.
    ! The optional text file lists original EGAF level IDs, one per line.
    if (egafmodel >= 3) then
      complete=.false.
      write(masschar,'(i3.3)') Atarget
      filename=trim(path)//'egaf/'//trim(nuc(Ztarget))//masschar//'.complete'
      inquire(file=trim(filename),exist=exists)
      if (exists) then
        open(newunit=iu,file=trim(filename),status='old',action='read',iostat=ios)
        if (ios == 0) then
          bad=.false.
          do
            read(iu,*,iostat=ios) idx
            if (is_iostat_end(ios)) exit
            if (ios /= 0) then
              bad=.true.
              exit
            endif
            i=egaf_level_pos(egaf_data,idx)
            if (i == 0) cycle
            l=egaf_data%level(i)%talys
            if (l > 0 .and. l <= nl) complete(l)=.true.
          enddo
          close(iu)
          if (bad) complete=.false.
        endif
      endif
      do l=1,nl
        if (tau(0,0,l) /= 0. .or. nbranch(0,0,l) == 0) complete(l)=.false.
        do idx=1,nbranch(0,0,l)
          r=branchlevel(0,0,l,idx)
          if (r >= 0 .and. r < l) then
            topology(l,r)=topology(l,r)+real(branchratio(0,0,l,idx),dbl)
          else
            complete(l)=.false.
          endif
        enddo
      enddo
      call egafbranch(work,.false.,complete,b,adopt,ierr)
      if (ierr /= egaf_ok) adopt=.false.
      do l=1,nl
        if (.not. adopt(l)) cycle
        ! Do not change the existing topology or silently omit RIPL branches.
        if (any((b(l,:)>0.d0) .neqv. (topology(l,:)>0.d0))) adopt(l)=.false.
      enddo
    endif
    if (.not.any(fixed) .and. sum(secondary)<=0.d0 .and. .not.any(adopt)) return
    allocate(flux(0:numJ,-1:1,0:m,0:jm,-1:1),stat=ierr)
    if (ierr /= 0) return
    flux=0.d0
    egaf_active=.true.
  end subroutine

  subroutine egaf_record(jin,pin,jout,pout,nexout,xs)
    integer,intent(in) :: jin,pin,jout,pout,nexout
    real(dbl),intent(in) :: xs
    if (.not.egaf_active) return
    if (jin<0.or.jin>jm.or.jout<0.or.jout>numJ.or.nexout<0.or.nexout>m) then
      egaf_active=.false.
      return
    endif
    if (abs(pin)/=1.or.abs(pout)/=1.or..not.ieee_is_finite(xs).or.xs<0.d0) then
      egaf_active=.false.
      return
    endif
    flux(jout,pout,nexout,jin,pin)=flux(jout,pout,nexout,jin,pin)+xs
  end subroutine

  subroutine egaf_finish
    ! Iterative proportional fitting of WFC-corrected gamma exit flux.
    ! Rows: compound J/parity. Columns: observed destinations + all others.
    ! The total for each row and all non-gamma channels remain unchanged.
    integer :: n,j,pp,r,c,nr,nc,it,t,reason
    integer,allocatable :: group(:)
    real(dbl),allocatable :: mat(:,:),base(:,:),rt(:),ct(:),fac(:,:),newpop(:,:,:),oldpop(:,:,:)
    real(dbl) :: v,tot,err,limit,cut,unsafe,angscale
    logical,allocatable :: unbound(:)
    if (.not.egaf_active) then
      if (allocated(flux)) deallocate(flux)
      return
    endif
    egaf_active=.false.
    reason=0
    nr=2*(jm+1)
    nc=count(fixed)+1
    allocate(group(0:m),mat(nr,nc),base(nr,nc),rt(nr),ct(nc),fac(nr,nc), &
 & newpop(0:numJ,-1:1,0:m),oldpop(0:numJ,-1:1,0:m))
    group=nc
    c=0
    do n=0,nl
      if (.not.fixed(n)) cycle
      c=c+1
      group(n)=c
    enddo
    base=0.d0; oldpop=0.d0
    do j=0,jm
      do pp=-1,1,2
        r=2*j+(pp+3)/2
        do n=0,m
          base(r,group(n))=base(r,group(n))+sum(flux(:,:,n,j,pp))
          oldpop(:,:,n)=oldpop(:,:,n)+flux(:,:,n,j,pp)
        enddo
      enddo
    enddo
    rt=sum(base,dim=2)
    capture=sum(rt)
    reason=1
    if (.not.ieee_is_finite(capture)) goto 900
    reason=2
    if (capture<=0.d0 .or. any(base<0.d0)) goto 900
    ! If a populated gamma exit is above ANY open particle threshold, the
    ! first gamma cross section is not necessarily the capture cross section.
    ! Also require it to match the actual pre-binary compound population.
    limit=huge(1.d0)
    do t=1,6
      if (.not.parskip(t)) limit=min(limit,S(0,0,t))
    enddo
    allocate(unbound(0:m))
    unsafe=0.d0
    do n=0,m
      cut=Ex(n,0,0)
      if (n>nl) cut=cut+0.5_dbl*deltaEx(n,0,0)
      unbound(n)=cut>=limit
      if (unbound(n)) unsafe=unsafe+sum(oldpop(:,:,n))
    enddo
    ! A bin can straddle Sn by the tiny incident energy.  Permit at most
    ! 1% potentially non-capture flux, and check again after reweighting.
    write(egaf_diag_unit,'(a,i0,a,i0,a,es12.5)') ' EGAF: Nlast=',nl,' constrained=',count(fixed),' sum p=',sum(p)
    write(egaf_diag_unit,'(a,es12.5,a,es12.5)') ' EGAF: first gamma flux [mb]=',capture,' xsbinary(0)=',xsbinary(0)
    write(egaf_diag_unit,'(a,es12.5,a,es12.5)') ' EGAF: minimum separation [MeV]=',limit,' unsafe fraction=',unsafe/capture
    do t=1,6
      if (.not.parskip(t)) write(egaf_diag_unit,'(a,i0,a,es12.5)') ' EGAF: particle type=',t,' S [MeV]=',S(0,0,t)
    enddo
    do n=0,m
      if (.not.unbound(n)) cycle
      v=sum(oldpop(:,:,n))
      if (v<=0.d0) cycle
      write(egaf_diag_unit,'(a,i0,3(a,es12.5))') ' EGAF: unbound bin=',n,' Ex=',Ex(n,0,0), &
 &      ' dEx=',deltaEx(n,0,0),' flux/capture=',v/capture
    enddo
    reason=3
    if (unsafe>1.d-2*capture) goto 900
    reason=4
    if (abs(capture-real(xsbinary(0),dbl))>1.d-5*capture) goto 900
    reason=5
    v=maxval(abs(oldpop-pop(0,0)%xspop(:,:,0:m)))/capture
    write(egaf_diag_unit,'(a,es12.5)') ' EGAF: population mismatch/capture=',v
    if (maxval(abs(oldpop-pop(0,0)%xspop(:,:,0:m)))>1.d-5*capture) goto 900
    ct=sum(base,dim=1)
    do n=0,nl
      if (.not.fixed(n)) cycle
      c=group(n)
      ct(c)=(1.d0-weight)*ct(c)+weight*capture*p(n)
    enddo
    ct(nc)=capture-sum(ct(1:nc-1))
    write(egaf_diag_unit,'(a)') ' EGAF: level     Ex [MeV]      HF yield      requested yield'
    do n=0,nl
      if (.not.fixed(n)) cycle
      c=group(n)
      write(egaf_diag_unit,'(i12,3es16.7)') n,edis(0,0,n),sum(base(:,c))/capture,ct(c)/capture
    enddo
    reason=6
    if (ct(nc)<-1.d-12*capture) goto 900
    ct(nc)=max(0.d0,ct(nc))
    mat=base/capture; rt=rt/capture; ct=ct/capture
    do it=1,10000
      do c=1,nc
        tot=sum(mat(:,c))
        if (ct(c)<=0.d0) then
          mat(:,c)=0.d0
        else if (tot>0.d0) then
          mat(:,c)=mat(:,c)*(ct(c)/tot)
        else
          reason=7
          write(egaf_diag_unit,'(a,i0,a,es12.5)') ' EGAF: inaccessible destination group=',c,' target fraction=',ct(c)
          do n=0,nl
            if (fixed(n).and.group(n)==c) write(egaf_diag_unit,'(a,i0,a,es12.5)') ' EGAF: level=',n,' Ex=',edis(0,0,n)
          enddo
          goto 900
        endif
      enddo
      do r=1,nr
        tot=sum(mat(r,:))
        if (rt(r)<=0.d0) then
          mat(r,:)=0.d0
        else if (tot>0.d0) then
          mat(r,:)=mat(r,:)*(rt(r)/tot)
        else
          reason=8
          write(egaf_diag_unit,'(a,i0,a,es12.5)') ' EGAF: inaccessible initial spin/parity row=',r,' target fraction=',rt(r)
          goto 900
        endif
      enddo
      err=max(maxval(abs(sum(mat,dim=1)-ct)),maxval(abs(sum(mat,dim=2)-rt)))
      if (err<=1.d-10) exit
    enddo
    reason=9
    if (it>10000) then
      write(egaf_diag_unit,'(a,es12.5)') ' EGAF: final IPF residual=',err
      goto 900
    endif
    fac=0.d0
    do r=1,nr
      do c=1,nc
        if (base(r,c)>0.d0) fac(r,c)=mat(r,c)*capture/base(r,c)
      enddo
    enddo
    newpop=0.d0
    do j=0,jm
      do pp=-1,1,2
        r=2*j+(pp+3)/2
        do n=0,m
          newpop(:,:,n)=newpop(:,:,n)+flux(:,:,n,j,pp)*fac(r,group(n))
        enddo
      enddo
    enddo
    reason=11
    if (abs(sum(newpop)-capture)>1.d-8*capture) goto 900
    unsafe=0.d0
    do n=0,m
      if (unbound(n)) unsafe=unsafe+sum(newpop(:,:,n))
    enddo
    reason=10
    if (unsafe>1.d-2*capture) then
      write(egaf_diag_unit,'(a,es12.5)') ' EGAF: post-fit unsafe fraction=',unsafe/capture
      goto 900
    endif
    pop(0,0)%xspop(:,:,0:m)=newpop
    do n=0,m
      v=sum(newpop(:,:,n))
      pop(0,0)%xspopex(n)=v
      if (n>nl) contrib(0,n)=real(v,sgl)
      if (flagpop) then
        do pp=-1,1,2
          pop(0,0)%xspopexP(n,pp)=sum(newpop(:,pp,n))
          xspopnucP(pp,0,0)=xspopnucP(pp,0,0)+sum(newpop(:,pp,n))-sum(oldpop(:,pp,n))
        enddo
      endif
      if (n<=nl) primxs(n)=v
    enddo
    xscompcont(0)=real(sum(newpop(:,:,nl+1:m)),sgl)
    remaining=real(xscompcont(0),dbl)
    demand=weight*capture*secondary
    actual=0.d0
    feeding=egafmodel>=2.and.sum(demand)>0.d0.and.sum(demand)<=remaining+1.d-8*capture
    if (sum(demand)>0.d0.and..not.feeding) write(egaf_diag_unit,'(a)') ' EGAF: secondary demand exceeds available continuum flux.'
    ! Keep particle Legendre coefficients unchanged. For primary photons,
    ! normalize c0 to the corrected HF flux and blend the original angular
    ! shape toward isotropy using the same EGAF weight as the flux fit.
    ! At full thermal weight all higher photon moments vanish; as weight
    ! tends to zero, the original HF angular shape is recovered.
    ! Only execute after all checks have passed; rejected fits change nothing.
    if (flagcompang) then
      do n=0,nl
        v=primxs(n)/real(fourpi,dbl)
        if (weight<1.d0.and.cleg(0,n,0)>0..and.v>0.d0) then
          angscale=(1.d0-weight)*v/real(cleg(0,n,0),dbl)
          cleg(0,n,1:)=real(real(cleg(0,n,1:),dbl)*angscale,sgl)
        else
          cleg(0,n,1:)=0.
        endif
        cleg(0,n,0)=real(v,sgl)
      enddo
    endif
    egaf_applied=.true.
    call egaf_write_primary(real(Einc,dbl),1.d0)
    if (unsafe>0.d0) write(egaf_diag_unit,'(a,es12.5)') ' EGAF: potentially non-capture gamma fraction=',unsafe/capture
    write(egaf_diag_unit,'(a,es12.5,a,f10.6,a,i0)') ' EGAF: Einc=',Einc,' weight=',weight,' constrained primaries=',count(fixed)
    deallocate(flux)
    return
900 continue
    write(egaf_diag_unit,'(a,i0)') ' EGAF: rejection reason code=',reason
    select case(reason)
    case(1); write(egaf_diag_unit,'(a)') ' EGAF: nonfinite capture flux'
    case(2); write(egaf_diag_unit,'(a)') ' EGAF: zero/negative flux'
    case(3); write(egaf_diag_unit,'(a)') ' EGAF: original HF flux above particle threshold exceeds 1 percent'
    case(4); write(egaf_diag_unit,'(a)') ' EGAF: mismatch with xsbinary(0)'
    case(5); write(egaf_diag_unit,'(a)') ' EGAF: mismatch with initial population'
    case(6); write(egaf_diag_unit,'(a)') ' EGAF: negative remaining primary probability'
    case(7); write(egaf_diag_unit,'(a)') ' EGAF: zero HF support for measured destination'
    case(8); write(egaf_diag_unit,'(a)') ' EGAF: zero support for initial spin/parity row'
    case(9); write(egaf_diag_unit,'(a)') ' EGAF: IPF iteration did not converge'
    case(10); write(egaf_diag_unit,'(a)') ' EGAF: adjusted HF flux above particle threshold exceeds 1 percent'
    case(11); write(egaf_diag_unit,'(a)') ' EGAF: adjusted total gamma flux not conserved'
    end select
    write(egaf_diag_unit,'(a,es12.5)') ' EGAF: primary HF constraints infeasible or not capture-only; using TALYS at E=',Einc
    deallocate(flux)
  end subroutine

  subroutine egaf_continuum_widths(z,n,nex,nmax,feed)
    ! Reweight existing continuum-to-discrete widths, keeping their sum
    ! and hence denomhf and continuum-to-continuum competition unchanged.
    ! Online lower-bound allocation: inaccessible destinations are not opened.
    ! Residual unmet demand is reported, not silently imposed.
    integer,intent(in) :: z,n,nex,nmax
    real(dbl),intent(in) :: feed
    integer :: i,j,pp,k
    real(dbl) :: w(0:numlev),q(0:numlev),tot,exitxs,frac,ss
    if (.not.egaf_applied.or..not.feeding.or.z/=0.or.n/=0) return
    if (nex<=nl.or.feed<=0.d0.or.remaining<=0.d0.or.nl==0) return
    k=min(nl,nmax)
    if (k<0) return
    w=0.d0; q=0.d0
    do i=0,k
      j=int(jdis(0,0,i)); pp=parlev(0,0,i)
      w(i)=max(0.d0,enumhf(j,pp,0,i))
    enddo
    tot=sum(w(0:k))
    if (tot<=0.d0) return
    exitxs=feed*tot
    frac=min(1.d0,exitxs/remaining)
    do i=0,k
      if (w(i)>0.d0) q(i)=demand(i)*frac
    enddo
    ss=sum(q(0:k))
    if (ss>exitxs) q=q*(exitxs/ss)
    q(0:k)=q(0:k)+max(0.d0,exitxs-sum(q(0:k)))*w(0:k)/tot
    do i=0,k
      j=int(jdis(0,0,i)); pp=parlev(0,0,i)
      enumhf(j,pp,0,i)=q(i)/feed
      actual(i)=actual(i)+q(i)
      demand(i)=max(0.d0,demand(i)-q(i))
    enddo
    remaining=max(0.d0,remaining-exitxs)
  end subroutine

  subroutine egaf_check_capture(z,n)
    integer,intent(in)::z,n
    if (.not.egaf_applied.or.z/=0.or.n/=0.or.capture<=0.d0) return
    if (abs(xspopnuc(0,0)-capture)>1.d-3*capture) &
 &    write(egaf_diag_unit,'(a,es12.5)') ' EGAF: warning, final capture/primary gamma flux = ',xspopnuc(0,0)/capture
  end subroutine

  subroutine egaf_continuum_report(z,n)
    integer,intent(in)::z,n
    if (.not.egaf_applied.or..not.feeding.or.z/=0.or.n/=0) return
    write(egaf_diag_unit,'(a,es12.5,a,es12.5)') ' EGAF: unmet secondary lower bound (mb)=',sum(demand), &
 & ' remaining crossing budget (mb)=',remaining
  end subroutine

  real(dbl) function egaf_branch_ratio(z,n,i,ib) result(ratio)
    integer,intent(in)::z,n,i,ib
    integer :: k,l
    real(dbl) :: old,tot
    old=real(branchratio(z,n,i,ib),dbl)
    ratio=old
    if (.not.egaf_applied.or.egafmodel<3.or.z/=0.or.n/=0) return
    if (i<1.or.i>nl) return
    if (.not.adopt(i)) return
    k=branchlevel(z,n,i,ib)
    tot=0.d0
    do l=1,nbranch(z,n,i)
      if (branchlevel(z,n,i,l)==k) tot=tot+real(branchratio(z,n,i,l),dbl)
    enddo
    if (tot>0.d0) ratio=(1.d0-weight)*old+weight*b(i,k)*old/tot
  end function

  subroutine egaf_write_primary(energy,scale)
    ! Diagnostic output, not yet a TEFAL input format.  Photon energies are
    ! calculated from the TALYS level scheme; EGAF measured Eg is in database.
    real(dbl),intent(in)::energy,scale
    integer :: i,iu,ios
    real(dbl) :: e
    if (.not.egaf_applied.or.scale<0.d0) return
    open(newunit=iu,file='egaf_primary.out',status='unknown',position='append',iostat=ios)
    if (ios/=0) return
    write(iu,'(a,es16.8)') '# Incident energy [MeV] ',energy
    write(iu,'(a)') '# level   Eg_approx[MeV]   primary_flux[mb]   yield_per_capture   constrained'
    do i=0,nl
      if (primxs(i)<=0.d0.and..not.fixed(i)) cycle
      e=S(0,0,1)+energy*specmass(parZ(1),parN(1),1)-real(edis(0,0,i),dbl)
      write(iu,'(i7,3es20.10,2x,l1)') i,e,primxs(i)*scale,primxs(i)/capture,fixed(i)
    enddo
    close(iu)
  end subroutine
  subroutine egaf_collect_primary(idc)
    ! The binary gamma feeding of a particle-bound discrete state belongs
    ! wholly to capture. binemission already excludes these discrete lines
    ! from binemis; never subtract them from the exclusive continuum again.
    integer, intent(in) :: idc
    integer :: i,t,last,entrance
    real(dbl) :: limit,fluxi,tol
    export_ready=.false.
    export_xs=0.d0
    export_e0=0.d0
    export_fixed=.false.
    export_weight=0.d0
    export_gamma0=0.d0
    if (egafmodel==0.or.k0/=1.or.Ltarget/=0.or.flagastro.or.flaginitpop) return
    if (flagfission.and.nfisbar(0,0)/=0) return
    if (idchannel(idc)/=0.or..not.allocated(feedexcl)) return
    if (xschannel(idc)<=0..or.xsgamchannel(idc)<=0.) return
    last=min(numlev,Nlast(0,0,0),maxex(0,0))
    entrance=maxex(0,0)+1
    limit=huge(1.d0)
    do t=1,6
      if (.not.parskip(t)) limit=min(limit,real(S(0,0,t),dbl))
    enddo
    export_gamma0=real(xsgamchannel(idc),dbl)
    if (egaf_applied) export_weight=weight
    do i=0,last
      fluxi=real(feedexcl(0,0,0,entrance,i),dbl)
      if (.not.ieee_is_finite(fluxi).or.fluxi<0.d0) then
        write(*,'(a)') ' EGAF: invalid binary feeding; primary export unavailable.'
        return
      endif
      if (fluxi==0.d0) cycle
      if (real(edis(0,0,i),dbl)>=limit) cycle
      ! Safeguard against future changes to the discrete/continuum split.
      if (flagspec) then
        if (any(binemis(0,i,:)/=0.)) then
          write(*,'(a,i0)') ' EGAF: discrete primary already in binary spectrum; export refused, level=',i
          return
        endif
      endif
      export_e0(i)=real(S(0,0,1),dbl)-real(edis(0,0,i),dbl)
      if (export_e0(i)<=0.d0) cycle
      export_xs(i)=fluxi
      if (egaf_applied.and.allocated(fixed)) then
        if (i<=ubound(fixed,1)) export_fixed(i)=fixed(i)
      endif
    enddo
    tol=1.d-5*max(real(xschannel(idc),dbl),export_gamma0)
    if (sum(export_xs)>real(xschannel(idc),dbl)+tol.or.sum(export_xs)>export_gamma0+tol) then
      write(*,'(a)') ' EGAF: primary export exceeds capture or gamma cross section; export refused.'
      return
    endif
    export_ready=.true.
  end subroutine egaf_collect_primary

  subroutine egaf_primary_moments(emissum,energy_sum)
    ! The exclusive spectrum contains continuum only, so include the missing
    ! discrete primaries when evaluating its integrated check and mean energy.
    real(sgl), intent(inout) :: emissum,energy_sum
    real(dbl) :: shift
    if (.not.export_ready) return
    shift=real(Einc,dbl)*specmass(parZ(1),parN(1),1)
    emissum=emissum+real(sum(export_xs),sgl)
    energy_sum=energy_sum+real(sum(export_xs*(export_e0+shift)),sgl)
  end subroutine egaf_primary_moments

  subroutine egaf_output_capture_primary(idc)
    ! Called before channelsout consumes/clears the extrapolated cross sections.
    ! Use the same gamma normalization as the standard exclusive photon data.
    integer, intent(in) :: idc
    integer :: iu,ios,nen
    logical :: exists
    if (egafmodel==0.or.k0/=1.or.idchannel(idc)/=0) return
    inquire(file='xs000000.pri',exist=exists)
    if (nin==Ninclow+1.or..not.exists) then
      open(newunit=iu,file='xs000000.pri',status='replace',action='write',iostat=ios)
      if (ios/=0) then
        write(*,'(a)') ' EGAF: cannot create xs000000.pri.'
        return
      endif
      write(iu,'(a)') '# TALYS_CAPTURE_PRIMARY 1'
      write(iu,'(a,3(1x,i0))') '# target_Z target_A egafmodel:',Ztarget,Atarget,egafmodel
      write(iu,'(a)') '# E[MeV] Nlines capture[mb] gamma_total[mb] source_E[MeV] source_weight available'
      write(iu,'(a)') '# level E0[MeV] Egamma[MeV] xs[mb] photons_per_capture constrained'
      write(iu,'(a)') '# E0 is the zero-incident-energy line energy (recoil neglected); primary LP=2.'
      if (nin==Ninclow+1) then
        do nen=1,Ninclow
          call egaf_primary_block(iu,real(eninc(nen),dbl),real(fxschannel(nen,idc),dbl), &
 &          real(fxsgamchannel(nen,idc),dbl))
        enddo
      endif
    else
      open(newunit=iu,file='xs000000.pri',status='old',position='append',action='write',iostat=ios)
      if (ios/=0) then
        write(*,'(a)') ' EGAF: cannot append xs000000.pri.'
        return
      endif
    endif
    call egaf_primary_block(iu,real(Einc,dbl),real(xschannel(idc),dbl),real(xsgamchannel(idc),dbl))
    close(iu)
  end subroutine egaf_output_capture_primary

  subroutine egaf_primary_block(iu,energy,sigcap,siggam)
    integer, intent(in) :: iu
    real(dbl), intent(in) :: energy,sigcap,siggam
    integer :: i,nlines
    real(dbl) :: scale,shift,xs
    logical :: valid
    valid=export_ready.and.sigcap>0.d0.and.siggam>0.d0.and.export_gamma0>0.d0
    nlines=0
    scale=0.d0
    if (valid) then
      scale=siggam/export_gamma0
      if (sum(export_xs)*scale>sigcap+1.d-5*sigcap) valid=.false.
      if (valid) nlines=count(export_xs>0.d0)
    endif
    write(iu,'(a)') '# incident'
    write(iu,'(es22.13,1x,i6,4(1x,es22.13),1x,l1)') &
 &    energy,nlines,sigcap,siggam,real(Einc,dbl),export_weight,valid
    if (.not.valid) return
    shift=energy*specmass(parZ(1),parN(1),1)
    do i=0,numlev
      if (export_xs(i)<=0.d0) cycle
      xs=export_xs(i)*scale
      write(iu,'(i6,4(1x,es22.13),1x,l1)') i,export_e0(i),export_e0(i)+shift,xs,xs/sigcap,export_fixed(i)
    enddo
  end subroutine egaf_primary_block
end module A1_egaf_interface_mod
