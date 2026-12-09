subroutine egafread(filename, z, a, data, ierr, message)
!
! Read converter format 2, including all raw spin and intensity records.
! A REVIEW nuclide is readable but not eligible for automatic constraints.
!
  use egaf_mod, only: egaf_data_type, egaf_level_pos, egaf_ok, egaf_missing, egaf_bad, ieee_is_finite
  use iso_fortran_env, only: iostat_end
  implicit none
  character(len=*), intent(in) :: filename
  integer, intent(in) :: z, a
  type(egaf_data_type), intent(out) :: data
  integer, intent(out) :: ierr
  character(len=*), intent(out) :: message
  character(len=4096) :: line
  character(len=100) :: stage
  integer :: u, ios, nl, ng, k, j, ns, ni, lid, gid, sid, iid, np, nsec, k2
  logical :: exists

  ierr = egaf_missing
  message = 'EGAF file not found: '//trim(filename)
  inquire(file=filename, exist=exists)
  if (.not. exists) return
  ierr = egaf_bad
  open(newunit=u, file=filename, status='old', action='read', iostat=ios)
  if (ios /= 0) then
    message = 'Cannot open EGAF file: '//trim(filename)
    return
  endif
  stage = 'format version'
  read(u,'(a)',iostat=ios) line
  if (ios /= 0) goto 900
  if (trim(adjustl(line)) /= '# EGAF_TALYS 2') goto 900
  stage = 'target header'
  call next_record()
  if (ios /= 0) goto 900
  read(line,*,iostat=ios) data%z, data%a, data%zres, data%ares, data%status, nl, ng, data%nprimary, data%nsecondary
  if (ios /= 0) goto 900
  if (data%z /= z .or. data%a /= a .or. data%zres /= z .or. data%ares /= a+1) goto 900
  if (z < 1 .or. a < z .or. data%status < 0 .or. data%status > 1) goto 900
  if (nl < 1 .or. nl > 100000 .or. ng < 0 .or. ng > 1000000) goto 900
  if (data%nprimary < 0 .or. data%nsecondary < 0 .or. data%nprimary + data%nsecondary > ng) goto 900
  stage = 'normalization'
  call next_record()
  if (ios /= 0) goto 900
  read(line,*,iostat=ios) data%ethermal, data%sname, data%dsname, data%snegaf, data%dsnegaf, &
 &                        data%xscap, data%dxscap, data%multiplier, data%dmultiplier
  if (ios /= 0) goto 900
  if (.not. all(ieee_is_finite([data%ethermal,data%sname,data%dsname,data%snegaf,data%dsnegaf, &
 &                            data%xscap,data%dxscap,data%multiplier,data%dmultiplier]))) goto 900
  if (data%ethermal <= 0) goto 900
  if (data%status == 1 .and. data%xscap <= 0) goto 900
  allocate(data%level(nl), data%gamma(ng), stat=ios)
  if (ios /= 0) goto 900
  stage = 'levels'
  do k = 1, nl
    call next_record()
    if (ios /= 0) goto 900
    associate(l => data%level(k))
      read(line,*,iostat=ios) l%id, l%capture, l%energy, l%denergy, l%lifetime_flag, l%half_life, l%dhalf_life, ns
      if (ios /= 0) goto 900
      if (l%id < 0 .or. ns < 0 .or. ns > 1000) goto 900
      if (.not. all(ieee_is_finite([l%energy,l%denergy,l%half_life,l%dhalf_life]))) goto 900
      do j = 1, k-1
        if (data%level(j)%id == l%id) goto 900
      enddo
      allocate(l%spins(ns),stat=ios)
      if (ios /= 0) goto 900
    end associate
  enddo
  stage = 'spin assignments'
  do k = 1, nl
    do j = 1, size(data%level(k)%spins)
      call next_record()
      if (ios /= 0) goto 900
      associate(s => data%level(k)%spins(j))
        read(line,*,iostat=ios) lid, sid, s%spin, s%parity, s%jtent, s%ptent, s%jlimit, s%limits
        if (ios /= 0) goto 900
        if (lid /= data%level(k)%id .or. sid /= j) goto 900
        if (.not. ieee_is_finite(s%spin) .or. abs(s%parity) > 1) goto 900
        s%id = sid
      end associate
    enddo
  enddo
  stage = 'gamma transitions'
  np = 0
  nsec = 0
  do k = 1, ng
    call next_record()
    if (ios /= 0) goto 900
    associate(g => data%gamma(k))
      read(line,*,iostat=ios) g%id, g%primary, g%candidate, g%initial, g%final, g%ei, g%ej, g%egamma, &
 &      g%degamma, g%xs, g%dxs, g%yield, g%dyield, g%alpha, g%dalpha, g%mult, g%mtent, g%massumed, g%mix, g%dmix, ni
      if (ios /= 0) goto 900
      if (g%id /= k .or. ni < 0 .or. ni > 1000) goto 900
      if (g%primary < -1 .or. g%primary > 1 .or. g%candidate < 0 .or. g%candidate > 1) goto 900
      if (.not. all(ieee_is_finite([g%ei,g%ej,g%egamma,g%degamma,g%xs,g%dxs,g%yield,g%dyield, &
 &                                 g%alpha,g%dalpha,g%mix,g%dmix]))) goto 900
      if (g%primary == 1) np = np+1
      if (g%primary == 0) nsec = nsec+1
      ! Unplaced lines remain readable, but cannot enter HF constraints.
      if (g%candidate == 1) then
        j = egaf_level_pos(data,g%initial)
        k2 = egaf_level_pos(data,g%final)
        if (j == 0 .or. k2 == 0 .or. j == k2 .or. ni /= 1) goto 900
        if (data%level(j)%energy <= data%level(k2)%energy) goto 900
      endif
      allocate(g%intensities(ni),stat=ios)
      if (ios /= 0) goto 900
    end associate
  enddo
  if (np /= data%nprimary .or. nsec /= data%nsecondary) goto 900
  stage = 'intensity records'
  do k = 1, ng
    do j = 1, size(data%gamma(k)%intensities)
      call next_record()
      if (ios /= 0) goto 900
      associate(r => data%gamma(k)%intensities(j))
        read(line,*,iostat=ios) gid, iid, r%xs_elem, r%dxs_elem, r%xs_iso, r%dxs_iso, r%yield, r%dyield
        if (ios /= 0) goto 900
        if (gid /= data%gamma(k)%id .or. iid /= j) goto 900
        if (.not. all(ieee_is_finite([r%xs_elem,r%dxs_elem,r%xs_iso,r%dxs_iso,r%yield,r%dyield]))) goto 900
        r%id = iid
      end associate
    enddo
  enddo
  stage = 'end of file'
  ! Require the version-2 END marker and reject extra data records.
  do
    read(u,'(a)',iostat=ios) line
    if (ios /= 0) goto 900
    line = adjustl(line)
    if (trim(line) == '# END') exit
    if (len_trim(line) > 0 .and. line(1:1) /= '#') goto 900
  enddo
  call next_record()
  if (ios /= iostat_end) goto 900
  close(u)
  data%loaded = .true.
  ierr = egaf_ok
  message = ''
  return
900 continue
  close(u)
  data%loaded = .false.
  message = 'Invalid EGAF '//trim(stage)//' in '//trim(filename)
contains
  subroutine next_record()
    do
      read(u,'(a)',iostat=ios) line
      if (ios /= 0) return
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
      return
    enddo
  end subroutine next_record
end subroutine egafread
