subroutine egafmatch(data, nlast, edis, jdis, parlev, ierr, spin_firm, parity_firm, etol, emax)
!
! Match to the actual active TALYS discrete scheme (ground state = 0).
! Do not add a capture level or promote EGAF levels into the discrete region.
! Reject ambiguous energy/spin matches and collisions conservatively.
!
  use egaf_mod, only: egaf_data_type, egaf_dp, egaf_ok, egaf_bad, egaf_unmatched, &
 &                    egaf_ambiguous, egaf_capture, egaf_above, ieee_is_finite
  implicit none
  type(egaf_data_type), intent(inout) :: data
  integer, intent(in) :: nlast
  real(egaf_dp), intent(in) :: edis(0:), jdis(0:)
  integer, intent(in) :: parlev(0:)
  integer, intent(out) :: ierr
  logical, optional, intent(in) :: spin_firm(0:), parity_firm(0:)
  real(egaf_dp), optional, intent(in) :: etol, emax
  real(egaf_dp) :: base, maximum, tol, e
  integer :: k, j, m, found, nt, s
  integer, allocatable :: hits(:)
  logical :: compatible, checkj, checkp, jok, pok

  ierr = egaf_bad
  data%matched = .false.
  data%nlast = -1
  if (.not. data%loaded) return
  data%level%talys = egaf_unmatched
  if (nlast < 0 .or. min(ubound(edis,1),ubound(jdis,1),ubound(parlev,1)) < nlast) return
  if (present(spin_firm)) then
    if (ubound(spin_firm,1) < nlast) return
  endif
  if (present(parity_firm)) then
    if (ubound(parity_firm,1) < nlast) return
  endif
  if (.not. all(ieee_is_finite(edis(0:nlast)))) return
  if (.not. all(ieee_is_finite(jdis(0:nlast)))) return
  if (any(edis(0:nlast) < 0._egaf_dp)) return
  if (any(edis(1:nlast) < edis(0:nlast-1))) return
  base = 0.001_egaf_dp
  maximum = 0.005_egaf_dp
  if (present(etol)) base = etol
  if (present(emax)) maximum = emax
  if (.not. ieee_is_finite(base) .or. .not. ieee_is_finite(maximum)) return
  if (base <= 0._egaf_dp .or. maximum < base) return
  if (abs(edis(0)) > base) return
  allocate(hits(0:nlast))
  hits = 0
  data%cutoff = edis(nlast)
  do k = 1, size(data%level)
    associate(l => data%level(k))
      if (l%capture == 1) then
        l%talys = egaf_capture
        cycle
      endif
      e = l%energy
      if (e < 0._egaf_dp) cycle
      tol = min(maximum,max(base,3._egaf_dp*max(0._egaf_dp,l%denergy)))
      if (e > data%cutoff+tol) then
        l%talys = egaf_above
        cycle
      endif
      ! Ground state has unique physical identity, even with conflicting J/pi.
      if (l%id == 0 .and. abs(e) <= 1.e-10_egaf_dp) then
        l%talys = 0
        hits(0) = hits(0)+1
        cycle
      endif
      found = egaf_unmatched
      nt = 0
      do j = 1, nlast
        if (abs(edis(j)-e) > tol) cycle
        checkj = jdis(j) >= 0._egaf_dp
        checkp = abs(parlev(j)) == 1
        if (present(spin_firm)) checkj = checkj .and. spin_firm(j)
        if (present(parity_firm)) checkp = checkp .and. parity_firm(j)
        compatible = size(l%spins) == 0
        do s = 1, size(l%spins)
          associate(sp => l%spins(s))
            ! Each J/pi alternative must be internally compatible. Tentative,
            ! absent and limit-valued assignments are not hard constraints.
            jok = .true.
            pok = .true.
            if (checkj .and. sp%spin >= 0._egaf_dp .and. sp%jtent == 0 .and. sp%jlimit == 0) &
 &            jok = abs(jdis(j)-sp%spin) < 1.e-4_egaf_dp
            if (checkp .and. abs(sp%parity) == 1 .and. sp%ptent == 0) pok = parlev(j) == sp%parity
            if (jok .and. pok) compatible = .true.
          end associate
        enddo
        if (.not. compatible) cycle
        nt = nt+1
        found = j
      enddo
      if (nt == 1) then
        l%talys = found
        hits(found) = hits(found)+1
      else if (nt > 1) then
        l%talys = egaf_ambiguous
      endif
    end associate
  enddo
  ! Never silently merge two distinct experimental levels into one TALYS state.
  do k = 1, size(data%level)
    m = data%level(k)%talys
    if (m < 0) cycle
    if (hits(m) > 1) data%level(k)%talys = egaf_ambiguous
  enddo
  data%nlast = nlast
  data%matched = .true.
  ierr = egaf_ok
end subroutine egafmatch
