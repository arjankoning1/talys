subroutine egaffeed(data, assume_zero_alpha, p, fixed, secondary, lower, ierr)
!
! Lower bounds on external feeding to the active discrete scheme.
! Secondary feeding counts only transitions crossing the excitation cutoff.
! Primary feeding is supplied by egafprimary, never summed a second time.
! Unmatched levels BELOW or ambiguous at the cutoff are deliberately omitted.
! These constraints are unconditional per radiative capture, not per
! continuum decay. No population is injected by this routine.
!
  use egaf_mod, only: egaf_data_type, egaf_dp, egaf_ready, egaf_level_pos, egaf_probability, &
 &                    egaf_ok, egaf_bad, egaf_review, egaf_inconsistent, egaf_above, ieee_is_finite
  implicit none
  type(egaf_data_type), intent(in) :: data
  logical, intent(in) :: assume_zero_alpha
  real(egaf_dp), intent(in) :: p(0:)
  logical, intent(in) :: fixed(0:)
  real(egaf_dp), intent(out) :: secondary(0:), lower(0:)
  integer, intent(out) :: ierr
  integer :: k, i, j, m, n
  real(egaf_dp) :: q
  logical :: usable

  secondary = 0._egaf_dp
  lower = 0._egaf_dp
  ierr = egaf_bad
  if (.not. data%loaded .or. .not. data%matched) return
  ierr = egaf_review
  if (.not. egaf_ready(data)) return
  ierr = egaf_bad
  n = data%nlast
  if (min(ubound(p,1),ubound(fixed,1),ubound(secondary,1),ubound(lower,1)) < n) return
  if (.not. all(ieee_is_finite(p(0:n)))) return
  if (any(p(0:n) < 0._egaf_dp)) return
  if (any((p(0:n) > 0._egaf_dp) .and. .not. fixed(0:n))) return
  do k = 1, size(data%gamma)
    associate(g => data%gamma(k))
      if (g%primary /= 0) cycle
      i = egaf_level_pos(data,g%initial)
      j = egaf_level_pos(data,g%final)
      if (i == 0 .or. j == 0) cycle
      if (data%level(i)%talys /= egaf_above) cycle
      m = data%level(j)%talys
      if (m < 0 .or. m > n) cycle
      call egaf_probability(g, assume_zero_alpha, q, usable)
      if (.not. usable) cycle
      secondary(m) = secondary(m)+q
    end associate
  enddo
  lower(0:n) = p(0:n)+secondary(0:n)
  ! With monotonic gamma decay, each capture crosses the boundary at most once.
  if (sum(lower(0:n)) > 1._egaf_dp+1.e-12_egaf_dp) then
    ierr = egaf_inconsistent
    ! Retain diagnostic values but DO NOT use on nonzero ierr.
    return
  endif
  ierr = egaf_ok
end subroutine egaffeed
