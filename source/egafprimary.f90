subroutine egafprimary(data, assume_zero_alpha, excess_tol, p, fixed, rawsum, scale, ierr)
!
! Construct absolute capture-conditional primary transition probabilities.
! p is NOT normalized to 1 if only part of the cascade is measured.
! fixed distinguishes a measured zero from an unconstrained destination.
! excess_tol=0 forbids rescaling. A small explicit tolerance (<=0.02)
! permits downward scaling only when the adopted sum slightly exceeds 1.
!
  use egaf_mod, only: egaf_data_type, egaf_dp, egaf_ready, egaf_level_pos, egaf_probability, &
 &                    egaf_ok, egaf_bad, egaf_review, egaf_inconsistent, egaf_capture, ieee_is_finite
  implicit none
  type(egaf_data_type), intent(in) :: data
  logical, intent(in) :: assume_zero_alpha
  real(egaf_dp), intent(in) :: excess_tol
  real(egaf_dp), intent(out) :: p(0:), rawsum, scale
  logical, intent(out) :: fixed(0:)
  integer, intent(out) :: ierr
  integer :: k, i, j, m, n
  real(egaf_dp) :: q
  logical :: usable
  logical, allocatable :: blocked(:)

  p = 0._egaf_dp
  fixed = .false.
  rawsum = 0._egaf_dp
  scale = 1._egaf_dp
  ierr = egaf_bad
  if (.not. data%loaded .or. .not. data%matched) return
  ierr = egaf_review
  if (.not. egaf_ready(data)) return
  ierr = egaf_bad
  n = data%nlast
  if (min(ubound(p,1),ubound(fixed,1)) < n) return
  if (.not. ieee_is_finite(excess_tol)) return
  if (excess_tol < 0._egaf_dp .or. excess_tol > 0.02_egaf_dp) return
  allocate(blocked(0:n))
  blocked = .false.
  do k = 1, size(data%gamma)
    associate(g => data%gamma(k))
      if (g%primary /= 1) cycle
      i = egaf_level_pos(data,g%initial)
      j = egaf_level_pos(data,g%final)
      if (i == 0 .or. j == 0) cycle
      if (data%level(i)%talys /= egaf_capture) cycle
      m = data%level(j)%talys
      if (m < 0 .or. m > n) cycle
      call egaf_probability(g, assume_zero_alpha, q, usable)
      if (.not. usable) then
        blocked(m) = .true.
        cycle
      endif
      p(m) = p(m)+q
      fixed(m) = .true.
    end associate
  enddo
  ! A partly measured destination is not an exact fixed probability.
  where (blocked)
    p(0:n) = 0._egaf_dp
    fixed(0:n) = .false.
  end where
  rawsum = sum(p(0:n))
  if (rawsum > 1._egaf_dp+excess_tol) then
    ierr = egaf_inconsistent
    p = 0._egaf_dp
    fixed = .false.
    return
  endif
  if (rawsum > 1._egaf_dp) then
    scale = 1._egaf_dp/rawsum
    p = p*scale
  endif
  ierr = egaf_ok
end subroutine egafprimary
