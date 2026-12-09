subroutine egafbranch(data, assume_zero_alpha, complete, b, adopt, ierr)
!
! Derive experimental total electromagnetic branching ratios only for
! explicitly certified complete outgoing schemes. The caller must assess
! completeness against existing TALYS/RIPL decay branches and isomers.
! b(initial,final) includes conversion electrons. No global branchratio
! arrays are modified; apply only for this capture calculation.
!
  use egaf_mod, only: egaf_data_type, egaf_dp, egaf_ready, egaf_level_pos, egaf_probability, &
 &                    egaf_ok, egaf_bad, egaf_review
  implicit none
  type(egaf_data_type), intent(in) :: data
  logical, intent(in) :: assume_zero_alpha, complete(0:)
  real(egaf_dp), intent(out) :: b(0:,0:)
  logical, intent(out) :: adopt(0:)
  integer, intent(out) :: ierr
  integer :: k, i, j, m, l, n
  real(egaf_dp) :: q, total
  logical :: usable
  logical, allocatable :: blocked(:)

  b = 0._egaf_dp
  adopt = .false.
  ierr = egaf_bad
  if (.not. data%loaded .or. .not. data%matched) return
  ierr = egaf_review
  if (.not. egaf_ready(data)) return
  ierr = egaf_bad
  n = data%nlast
  if (min(ubound(complete,1),ubound(b,1),ubound(b,2),ubound(adopt,1)) < n) return
  allocate(blocked(0:n))
  blocked = .not. complete(0:n)
  blocked(0) = .true.
  do k = 1, size(data%gamma)
    associate(g => data%gamma(k))
      i = egaf_level_pos(data,g%initial)
      if (i == 0) cycle
      m = data%level(i)%talys
      if (m <= 0 .or. m > n) cycle
      if (blocked(m)) cycle
      if (g%primary /= 0) then
        blocked(m) = .true.
        cycle
      endif
      j = egaf_level_pos(data,g%final)
      if (j == 0) then
        blocked(m) = .true.
        cycle
      endif
      l = data%level(j)%talys
      if (l < 0 .or. l >= m) then
        blocked(m) = .true.
        cycle
      endif
      call egaf_probability(g, assume_zero_alpha, q, usable)
      if (.not. usable) then
        blocked(m) = .true.
        cycle
      endif
      b(m,l) = b(m,l)+q
    end associate
  enddo
  do m = 1, n
    total = sum(b(m,0:m-1))
    if (.not. blocked(m) .and. total > 0._egaf_dp .and. total <= 1._egaf_dp+1.e-12_egaf_dp) then
      b(m,0:m-1) = b(m,0:m-1)/total
      adopt(m) = .true.
    else
      b(m,:) = 0._egaf_dp
    endif
  enddo
  ierr = egaf_ok
end subroutine egafbranch
