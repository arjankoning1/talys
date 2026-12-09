module egaf_mod
!
! EGAF version-2 input and capture-conditional constraints for TALYS.
! Standalone for now; no dependency on A0_talys_mod.
!
  use iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: egaf_dp = real64
  integer, parameter :: egaf_ok = 0, egaf_missing = 1, egaf_bad = 2, &
 &                      egaf_review = 3, egaf_inconsistent = 4
  integer, parameter :: egaf_unmatched = -1, egaf_ambiguous = -2, &
 &                      egaf_capture = -3, egaf_above = -4
  real(egaf_dp), parameter :: egaf_unknown = -1._egaf_dp

  type :: egaf_spin_type
    integer :: id, parity, jtent, ptent, jlimit
    real(egaf_dp) :: spin
    character(len=256) :: limits
  end type

  type :: egaf_level_type
    integer :: id, capture, lifetime_flag
    integer :: talys = egaf_unmatched
    real(egaf_dp) :: energy, denergy, half_life, dhalf_life
    type(egaf_spin_type), allocatable :: spins(:)
  end type

  type :: egaf_intensity_type
    integer :: id
    real(egaf_dp) :: xs_elem, dxs_elem, xs_iso, dxs_iso, yield, dyield
  end type

  type :: egaf_gamma_type
    integer :: id, primary, candidate, initial, final, mtent, massumed
    real(egaf_dp) :: ei, ej, egamma, degamma, xs, dxs, yield, dyield
    real(egaf_dp) :: alpha, dalpha, mix, dmix
    ! Evaluator-supplied override, e.g. from RIPL/BrIcc. Raw alpha is preserved.
    real(egaf_dp) :: alpha_override = egaf_unknown
    character(len=256) :: mult
    type(egaf_intensity_type), allocatable :: intensities(:)
  end type

  type :: egaf_data_type
    integer :: z = 0, a = 0, zres = 0, ares = 0, status = 0
    integer :: nprimary = 0, nsecondary = 0, nlast = -1
    real(egaf_dp) :: ethermal, sname, dsname, snegaf, dsnegaf, xscap, dxscap, multiplier, dmultiplier
    real(egaf_dp) :: cutoff = egaf_unknown
    logical :: loaded = .false., matched = .false.
    type(egaf_level_type), allocatable :: level(:)
    type(egaf_gamma_type), allocatable :: gamma(:)
  end type

  interface
    subroutine egafread(filename, z, a, data, ierr, message)
      import :: egaf_data_type
      character(len=*), intent(in) :: filename
      integer, intent(in) :: z, a
      type(egaf_data_type), intent(out) :: data
      integer, intent(out) :: ierr
      character(len=*), intent(out) :: message
    end subroutine
    subroutine egafmatch(data, nlast, edis, jdis, parlev, ierr, spin_firm, parity_firm, etol, emax)
      import :: egaf_data_type, egaf_dp
      type(egaf_data_type), intent(inout) :: data
      integer, intent(in) :: nlast
      real(egaf_dp), intent(in) :: edis(0:), jdis(0:)
      integer, intent(in) :: parlev(0:)
      integer, intent(out) :: ierr
      logical, optional, intent(in) :: spin_firm(0:), parity_firm(0:)
      real(egaf_dp), optional, intent(in) :: etol, emax
    end subroutine
    subroutine egafprimary(data, assume_zero_alpha, excess_tol, p, fixed, rawsum, scale, ierr)
      import :: egaf_data_type, egaf_dp
      type(egaf_data_type), intent(in) :: data
      logical, intent(in) :: assume_zero_alpha
      real(egaf_dp), intent(in) :: excess_tol
      real(egaf_dp), intent(out) :: p(0:), rawsum, scale
      logical, intent(out) :: fixed(0:)
      integer, intent(out) :: ierr
    end subroutine
    subroutine egaffeed(data, assume_zero_alpha, p, fixed, secondary, lower, ierr)
      import :: egaf_data_type, egaf_dp
      type(egaf_data_type), intent(in) :: data
      logical, intent(in) :: assume_zero_alpha
      real(egaf_dp), intent(in) :: p(0:)
      logical, intent(in) :: fixed(0:)
      real(egaf_dp), intent(out) :: secondary(0:), lower(0:)
      integer, intent(out) :: ierr
    end subroutine
    subroutine egafbranch(data, assume_zero_alpha, complete, b, adopt, ierr)
      import :: egaf_data_type, egaf_dp
      type(egaf_data_type), intent(in) :: data
      logical, intent(in) :: assume_zero_alpha, complete(0:)
      real(egaf_dp), intent(out) :: b(0:,0:)
      logical, intent(out) :: adopt(0:)
      integer, intent(out) :: ierr
    end subroutine
  end interface
contains
  integer function egaf_level_pos(data, id) result(pos)
    type(egaf_data_type), intent(in) :: data
    integer, intent(in) :: id
    integer :: k
    pos = 0
    if (.not. allocated(data%level)) return
    do k = 1, size(data%level)
      if (data%level(k)%id /= id) cycle
      pos = k
      return
    enddo
  end function

  logical function egaf_ready(data) result(ok)
    type(egaf_data_type), intent(in) :: data
    ok = data%loaded .and. data%matched .and. data%status == 1 .and. data%nlast >= 0
  end function

  subroutine egaf_probability(g, assume_zero_alpha, probability, usable)
    type(egaf_gamma_type), intent(in) :: g
    logical, intent(in) :: assume_zero_alpha
    real(egaf_dp), intent(out) :: probability
    logical, intent(out) :: usable
    real(egaf_dp) :: alpha
    probability = 0._egaf_dp
    usable = .false.
    if (g%candidate /= 1 .or. g%yield < 0._egaf_dp .or. g%egamma <= 0._egaf_dp) return
    if (.not. ieee_is_finite(g%yield)) return
    alpha = g%alpha
    if (g%alpha_override >= 0._egaf_dp) alpha = g%alpha_override
    if (.not. ieee_is_finite(alpha)) return
    if (alpha < 0._egaf_dp) then
      if (.not. assume_zero_alpha) return
      alpha = 0._egaf_dp
    endif
    probability = g%yield * (1._egaf_dp + alpha)
    usable = ieee_is_finite(probability)
  end subroutine
end module egaf_mod
