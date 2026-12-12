module A0_egaf_window_mod
! EGAF energy window independent of the TALYS incident-energy grid.
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: egaf_window, egaf_weight, egaf_first_resonance
  real(real64), parameter :: thermal = 2.53e-8_real64, ev = 1.e-6_real64
contains
  subroutine egaf_window(d0, er1, userstart, userend, estart, eend, source, ierr)
! D0 and Er1 in eV; input and output limits in MeV. Zero means unavailable/auto.
    real(real64), intent(in) :: d0, er1, userstart, userend
    real(real64), intent(out) :: estart, eend
    character(len=*), intent(out) :: source
    integer, intent(out) :: ierr
    logical :: hasd, hasr
    ierr = 0
    estart = 0; eend = 0; source = ''
    if (.not. ieee_is_finite(userstart) .or. .not. ieee_is_finite(userend)) then
      ierr = 1
      return
    endif
    if (userstart < 0 .or. userend < 0) then
      ierr = 1
      return
    endif
    hasd = ieee_is_finite(d0) .and. d0 > 0
    hasr = ieee_is_finite(er1) .and. er1 > 0
    if (hasd .and. hasr) then
      eend = min(0.1_real64*d0, er1)*ev
      source = 'min(0.1 D0, Er1)'
    else if (hasd) then
      eend = 0.1_real64*d0*ev
      source = '0.1 D0 (Er1 unavailable)'
    else if (hasr) then
      eend = er1*ev
      source = 'Er1 (D0 unavailable)'
    else
      eend = 1.e-3_real64
      source = 'fixed fallback (no D0 or Er1)'
    endif
    if (userend > 0) then
      eend = userend
      source = 'user egafeend'
    endif
    ! The automatic prescription must cover the measured thermal point.
    ! If it cannot, do not silently override the requested resonance rule.
    if (userend == 0 .and. eend <= thermal) then
      ierr = 2
      return
    endif
    if (userstart > 0) then
      estart = userstart
    else if (.not.hasd .and. .not.hasr .and. userend == 0) then
      estart = 1.e-6_real64
    else if (userend > 0 .and. eend <= thermal) then
      estart = 0.01_real64*eend
    else
      estart = max(thermal, 0.01_real64*eend)
    endif
    if (estart <= 0 .or. estart >= eend) ierr = 1
  end subroutine egaf_window

  pure real(real64) function egaf_weight(energy, estart, eend) result(w)
    real(real64), intent(in) :: energy, estart, eend
    real(real64) :: t
    w = 0
    if (estart <= 0 .or. eend <= estart) return
    if (energy <= estart) then
      w = 1
    else if (energy < eend) then
      t = (log(energy)-log(estart))/(log(eend)-log(estart))
      w = (1-t)**2*(1+2*t)
    endif
  end function egaf_weight

  subroutine egaf_first_resonance(filename, z, a, er1, ierr)
! Read a small target-keyed table generated offline from resbase MF2/MT151.
! ierr=0: found; 1: unavailable; 2: malformed or duplicate target.
    character(len=*), intent(in) :: filename
    integer, intent(in) :: z, a
    real(real64), intent(out) :: er1
    integer, intent(out) :: ierr
    integer :: iu, ios, iz, ia
    real(real64) :: e
    character(len=512) :: line
    er1 = 0; ierr = 1
    open(newunit=iu,file=filename,status='old',action='read',iostat=ios)
    if (ios /= 0) return
    do
      read(iu,'(a)',iostat=ios) line
      if (is_iostat_end(ios)) exit
      if (ios /= 0) then
        ierr = 2
        exit
      endif
      line = adjustl(line)
      if (len_trim(line)==0 .or. line(1:1)=='#' .or. line(1:1)=='!') cycle
      read(line,*,iostat=ios) iz, ia, e
      if (ios /= 0) then
        ierr = 2
        exit
      endif
      if (iz /= z .or. ia /= a) cycle
      if (.not.ieee_is_finite(e) .or. e <= 0 .or. ierr == 0) then
        ierr = 2
        exit
      endif
      er1 = e
      ierr = 0
    enddo
    close(iu)
    if (ierr /= 0) er1 = 0
  end subroutine egaf_first_resonance
end module A0_egaf_window_mod
