subroutine input_gammamodel
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Read input for gamma models
!
! Author    : Arjan Koning
!
! 2025-08-23: Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
!
  use A0_talys_mod
  use A1_error_handling_mod
  use, intrinsic :: ieee_arithmetic, only: egaf_is_finite => ieee_is_finite
!
! Definition of single and double precision variables
!   sgl               ! single precision kind
! Variables for gamma rays
!   Exlfile           ! tabulated gamma strength function
!   fiso              ! correction factor for isospin forbidden transitions
!   flagracap         ! flag for radiative capture model
!   flagupbend        ! flag for low-energy upbend of photon strength function
!   flagpsfglobal     ! flag for global photon strength functions only
!   flagglobalwtable  ! flag for global average wtable value instead of 1.    
!   flaggnorm         ! flag to normalize PSF to average radiative width
!   ldmodelracap      ! level density model for direct radiative capture
!   strength          ! E1 strength function model
!   egafmodel         ! EGAF thermal capture model
!   strengthM1        ! model for M1 gamma - ray strength function
! Variables for reading input lines
!   inline                ! input line
!   nlines                ! number of input lines
! Error handling
!   read_error ! Message for file reading error
!
! *** Declaration of local data
!
  implicit none
  logical            :: flagassign           ! flag to assign value or not
  character(len=1)   :: ch                   ! character
  character(len=132) :: cval                 ! character value
  character(len=132) :: key                  ! keyword
  character(len=132) :: value                ! value or string
  character(len=132) :: word(40)             ! words on input line
  character(len=132) :: line                 ! input line
  integer            :: class                ! input class
  integer            :: i                    ! counter
  integer            :: ibar                 ! fission barrier
  integer            :: igr                  ! giant resonance
  integer            :: irad                 ! variable to indicate M(=0) or E(=1) radiation
  integer            :: istat                ! logical for file access
  integer            :: ival                 ! integer value
  integer            :: lval                 ! multipolarity
  integer            :: Nix                  ! neutron number index for residual nucleus
  integer            :: type                 ! particle type
  integer            :: Zix                  ! charge number index for residual nucleus
  real(sgl)          :: val                  ! real value
!
! ************** Defaults *************
!
  Exlfile = ' '
  flagracap = .false.
  filepsf = .false.
  flaggamma = flagbasic
  if (k0 >= 1) then
    flagupbend = .true.
  else
    flagupbend = .false.
  endif
  flagpsfglobal = .false.
  flagglobalwtable = .true.
  flagstrengthjp = .false.
  flaggnorm = .false.
  strengthM1 = 3
  if (strength == 8) strengthM1 = 8
  if (strength == 10) strengthM1 = 10
  if (strength == 11) strengthM1 = 11
  if (strength == 12) strengthM1 = 12
  if (strength == 13) strengthM1 = 8
  if (strength <= 2) strengthM1 = 2
  ldmodelracap = 3
  egafmodel = 0
  egafestart = 0.d0
  egafeend = 0.d0
!
! **************** Read input variables *******************
!
! getkeywords: subroutine to retrieve keywords and values from input line
!
! The keyword is identified and the corresponding values are read.
! Erroneous input is immediately checked.
! The keywords and number of values on each line are retrieved from the input.
!
  do i = 1, nlines
    line = inline(i)
    call getkeywords(line, word)
    key = word(1)
    value = word(2)
    ch = word(2)(1:1)
    Zix = 0
    Nix = 0
    type = 0
    lval = 0
    ibar = 0
    igr = 1
!
! Test for keywords
!
! Here, the various model parameters can be set to overrule the default values.
! Most default values will be computed later on, since they require more computation (e.g. level density parameters).
!
! Each keyword is characterized by a certain order of parameter and value input.
! They are distinguished by different classes.
!
! getvalues : subroutine to assign values to keywords
!
    if (key == 'egaf') then
      read(value, *, iostat = istat) egafmodel
      if (istat /= 0) call read_error(line, istat)
      call range_integer_error('egaf', egafmodel, 0, 3)
      cycle
    endif
    if (key == 'egafestart') then
      read(value, *, iostat = istat) egafestart
      if (istat /= 0) call read_error(line, istat)
      if (.not.egaf_is_finite(egafestart) .or. egafestart < 0.d0) &
 &      error stop 'TALYS: egafestart must be nonnegative and finite (MeV)'
      cycle
    endif
    if (key == 'egafeend') then
      read(value, *, iostat = istat) egafeend
      if (istat /= 0) call read_error(line, istat)
      if (.not.egaf_is_finite(egafeend) .or. egafeend < 0.d0) &
 &      error stop 'TALYS: egafeend must be nonnegative and finite (MeV)'
      cycle
    endif
    if (key == 'e1file') then
      class = 11
      call getvalues(class, word, Zix, Nix, type, ibar, irad, lval, igr, val, ival, cval, flagassign)
      if (flagassign) Exlfile(Zix, Nix, 1, 1) = cval
      cycle
    endif
    if (key == 'outgamma') then
      if (ch == 'n') flaggamma = .false.
      if (ch == 'y') flaggamma = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'filepsf') then
      if (ch == 'n') filepsf = .false.
      if (ch == 'y') filepsf = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'ldmodelracap') then
      read(value, * , iostat = istat) ldmodelracap
      if (istat /= 0) call read_error(line, istat)
      cycle
    endif
    if (key == 'racap') then
      if (ch == 'n') flagracap = .false.
      if (ch == 'y') flagracap = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'strengthm1') then
      read(value, * , iostat = istat) strengthM1
      if (istat /= 0) call read_error(line, istat)
      cycle
    endif
    if (key == 'upbend') then
      if (ch == 'n') flagupbend = .false.
      if (ch == 'y') flagupbend = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'psfglobal') then
      if (ch == 'n') flagpsfglobal = .false.
      if (ch == 'y') flagpsfglobal = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'globalwtable') then
      if (ch == 'n') flagglobalwtable = .false.
      if (ch == 'y') flagglobalwtable = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'strengthjp') then
      if (ch == 'n') flagstrengthjp = .false.
      if (ch == 'y') flagstrengthjp = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'gnorm') then
      if (ch == 'n') flaggnorm = .false.
      if (ch == 'y') flaggnorm = .true.
      if (ch /= 'y' .and. ch /= 'n') call read_error(line, istat)
      cycle
    endif
    if (key == 'm1file') then
      class = 11
      call getvalues(class, word, Zix, Nix, type, ibar, irad, lval, igr, val, ival, cval, flagassign)
      if (flagassign) Exlfile(Zix, Nix, 0, 1) = cval
      cycle
    endif
  enddo
  if (egafestart > 0.d0 .and. egafeend > 0.d0 .and. egafestart >= egafeend) &
 &  error stop 'TALYS: egafestart must be smaller than egafeend'
  return
end subroutine input_gammamodel
! Copyright A.J. Koning 2021
