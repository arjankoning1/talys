subroutine checkkeyword
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Check for errors in keywords
!
! Author    : Arjan Koning
!
! 2021-12-30: Original code
! 2026-12-09: Latest version
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
!
  use A0_talys_mod
!
! Variables for reading input lines
!   inline           ! input line
!   nlines           ! number of input lines
!
! *** Declaration of local data
!
  implicit none
  integer, parameter :: numkey=453        ! number of keywords
  integer            :: i                 ! counter
  integer            :: j                 ! counter
  integer            :: keyunit           ! keyword file unit
  integer            :: ios               ! file I/O status
  character(len=132) :: key               ! keyword
  character(len=132) :: keyword(numkey)   ! keyword
  character(len=132) :: word(40)          ! words on input line
!
! Although it is difficult to prevent the user from all possible input errors, we can check for the use of wrong keywords
! and for unphysical values for most of the input variables.
!
! *********************** Check for wrong keywords *********************
!
! TALYS will stop if a keyword is incorrect
!
  open(unit=2, file=trim(keywordfile), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write(*, '(2a)') ' TALYS-error: Cannot open keyword file: ', trim(keywordfile)
    stop 1
  endif
  do i = 1, numkey
    read(2, '(a)', iostat=ios) keyword(i)
    if (ios /= 0) then
      write(*, '(2a)') ' TALYS-error: Cannot read keyword file: ', trim(keywordfile)
      stop 1
    endif
  enddo
  close(2)
!
! A keyword can be de-activated by putting a # in front of it.
! All first words of the input lines are checked against the list of keywords.
!
! getkeywords: subroutine to retrieve keywords and values from input line
!
! The keyword is identified.
!
Loop1:  do i = 1, nlines
    call getkeywords(inline(i), word)
    key = word(1)
    if (key(1:1) == '#') cycle
    do j = 1, numkey
      if (keyword(j) == key) cycle Loop1
    enddo
    write(*, '(/" TALYS-error: Wrong keyword: ", a20)') key
    stop 1
  enddo Loop1
  return
end subroutine checkkeyword
! Copyright A.J. Koning 2021
