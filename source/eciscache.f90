subroutine ecist(ecisinp, ecisout, eciscs, ecisin, ecistr, ecisang, ecisleg, ecispot)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Optional content-addressed ECIS / coupled-channel cache wrapper around ecist_raw.
!             Default OFF (flageciscache = .false.): zero overhead, calls ecist_raw directly.
!             Enable with keyword 'eciscache y' (optional 'eciscachedir <path>') or env 'TALYS_ECIS_CACHE=1'.
!             Bitwise-identical: keys strictly on 128-bit hash of the exact ECIS input file bytes + active output mask.
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use, intrinsic :: iso_fortran_env, only: int64
  use A0_talys_mod, only: flageciscache, eciscachedir
  implicit none

  character(len=13), intent(in) :: ecisinp, ecisout, eciscs, ecisin, ecistr, ecisang, ecisleg, ecispot

  logical :: use_cache, ex_all, ex_f, dir_ok
  character(len=256) :: cdir, env_val, env_dir, keyhex, entry_dir, cfile, tmpfile
  character(len=132) :: fnames(7)
  character(len=4), parameter :: tags(7) = (/ 'out ', 'cs  ', 'in  ', 'tr  ', 'ang ', 'leg ', 'pot ' /)
  logical :: active(7)
  integer :: i, istat, elen, dlen
  integer(int64) :: h1, h2

  use_cache = flageciscache
  if (.not. use_cache) then
    call get_environment_variable('TALYS_ECIS_CACHE', env_val, length=elen, status=istat)
    if (istat == 0 .and. elen > 0) then
      if (env_val(1:1) == '1' .or. env_val(1:1) == 'y' .or. env_val(1:1) == 'Y') use_cache = .true.
    endif
  endif

  if (.not. use_cache) then
    call ecist_raw(ecisinp, ecisout, eciscs, ecisin, ecistr, ecisang, ecisleg, ecispot)
    return
  endif

  cdir = trim(eciscachedir)
  call get_environment_variable('TALYS_ECIS_CACHE_DIR', env_dir, length=dlen, status=istat)
  if (istat == 0 .and. dlen > 0) cdir = trim(env_dir)
  if (len_trim(cdir) == 0) cdir = '.talys_ecis_cache'

  fnames(1) = adjustl(ecisout)
  fnames(2) = adjustl(eciscs)
  fnames(3) = adjustl(ecisin)
  fnames(4) = adjustl(ecistr)
  fnames(5) = adjustl(ecisang)
  fnames(6) = adjustl(ecisleg)
  fnames(7) = adjustl(ecispot)

  do i = 1, 7
    active(i) = is_active_file(fnames(i))
  enddo

  call hash_ecis_input(trim(ecisinp), active, h1, h2, istat)
  if (istat /= 0) then
    call ecist_raw(ecisinp, ecisout, eciscs, ecisin, ecistr, ecisang, ecisleg, ecispot)
    return
  endif

  write(keyhex, '(z16.16, z16.16)') h1, h2
  entry_dir = trim(cdir) // '/' // trim(keyhex)

  inquire(file=trim(entry_dir) // '/.ok', exist=ex_all)
  if (ex_all) then
    do i = 1, 7
      if (active(i)) then
        cfile = trim(entry_dir) // '/' // trim(tags(i))
        inquire(file=trim(cfile), exist=ex_f)
        if (.not. ex_f) then
          ex_all = .false.
          exit
        endif
      endif
    enddo
  endif

  if (ex_all) then
    do i = 1, 7
      if (active(i)) then
        cfile = trim(entry_dir) // '/' // trim(tags(i))
        call copy_file_raw(trim(cfile), trim(fnames(i)), istat)
        if (istat /= 0) then
          ex_all = .false.
          exit
        endif
      endif
    enddo
    if (ex_all) return
  endif

  call ecist_raw(ecisinp, ecisout, eciscs, ecisin, ecistr, ecisang, ecisleg, ecispot)

  call execute_command_line('mkdir -p "' // trim(entry_dir) // '"', exitstat=istat)
  if (istat /= 0) return

  dir_ok = .true.
  do i = 1, 7
    if (active(i)) then
      inquire(file=trim(fnames(i)), exist=ex_f)
      if (ex_f) then
        cfile = trim(entry_dir) // '/' // trim(tags(i))
        tmpfile = trim(cfile) // '.tmp'
        call copy_file_raw(trim(fnames(i)), trim(tmpfile), istat)
        if (istat == 0) then
          call execute_command_line('mv -f "' // trim(tmpfile) // '" "' // trim(cfile) // '"', exitstat=istat)
        else
          dir_ok = .false.
        endif
      else
        dir_ok = .false.
      endif
    endif
  enddo

  if (dir_ok) then
    open(newunit=i, file=trim(entry_dir) // '/.ok', status='replace', iostat=istat)
    if (istat == 0) then
      write(i, '(a)') 'ok'
      close(i)
    endif
  endif
  return

contains

  logical function is_active_file(fn)
    character(len=*), intent(in) :: fn
    character(len=132) :: t
    t = trim(adjustl(fn))
    if (len_trim(t) == 0 .or. t == 'null' .or. t == '/dev/null' .or. t == 'nul' .or. t == 'NUL') then
      is_active_file = .false.
    else
      is_active_file = .true.
    endif
  end function is_active_file

  subroutine hash_ecis_input(path, act, out1, out2, ierr)
    character(len=*), intent(in) :: path
    logical, intent(in) :: act(7)
    integer(int64), intent(out) :: out1, out2
    integer, intent(out) :: ierr
    integer :: u, ios, k, nbytes, pos, chunk
    character(len=4096) :: buf
    character(len=1) :: ch
    integer(int64) :: b
    integer(int64), parameter :: p1 = 1099511628211_int64
    integer(int64), parameter :: p2 = 6364136223846793005_int64

    out1 = -3750763034362895579_int64
    out2 =  7664345821815920749_int64
    do k = 1, 7
      if (act(k)) then
        b = int(k, int64) + 17_int64
      else
        b = int(k, int64) + 53_int64
      endif
      out1 = ieor(out1, b) * p1
      out2 = ieor(out2, b * 31_int64) * p2 + 1442695040888963407_int64
    enddo

    open(newunit=u, file=path, access='stream', form='unformatted', status='old', action='read', iostat=ierr)
    if (ierr /= 0) return
    inquire(unit=u, size=nbytes)
    pos = 1
    do while (pos <= nbytes)
      chunk = min(nbytes - pos + 1, 4096)
      if (chunk == 4096) then
        read(u, pos=pos, iostat=ios) buf
        if (ios /= 0) exit
        do k = 1, 4096
          b = int(iachar(buf(k:k)), int64)
          out1 = ieor(out1, b) * p1
          out2 = ieor(out2, b) * p2 + 1442695040888963407_int64
        enddo
      else
        do k = 1, chunk
          read(u, pos=pos+k-1, iostat=ios) ch
          if (ios /= 0) exit
          b = int(iachar(ch), int64)
          out1 = ieor(out1, b) * p1
          out2 = ieor(out2, b) * p2 + 1442695040888963407_int64
        enddo
      endif
      pos = pos + chunk
    enddo
    close(u)
    ierr = 0
  end subroutine hash_ecis_input

  subroutine copy_file_raw(src, dst, ierr)
    character(len=*), intent(in) :: src, dst
    integer, intent(out) :: ierr
    integer :: uin, uout, ios, fsize, pos, chunk
    character(len=16384) :: buf
    character(len=1) :: ch
    open(newunit=uin, file=src, access='stream', form='unformatted', status='old', action='read', iostat=ierr)
    if (ierr /= 0) return
    inquire(unit=uin, size=fsize)
    open(newunit=uout, file=dst, access='stream', form='unformatted', status='replace', action='write', iostat=ierr)
    if (ierr /= 0) then
      close(uin)
      return
    endif
    pos = 1
    do while (pos <= fsize)
      chunk = min(fsize - pos + 1, 16384)
      if (chunk == 16384) then
        read(uin, pos=pos, iostat=ios) buf
        if (ios /= 0) exit
        write(uout, iostat=ios) buf
        if (ios /= 0) exit
      else
        do ios = 1, chunk
          read(uin, pos=pos+ios-1) ch
          write(uout) ch
        enddo
      endif
      pos = pos + chunk
    enddo
    close(uin)
    close(uout)
    ierr = 0
  end subroutine copy_file_raw

end subroutine ecist
