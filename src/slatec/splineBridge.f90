subroutine slatecspline(n, x, y, m, at, result, status)
  implicit none
  integer, intent(in) :: n, m
  double precision, intent(in) :: x(n), y(n), at(m)
  double precision, intent(out) :: result(m)
  integer, intent(out) :: status
  double precision :: slopes(n), work(2*n)
  logical :: skip
  call dpchsp([0, 0], [0d0, 0d0], n, x, y, slopes, 1, work, 2*n, status)
  if (status /= 0) return
  skip = .true.  ! DPCHSP already validated the same knots.
  call dpchfe(n, x, y, slopes, 1, skip, m, at, result, status)
end subroutine

! The upstream numerical routines keep their original error calls.
subroutine xermsg(library, routine, message, number, level)
  implicit none
  character(*), intent(in) :: library, routine, message
  integer, intent(in) :: number, level
  ! The four bundled routines pass codes -1 through -9 and levels 1 or 2.
  integer, parameter :: zero = iachar('0')
  call rexit(trim(library)//'/'//trim(routine)//': '//trim(message)// &
             ' (code=-'//achar(zero - number)//', level='//achar(zero + level)//')')
end subroutine
