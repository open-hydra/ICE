!>@brief Blank-separated fields of a line, and the strict reading of a real.
module ICE_Fields_m
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Finite_m, only: Not_Finite
  implicit none
  private
  public :: next_field, count_fields, read_real

contains

  !> The next field of line (separated by blanks or tabs) from position k; knext is the position just after it.
  pure subroutine next_field(line, k, field, knext)
    character(len=*), intent(in)  :: line
    integer,          intent(in)  :: k
    character(len=*), intent(out) :: field
    integer,          intent(out) :: knext
    integer :: a, b
    field = ''
    a = k
    do while (a <= len(line))
      if (line(a:a) /= ' ' .and. line(a:a) /= char(9)) exit
      a = a + 1
    enddo
    b = a
    do while (b <= len(line))
      if (line(b:b) == ' ' .or. line(b:b) == char(9)) exit
      b = b + 1
    enddo
    if (a <= len(line)) field = line(a:b-1)
    knext = b
  end subroutine next_field


  pure integer function count_fields(line)
    character(len=*), intent(in) :: line
    character(len=1) :: f
    integer :: k, kn
    count_fields = 0
    k = 1
    do
      call next_field(line, k, f, kn); k = kn
      if (len_trim(f) == 0) exit
      count_fields = count_fields + 1
    enddo
  end function count_fields


  !> The finite real a field holds; ok is false for anything else. The characters are checked first: a list-directed
  !  read takes "1,2" as 1, "2*3" as 3 and leaves x as it was for "/".
  subroutine read_real(field, x, ok)
    character(len=*), intent(in)  :: field
    real(R8),         intent(out) :: x
    logical,          intent(out) :: ok
    integer :: ios
    x  = 0._R8
    ok = len_trim(field) > 0 .and. verify(trim(field), '0123456789+-.eEdD') == 0
    if (.not. ok) return
    read(field, *, iostat=ios) x
    ok = ios == 0
    if (ok) ok = .not. Not_Finite(x)
  end subroutine read_real

end module ICE_Fields_m
