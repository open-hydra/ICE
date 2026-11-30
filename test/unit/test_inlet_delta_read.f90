!> Unit test of the inlet records with an acceleration length (ICE_IO_BC's Setup_BC): 411 and 413 are a 401 and a 403
!> whose field 2 is delta [m] instead of kV. One block of 1 x 1 x 1 cells, one family, a run with a gas, the six boundary
!> records of the cell written to INPUT/part-bc.txt and read back.
!>   R1 a 411 line (law token holding slashes): stored as a 401 with delta = field 2 and a NaN in the slot of kV, G the
!>      10th field, the other fields as a 401 reads them
!>   R2 a 413 line: stored as a 403 with delta = field 2 and a NaN in the slot of kV
!>   R3 a 401 line: delta 0, kV as written
!>   R4 a 403 line: delta 0, kV as written
!>   R5 a 402 line: delta 0
!>   R6 a 411 line with a zero mass flux (a symmetry): delta still read
!> The refusals (field 2 of a 411 / 413 zero, negative, not finite; a 411 without G; drag = NoDrag) stop the run:
!> test/fast/inlet-delta.
!> Prints every assertion and exits non-zero if any failed.
program test_inlet_delta_read
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use ICE_Global_m,         only: ngroups
  use ICE_Advanced_Types_m, only: ICE_domain_type
  use ICE_Config_Types_m,   only: obj_sim_param, obj_time_scheme
  use ICE_IO_BC,            only: Setup_BC
  implicit none
  type(ICE_domain_type) :: grid
  integer :: nfail = 0, u
  character(len=*), parameter :: hdr = '(6I8)'
  ! k (or gp), field 2, alpha, beta, kT (or Tp), rp, sigmap, law, ds[, G]
  character(len=*), parameter :: F401 = '   2.0000000000000000E-01 %s normal normal 1.0000000000000000E+00 ' // &
                                        '5.0000000000000000E-06 0.0 tables/sizes.dat 0.0000000000000000E+00 ' // &
                                        '3.5000000000000000E+00'

  ngroups = 1
  obj_sim_param%owcoupled = .true.
  obj_time_scheme%drag    = 'Stokes'
  grid%nb = 1
  allocate(grid%blk(1))
  grid%blk(1)%dim = [1, 1, 1]
  allocate(grid%bc(6), grid%n_bf(1,6))

  call execute_command_line('mkdir -p INPUT')
  open(newunit=u, file='INPUT/part-bc.txt', status='replace', action='write')
  write(u,hdr) 1, 1, 1, 1, 1, 411
  write(u,'(A)') with2(F401, '2.3000000000000000E-02')
  write(u,hdr) 1, 1, 1, 1, 2, 413
  write(u,'(A)') '   1.5000000000000000E+00 1.0000000000000000E-04 normal normal 3.0000000000000000E+03 ' // &
                 '2.0000000000000000E-04 0.0 Dirac 0.0'
  write(u,hdr) 1, 1, 1, 1, 3, 401
  write(u,'(A)') with2(F401, '8.0000000000000000E-01')
  write(u,hdr) 1, 1, 1, 1, 4, 403
  write(u,'(A)') '   1.5000000000000000E+00 9.0000000000000000E-01 normal normal 3.0000000000000000E+03 ' // &
                 '2.0000000000000000E-04 0.0 Dirac 0.0'
  write(u,hdr) 1, 1, 1, 1, 5, 402
  write(u,'(A)') '   1.5000000000000000E+00 4.0000000000000000E+00 normal normal 3.0000000000000000E+03 ' // &
                 '2.0000000000000000E-04 0.0 Dirac 0.0'
  write(u,hdr) 1, 1, 1, 1, 6, 411
  write(u,'(A)') '   0.0000000000000000E+00 7.0000000000000000E-03 normal normal 1.0000000000000000E+00 ' // &
                 '5.0000000000000000E-06 0.0 Dirac 0.0 0.0'
  close(u)

  call Setup_BC(grid, 1)

  call check(grid%bc(1)%type == 401 .and. grid%bc(1)%delta == 2.3e-2_R8 .and. ieee_is_nan(grid%bc(1)%velocity), &
             'R1 411: a 401 with delta = field 2 and a NaN in the slot of kV')
  call check(grid%bc(1)%gfixed == 3.5_R8 .and. grid%bc(1)%massflux == 0.2_R8 .and. grid%bc(1)%temperature == 1._R8 .and. &
             grid%bc(1)%radius == 5.e-6_R8 .and. grid%bc(1)%normal_dir, 'R1 411: G and the other fields as a 401 reads them')
  call check(grid%bc(2)%type == 403 .and. grid%bc(2)%delta == 1.e-4_R8 .and. ieee_is_nan(grid%bc(2)%velocity) .and. &
             grid%bc(2)%massflux == 1.5_R8 .and. grid%bc(2)%temperature == 3000._R8, &
             'R2 413: a 403 with delta = field 2 and a NaN in the slot of kV')
  call check(grid%bc(3)%type == 401 .and. grid%bc(3)%delta == 0._R8 .and. grid%bc(3)%velocity == 0.8_R8 .and. &
             grid%bc(3)%gfixed == 3.5_R8, 'R3 401: delta 0, kV as written')
  call check(grid%bc(4)%type == 403 .and. grid%bc(4)%delta == 0._R8 .and. grid%bc(4)%velocity == 0.9_R8, &
             'R4 403: delta 0, kV as written')
  call check(grid%bc(5)%type == 402 .and. grid%bc(5)%delta == 0._R8 .and. grid%bc(5)%velocity == 4._R8, 'R5 402: delta 0')
  call check(grid%bc(6)%type == 401 .and. grid%bc(6)%delta == 7.e-3_R8 .and. grid%bc(6)%massflux == 0._R8, &
             'R6 411 with a zero mass flux: delta read')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_inlet_delta_read: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_inlet_delta_read: PASS'

contains

  !> The template t with its '%s' replaced by v
  function with2(t, v) result(s)
    character(len=*), intent(in) :: t, v
    character(len=:), allocatable :: s
    integer :: k
    k = index(t, '%s')
    s = t(1:k-1)//v//t(k+2:)
  end function with2

  subroutine check(ok, text)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: text
    if (ok) then
      write(*,'(A)') '  PASS  '//text
    else
      write(*,'(A)') '  FAIL  '//text
      nfail = nfail + 1
    endif
  end subroutine check

end program test_inlet_delta_read
