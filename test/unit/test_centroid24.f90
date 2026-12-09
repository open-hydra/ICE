!> Unit test of cell_centroid24 (Mod_Metrics): the volume centroid and the volume of a hexahedron split into 24
!> tetrahedra (a fan of 4 triangles about each face's node mean, the apexes at the cell's node mean), the position a
!> cell stands for in the band least squares of a cut-overlap mesh. Four pinned cells, their nodes as written (no sine
!> or cosine recomputed), their centroid x24 and volume V24 exact for those nodes:
!>  P1 the unit cube: x24 = (1/2, 1/2, 1/2), V24 = 1 (the node mean);
!>  P2 a sheared cell, corner abc at (1 if a = 1 else b/2 + c/4, b, c): x24 = (2/3, 13/30, 7/15), V24 = 5/8;
!>  P3 a 5-degree wedge cell, corner abc at (a, (1 + b) C, (2c - 1)(1 + b) S), C, S the cosine and sine of 2.5 degrees:
!>     x24 = (1/2, 14 C / 9, 0), V24 = 3 C S;
!>  P4 the cube with corner 111 at (1, 1, 1.5), whose faces are not all planar: x24 = (14/27, 14/27, 491/864),
!>     V24 = 9/8.
!> Each within 2e-13 h of x24 per component and 5e-14 V of V24 (h = V24^(1/3)), and V24 within 5e-14 V of the volume
!> compute_metrics gives the same nodes. Non-vacuity: the node mean misses P2 and P3 by more than 1e-2 h and the
!> trilinear centroid misses P4 by more than 1e-4 h, so a routine returning either fails. Prints every assertion and
!> exits non-zero if any failed.
program test_centroid24
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Advanced_Types_m, only: ICE_block_type
  use ICE_Mod_Metrics,      only: cell_centroid24, compute_metrics
  implicit none
  real(R8), parameter :: C = 9.9904822158185780E-01_R8, S = 4.3619387365336000E-02_R8
  real(R8) :: r(3,8)
  integer  :: nfail = 0, a, b, cc, n

  ! P1 the unit cube
  do n = 1, 8
    call abc(n, a, b, cc)
    r(:,n) = [real(a, R8), real(b, R8), real(cc, R8)]
  enddo
  call pin('P1 cube', r, [0.5_R8, 0.5_R8, 0.5_R8], 1._R8, 0._R8)

  ! P2 the sheared cell
  do n = 1, 8
    call abc(n, a, b, cc)
    r(:,n) = [merge(1._R8, 0.5_R8*b + 0.25_R8*cc, a == 1), real(b, R8), real(cc, R8)]
  enddo
  call pin('P2 sheared', r, [6.6666666666666663E-01_R8, 4.3333333333333335E-01_R8, 4.6666666666666667E-01_R8], &
           0.625_R8, 1.e-2_R8)

  ! P3 the wedge cell
  do n = 1, 8
    call abc(n, a, b, cc)
    r(:,n) = [real(a, R8), (1._R8 + b)*C, (2._R8*cc - 1._R8)*(1._R8 + b)*S]
  enddo
  call pin('P3 wedge', r, [0.5_R8, 1.5540750113495565E+00_R8, 0._R8], 1.3073361412148726E-01_R8, 1.e-2_R8)

  ! P4 the warped cube
  do n = 1, 8
    call abc(n, a, b, cc)
    r(:,n) = [real(a, R8), real(b, R8), real(cc, R8)]
  enddo
  r(:,8) = [1._R8, 1._R8, 1.5_R8]
  call pin('P4 warped', r, [5.1851851851851849E-01_R8, 5.1851851851851849E-01_R8, 5.6828703703703709E-01_R8], &
           1.125_R8, 0._R8)
  ! the trilinear centroid of P4, int x det J / V: z = 46/81
  call check(abs(46._R8/81._R8 - 5.6828703703703709E-01_R8) > 1.e-4_R8*1.125_R8**(1._R8/3._R8), &
             'P4 non-vacuity: the trilinear centroid z = 46/81 is more than 1e-4 h from x24')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_centroid24: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_centroid24: PASS'

contains

  !> The corner abc of node n = 1 + a + 2 b + 4 c
  subroutine abc(n, a, b, c)
    integer, intent(in)  :: n
    integer, intent(out) :: a, b, c
    a = mod(n - 1, 2) ; b = mod((n - 1)/2, 2) ; c = (n - 1)/4
  end subroutine abc

  !> The cell of corners r against its pinned centroid xp and volume vp; the node mean at least away h from xp when
  !> away > 0
  subroutine pin(name, r, xp, vp, away)
    character(len=*), intent(in) :: name
    real(R8),         intent(in) :: r(3,8), xp(3), vp, away
    real(R8) :: x(3), v, h, vice, xm(3)
    character(len=160) :: txt
    call cell_centroid24(r, x, v)
    h = vp**(1._R8/3._R8)
    write(txt,'(A,3ES10.2,A)') ': |x - x24| / h = ', abs(x - xp)/h, ' (bound 2e-13)'
    call check(all(abs(x - xp) <= 2.e-13_R8*h), name//trim(txt))
    write(txt,'(A,ES10.2,A)') ': |V - V24| / V = ', abs(v - vp)/vp, ' (bound 5e-14)'
    call check(abs(v - vp) <= 5.e-14_R8*vp, name//trim(txt))
    vice = ice_volume(r)
    write(txt,'(A,ES10.2,A)') ': |V24 - vol of compute_metrics| / V = ', abs(vice - vp)/vp, ' (bound 5e-14)'
    call check(abs(vice - vp) <= 5.e-14_R8*vp, name//trim(txt))
    if (away > 0._R8) then
      xm = sum(r, dim=2)/8._R8
      write(txt,'(A,ES10.2,A,ES8.1,A)') ' non-vacuity: the node mean is ', norm2(xm - xp)/h, ' h from x24 (> ', &
        away, ')'
      call check(norm2(xm - xp) > away*h, name//trim(txt))
    endif
  end subroutine pin

  !> The volume compute_metrics gives the cell of corners r: a block of that one cell, its ghost nodes extrapolated as
  !> ICE does (the volume reads only the cell's own nodes)
  real(R8) function ice_volume(r)
    real(R8), intent(in) :: r(3,8)
    type(ICE_block_type) :: blk
    integer :: n, a, b, c
    blk%dim = [1, 1, 1]
    allocate(blk%node(-1:2, -1:2, -1:2), blk%vol(1, 1, 1))
    allocate(blk%dir(1)%f(0:1, 1:1, 1:1), blk%dir(2)%f(1:1, 0:1, 1:1), blk%dir(3)%f(1:1, 1:1, 0:1))
    do n = 1, 8
      call abc(n, a, b, c)
      blk%node(a, b, c)%c = r(:,n)
    enddo
    call compute_metrics(blk, 1, 1)
    ice_volume = blk%vol(1, 1, 1)
  end function ice_volume

  subroutine check(ok, what)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) then
      write(*,'(A)') '   OK   '//what
    else
      write(*,'(A)') '   FAIL '//what
      nfail = nfail + 1
    endif
  end subroutine check

end program test_centroid24
