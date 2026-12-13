!> Unit test of the ghosts of a 200 face (ICE_Lib_Ghost's compute_ghost and fill_second_ghost): one block of 1 x 1 x 1
!> cells, one AG family, a state with swirl and shear (w, P12, P13, P23 /= 0), fed to the fills directly (no solver,
!> no setup_freeze). On an axisymmetric wedge of angle d (delthe), the k = 0 plane at -d/2 and the k = 1 plane at +d/2
!> about the x axis, the ghosts of faces 5 and 6 are the neighbouring wedges: the cell turned about x, the velocity as a
!> vector and the tensor as R P R^T, scalars copied.
!>   W1 first layer: face 6 the cell turned by +d, face 5 by -d, to 1e-14 of the state (d = 0.3 rad and 1 degree)
!>   W2 second layer: by +2d and -2d, to 1e-14
!>   W3 the scalars (rho, T, n) of every ghost are the cell's, bit for bit
!>   W4 a state without swirl (w = P13 = P23 = 0): the turned ghosts are the mirror images about the faces, to 1e-14
!>   G1 a 200 record on face 3 of the wedge (the axis) mirrors about its face, to 1e-14
!>   G2 a plane mesh (delthe = 0): the 200 records of faces 5 and 6 mirror about their faces, to 1e-14
!> The turns and mirrors are computed here with matrices, independently of the library. Prints every assertion and
!> exits non-zero if any failed.
program test_wedge_ghost
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Global_m,         only: ngroups, ncond, nbase, mat_of, solid_of
  use ICE_Advanced_Types_m, only: ICE_domain_type
  use ICE_Config_Types_m,   only: obj_time_scheme
  use ICE_Mod_Metrics,      only: delthe
  use ICE_Lib_Ghost,        only: compute_ghost, fill_second_ghost
  implicit none
  type(ICE_domain_type) :: grid
  integer  :: nfail = 0
  real(R8), parameter :: PI = 3.14159265358979323846_R8
  real(R8) :: q0(12), qz(12), err
  real(R8) :: d

  ngroups = 1
  allocate(ncond(1), nbase(1), mat_of(1), solid_of(1))
  ncond = 12 ; nbase = 12 ; mat_of = 1 ; solid_of = .false.
  allocate(obj_time_scheme%model(1))
  obj_time_scheme%model(1) = 'AG'

  grid%nb = 1
  allocate(grid%blk(1))
  grid%blk(1)%dim = [1, 1, 1]
  allocate(grid%blk(1)%dir(2)%f(1:1,0:1,1:1), grid%blk(1)%dir(3)%f(1:1,1:1,0:1))
  allocate(grid%blk(1)%cond_phase(1))
  allocate(grid%blk(1)%cond_phase(1)%prim(12,-1:3,-1:3,-1:3), grid%blk(1)%cond_phase(1)%inj(-1:3,-1:3,-1:3))
  allocate(grid%bc(3))
  grid%n_local_bc   = 3
  grid%local_bc_grp = [1, 2, 3]
  grid%grp_first    = [1, 4]
  call record(1, 5, 200)
  call record(2, 6, 200)
  call record(3, 3, 200)

  !> rho, u, v, w, P11, P12, P13, P22, P23, P33, T, n: swirl and shear, P positive definite
  q0 = [1.3_R8, 0.7_R8, -0.4_R8, 2.1_R8, 2.0_R8, 0.3_R8, -0.5_R8, 1.5_R8, 0.4_R8, 1.2_R8, 300._R8, 1.e9_R8]
  qz = q0
  qz(4) = 0._R8 ; qz(7) = 0._R8 ; qz(9) = 0._R8

  ! W1, W2, W3 at two angles
  d = 0.3_R8
  call wedge_legs(d, '0.3 rad')
  d = PI/180._R8
  call wedge_legs(d, '1 deg')

  ! W4: no swirl, the turned ghosts are the mirror images
  d = 0.3_R8
  call wedge(d)
  call fill(qz)
  err = max(dev(ghost(0), mirror(qz, n5(d))), dev(ghost(2), mirror(qz, n6(d))))
  call check(err <= 1.e-14_R8, 'W4 no swirl: the turned ghosts are the mirror images about faces 5 and 6', err)

  ! G1: the axis face (200 on face 3) mirrors
  call fill(q0)
  err = dev(grid%blk(1)%cond_phase(1)%prim(:,1,0,1), mirror(q0, [0._R8, 1._R8, 0._R8]))
  call check(err <= 1.e-14_R8, 'G1 200 on face 3 of a wedge: mirrored about its face', err)

  ! G2: a plane mesh, faces 5 and 6 mirror
  delthe = 0._R8
  grid%blk(1)%dir(3)%f(1,1,0)%N = [0._R8, 0._R8, 1._R8]
  grid%blk(1)%dir(3)%f(1,1,1)%N = [0._R8, 0._R8, 1._R8]
  call fill(q0)
  err = max(dev(ghost(0), mirror(q0, [0._R8, 0._R8, 1._R8])), dev(ghost(2), mirror(q0, [0._R8, 0._R8, 1._R8])))
  call check(err <= 1.e-14_R8, 'G2 plane mesh: 200 on faces 5 and 6 mirrored about their faces', err)

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_wedge_ghost: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_wedge_ghost: PASS'

contains

  !> W1-W3 on a wedge of angle a
  subroutine wedge_legs(a, label)
    real(R8),         intent(in) :: a
    character(len=*), intent(in) :: label
    real(R8) :: e1, e2
    call wedge(a)
    call fill(q0)
    e1 = max(dev(ghost(2), turn(q0, a)), dev(ghost(0), turn(q0, -a)))
    call check(e1 <= 1.e-14_R8, 'W1 '//label//': first ghosts, the cell turned by +d (face 6) and -d (face 5)', e1)
    e2 = max(dev(ghost(3), turn(q0, 2._R8*a)), dev(ghost(-1), turn(q0, -2._R8*a)))
    call check(e2 <= 1.e-14_R8, 'W2 '//label//': second ghosts, turned by +2d and -2d', e2)
    call check(scalars_only(), 'W3 '//label//': scalars copied to both layers, bit for bit', 0._R8)
  end subroutine wedge_legs

  !> rho, T and n of the four k ghosts are the cell's
  logical function scalars_only()
    integer :: k
    scalars_only = .true.
    do k = -1, 3
      if (k == 1) cycle
      if (any(grid%blk(1)%cond_phase(1)%prim([1,11,12],1,1,k) /= q0([1,11,12]))) scalars_only = .false.
    end do
  end function scalars_only

  !> A wedge of angle a about x: the face normals of faces 5 (at -a/2) and 6 (at +a/2), toward growing k
  subroutine wedge(a)
    real(R8), intent(in) :: a
    delthe = a
    grid%blk(1)%dir(3)%f(1,1,0)%N = n5(a)
    grid%blk(1)%dir(3)%f(1,1,1)%N = n6(a)
    grid%blk(1)%dir(2)%f(1,0,1)%N = [0._R8, 1._R8, 0._R8]
  end subroutine wedge

  function n5(a) result(n)
    real(R8), intent(in) :: a
    real(R8) :: n(3)
    n = [0._R8, sin(0.5_R8*a), cos(0.5_R8*a)]
  end function n5

  function n6(a) result(n)
    real(R8), intent(in) :: a
    real(R8) :: n(3)
    n = [0._R8, -sin(0.5_R8*a), cos(0.5_R8*a)]
  end function n6

  !> One 200 record of the cell (1,1,1)
  subroutine record(r, f, code)
    integer, intent(in) :: r, f, code
    grid%bc(r)%b = 1 ; grid%bc(r)%i = 1 ; grid%bc(r)%j = 1 ; grid%bc(r)%k = 1
    grid%bc(r)%f = f ; grid%bc(r)%p = 1 ; grid%bc(r)%type = code
  end subroutine record

  !> Both ghost layers from the cell state q
  subroutine fill(q)
    real(R8), intent(in) :: q(12)
    grid%blk(1)%cond_phase(1)%prim = 0._R8
    grid%blk(1)%cond_phase(1)%prim(:,1,1,1) = q
    grid%blk(1)%cond_phase(1)%inj = .false.
    call compute_ghost(grid, 1)
    call fill_second_ghost(grid, 1)
  end subroutine fill

  !> The ghost at k (cell (1,1,k))
  function ghost(k) result(q)
    integer, intent(in) :: k
    real(R8) :: q(12)
    q = grid%blk(1)%cond_phase(1)%prim(:,1,1,k)
  end function ghost

  !> The largest difference of two states, over the largest component of the reference
  function dev(a, b) result(e)
    real(R8), intent(in) :: a(12), b(12)
    real(R8) :: e
    e = maxval(abs(a(1:10) - b(1:10))) / maxval(abs(b(1:10)))
  end function dev

  !> The state q under the orthogonal map m: velocity m u, tensor m P m^T
  function apply(q, m) result(r)
    real(R8), intent(in) :: q(12), m(3,3)
    real(R8) :: r(12), P(3,3)
    r = q
    r(2:4) = matmul(m, q(2:4))
    P = reshape([q(5), q(6), q(7), q(6), q(8), q(9), q(7), q(9), q(10)], [3, 3])
    P = matmul(m, matmul(P, transpose(m)))
    r(5:10) = [P(1,1), P(1,2), P(1,3), P(2,2), P(2,3), P(3,3)]
  end function apply

  !> The state turned about x by a: (y, z) -> (cos a y - sin a z, sin a y + cos a z)
  function turn(q, a) result(r)
    real(R8), intent(in) :: q(12), a
    real(R8) :: r(12)
    r = apply(q, reshape([1._R8, 0._R8, 0._R8, 0._R8, cos(a), sin(a), 0._R8, -sin(a), cos(a)], [3, 3]))
  end function turn

  !> The state mirrored about the plane of unit normal n: H = I - 2 n n^T
  function mirror(q, n) result(r)
    real(R8), intent(in) :: q(12), n(3)
    real(R8) :: r(12), H(3,3)
    integer  :: a, b
    do b = 1, 3
      do a = 1, 3
        H(a,b) = merge(1._R8, 0._R8, a == b) - 2._R8*n(a)*n(b)
      end do
    end do
    r = apply(q, H)
  end function mirror

  subroutine check(ok, what, e)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    real(R8),         intent(in) :: e
    if (ok) then
      write(*,'(A,A,A,ES10.3,A)') '  PASS  ', what, '  (', e, ')'
    else
      write(*,'(A,A,A,ES10.3,A)') '  FAIL  ', what, '  (', e, ')'
      nfail = nfail + 1
    endif
  end subroutine check

end program test_wedge_ghost
