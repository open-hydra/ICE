!> Unit test of a periodic sector (ICE_Mod_Sector, Lib_Ghost, Mod_Fluxes): one 3-D block of 1 x 1 x NK cells, the
!> sector of 0.6 rad about the x axis between r = 0.5 and 1, its k faces 200, one AG family; NK = 3, then NK = 1 (a
!> sector one cell wide, as a block of a 3-D mesh of several blocks can be: its second ghosts are its first ghosts
!> turned again). No solver, no setup but setup_sectors itself. A cell m of the column's periodic extension, m in
!> -1..NK+2, is the cell mb = 1 + modulo(m - 1, NK) turned by w*0.6, w = (m - mb)/NK.
!>   S1 setup_sectors: the two 200 records become connections (201) to the cell at the other end of the column, face 5
!>      to (1,1,NK) face 6 turned by -0.6, face 6 to (1,1,1) face 5 turned by +0.6; the block's angle is 0.6, the
!>      azimuths of its cells -1..NK+2 and of its faces 0..NK those of the extension, to 1e-14
!>   S2 the ghosts of the two ends (compute_ghost, fill_second_ghost) from a state with swirl and shear that differs
!>      from cell to cell: the cells -1, 0, NK+1, NK+2 of the extension, the velocity as a vector and the tensor as
!>      R P R^T, to 1e-14; rho, T, n bit for bit
!>   S3 the states of the k faces (sector_reconstruction), for MK, IG and AG: an axisymmetric column (one
!>      cylindrical state, turned to each cell's azimuth, the ghosts the cells of the extension) gives on every k
!>      face, the two seams included, the same state on both sides, the cylindrical state turned onto the face, to
!>      1e-14 of the state
!> setup_sectors refuses an AG family on a sector (its tensor is kept realisable only through its diagonal in the
!> frame of the mesh): S1 runs with the family declared IG, and S2, S3 check the AG ghosts and face states as
!> machinery, which no run reaches while AG is refused. The turns are computed here with matrices, independently of
!> the library. Prints every assertion and exits non-zero if any failed.
program test_sector_fill
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Global_m,           only: ngroups, ncond, nbase, mat_of, solid_of
  use ICE_Advanced_Types_m,   only: ICE_domain_type
  use ICE_Config_Types_m,     only: obj_time_scheme, condensed_phase_t
  use ICE_Mod_Metrics,        only: meshType
  use ICE_Mod_Sector,         only: setup_sectors
  use ICE_Lib_Ghost,          only: compute_ghost, fill_second_ghost
  use ICE_Mod_Fluxes,         only: sector_reconstruction
  use ICE_Lib_Model,          only: check_prim
  use ICE_Lib_MK,             only: check_prim_MK
  use ICE_Lib_IG,             only: check_prim_IG
  use ICE_Lib_AG,             only: check_prim_AG
  use ICE_Lib_Limiters,       only: assign_limiter
  implicit none
  real(R8), parameter :: ANG = 0.6_R8, R1 = 0.5_R8, R2 = 1.0_R8
  type(ICE_domain_type)   :: grid
  type(condensed_phase_t) :: mat
  integer               :: nfail = 0, NK
  character(len=8)      :: tag
  real(R8), allocatable :: q(:,:)

  ngroups = 1
  allocate(ncond(1), nbase(1), mat_of(1), solid_of(1))
  ncond = 12 ; nbase = 12 ; mat_of = 1 ; solid_of = .false.
  allocate(obj_time_scheme%model(1))
  obj_time_scheme%model(1) = 'AG'
  meshType = 3
  mat%cs_al = 1000._R8 ; mat%rho_al = 1000._R8
  call assign_limiter('vanleer')

  call column(3)
  call column(1)

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_sector_fill: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_sector_fill: PASS'

contains

  !> S1..S3 on a column of n cells
  subroutine column(n)
    integer, intent(in) :: n
    integer  :: k, m, idx(4)
    real(R8) :: err, e, g(12,4)
    character(len=4) :: cn
    NK = n
    write(cn,'(I0)') NK
    tag = 'NK='//trim(cn)//' '
    if (allocated(grid%blk)) deallocate(grid%blk)
    if (allocated(grid%bc))  deallocate(grid%bc)
    grid%nb = 1
    allocate(grid%blk(1))
    grid%blk(1)%dim = [1, 1, NK]
    allocate(grid%blk(1)%node(-1:2, -1:2, -1:NK+1), grid%blk(1)%dl(0:2, 0:2, 0:NK+1))
    call sector_nodes()
    do k = 0, NK + 1
      grid%blk(1)%dl(:,:,k)%c(1) = 1._R8 ; grid%blk(1)%dl(:,:,k)%c(2) = 1._R8 ; grid%blk(1)%dl(:,:,k)%c(3) = 1._R8
    end do
    allocate(grid%blk(1)%cond_phase(1))
    allocate(grid%blk(1)%cond_phase(1)%prim(12,-1:3,-1:3,-1:NK+2), grid%blk(1)%cond_phase(1)%inj(-1:3,-1:3,-1:NK+2))
    grid%blk(1)%cond_phase(1)%inj = .false.
    allocate(grid%bc(2))
    grid%n_local_bc   = 2
    grid%local_bc_grp = [1, 2]
    grid%grp_first    = [1, 3]
    call record(1, 1, 5)
    call record(2, NK, 6)

    ! S1 (the family declared IG: setup_sectors refuses AG on a sector)
    nbase = 7
    call setup_sectors(grid, 1)
    nbase = 12
    call check(abs(grid%blk(1)%sang - ANG) <= 1.e-14_R8, trim(tag)//' S1 the block is a sector of 0.6 rad', &
               abs(grid%blk(1)%sang - ANG))
    call check(all([grid%bc(1)%type, grid%bc(1)%bs, grid%bc(1)%is, grid%bc(1)%js, grid%bc(1)%ks, grid%bc(1)%fs] == &
                   [201, 1, 1, 1, NK, 6]) .and. abs(grid%bc(1)%turn + ANG) <= 1.e-14_R8 .and. &
               all([grid%bc(2)%type, grid%bc(2)%bs, grid%bc(2)%is, grid%bc(2)%js, grid%bc(2)%ks, grid%bc(2)%fs] == &
                   [201, 1, 1, 1, 1, 5]) .and. abs(grid%bc(2)%turn - ANG) <= 1.e-14_R8, &
               trim(tag)//' S1 face 5 a connection to (1,1,NK) face 6 turned by -0.6, face 6 to (1,1,1) face 5 by +0.6', &
               0._R8)
    err = 0._R8
    do m = -1, NK + 2
      err = max(err, abs(grid%blk(1)%thc(1,1,m) - ANG*((m - 0.5_R8)/NK - 0.5_R8)))
    end do
    do m = 0, NK
      err = max(err, abs(grid%blk(1)%thf(1,1,m) - ANG*(real(m, R8)/NK - 0.5_R8)))
    end do
    call check(err <= 1.e-14_R8, trim(tag)//' S1 the azimuths of the cells -1..NK+2 and of the faces 0..NK', err)

    ! S2: rho, u, v, w, P11, P12, P13, P22, P23, P33, T, n, different in each cell, P positive definite
    if (allocated(q)) deallocate(q)
    allocate(q(12,1:NK))
    do k = 1, NK
      q(:,k) = [1.3_R8 + 0.1_R8*k, 0.7_R8, -0.4_R8 + 0.2_R8*k, 2.1_R8 - 0.3_R8*k, 2.0_R8, 0.3_R8, &
                -0.5_R8 + 0.1_R8*k, 1.5_R8, 0.4_R8 - 0.1_R8*k, 1.2_R8 + 0.1_R8*k, 300._R8 + k, 1.e9_R8*k]
      grid%blk(1)%cond_phase(1)%prim(:,1,1,k) = q(:,k)
    end do
    call compute_ghost(grid, 1)
    call fill_second_ghost(grid, 1)
    err = max(dev(cell(0), ext(q, 0)), dev(cell(NK+1), ext(q, NK+1)))
    call check(err <= 1.e-14_R8, trim(tag)//' S2 first ghosts: face 5 the cell NK turned by -0.6, face 6 the cell 1 '// &
               'by +0.6', err)
    err = max(dev(cell(-1), ext(q, -1)), dev(cell(NK+2), ext(q, NK+2)))
    call check(err <= 1.e-14_R8, trim(tag)//' S2 second ghosts: the cells -1 and NK+2 of the extension', err)
    idx = [-1, 0, NK+1, NK+2]
    e = 0._R8
    do m = 1, 4
      g(:,m) = cell(idx(m))
      if (any(g([1,11,12],m) /= q([1,11,12], 1 + modulo(idx(m) - 1, NK)))) e = 1._R8
    end do
    call check(e == 0._R8, trim(tag)//' S2 rho, T, n of the four ghosts copied bit for bit', e)

    ! S3
    check_prim => check_prim_MK
    call faces([1.3_R8, 0.7_R8, -0.4_R8, 2.1_R8, 300._R8, 1.e9_R8], 6, 'MK')
    check_prim => check_prim_IG
    call faces([1.3_R8, 0.7_R8, -0.4_R8, 2.1_R8, 0.8_R8, 300._R8, 1.e9_R8], 7, 'IG')
    check_prim => check_prim_AG
    call faces([1.3_R8, 0.7_R8, -0.4_R8, 2.1_R8, 2.0_R8, 0.3_R8, -0.5_R8, 1.5_R8, 0.4_R8, 1.2_R8, 300._R8, &
                1.e9_R8], 12, 'AG')
  end subroutine column

  !> The cell m of the periodic extension of the column x(:,1:NK): the cell 1 + modulo(m - 1, NK) turned by w ANG
  function ext(x, m) result(y)
    real(R8), intent(in) :: x(:,:)
    integer,  intent(in) :: m
    real(R8) :: y(size(x,1))
    integer  :: mb
    mb = 1 + modulo(m - 1, NK)
    y = turn(x(:,mb), ANG*((m - mb)/NK))
  end function ext

  !> S3 for the cylindrical state qc of nb slots: every k face 0..NK, its stencil the cells k-1..k+2 (the ghosts the
  !> cells of the extension, as S2's fill gives them)
  subroutine faces(qc, nb, label)
    real(R8),         intent(in) :: qc(:)
    integer,          intent(in) :: nb
    character(len=*), intent(in) :: label
    real(R8) :: st(nb,-1:NK+2), pl(nb), pr(nb), ex(nb), eq, ef, sc
    integer  :: kf, m, nv
    nv = nb - 2                           ! the slots before T and n
    sc = maxval(abs(qc(1:nv)))
    do m = 1, NK
      st(:,m) = turn(qc, grid%blk(1)%thc(1,1,m))
    end do
    st(:,-1)   = ext(st(:,1:NK), -1)   ; st(:,0)    = ext(st(:,1:NK), 0)
    st(:,NK+1) = ext(st(:,1:NK), NK+1) ; st(:,NK+2) = ext(st(:,1:NK), NK+2)
    eq = 0._R8 ; ef = 0._R8
    do kf = 0, NK
      call sector_reconstruction(st(:,kf-1), st(:,kf), st(:,kf+1), st(:,kf+2), grid%blk(1)%thc(1,1,kf-1:kf+2), &
                                 grid%blk(1)%thf(1,1,kf), nb, 1._R8, 1._R8, 1._R8, 0.5_R8, 0.5_R8, pl, pr, 1._R8, &
                                 mat, .false., [1, 1, 1, kf, 6])
      ex = turn(qc, grid%blk(1)%thf(1,1,kf))
      eq = max(eq, maxval(abs(pl(1:nv) - pr(1:nv)))/sc, maxval(abs(pl(nv+1:) - pr(nv+1:))/abs(qc(nv+1:))))
      ef = max(ef, maxval(abs(pl(1:nv) - ex(1:nv)))/sc, maxval(abs(pr(1:nv) - ex(1:nv)))/sc, &
               maxval(abs(pl(nv+1:) - qc(nv+1:))/abs(qc(nv+1:))))
    end do
    call check(eq <= 1.e-14_R8, trim(tag)//' S3 '//label//': axisymmetric column, the two states of every k face equal', eq)
    call check(ef <= 1.e-14_R8, trim(tag)//' S3 '//label//': ... and the cylindrical state turned onto the face', ef)
  end subroutine faces

  !> The nodes: x = 0, 1; r = R1, R2; azimuths -ANG/2 + k ANG/NK
  subroutine sector_nodes()
    integer  :: i, j, kk
    real(R8) :: t, r
    do kk = 0, NK ; do j = 0, 1 ; do i = 0, 1
      t = -0.5_R8*ANG + ANG*kk/NK
      r = merge(R1, R2, j == 0)
      grid%blk(1)%node(i,j,kk)%c = [real(i, R8), r*cos(t), r*sin(t)]
    end do ; end do ; end do
  end subroutine sector_nodes

  function cell(k) result(c)
    integer, intent(in) :: k
    real(R8) :: c(12)
    c = grid%blk(1)%cond_phase(1)%prim(:,1,1,k)
  end function cell

  !> The state x (6, 7 or 12 slots) turned about x by a: velocity slots 2:4, with 12 slots the tensor 5:10 as R P R^T
  function turn(x, a) result(y)
    real(R8), intent(in) :: x(:), a
    real(R8) :: y(size(x)), R(3,3), P(3,3)
    R = reshape([1._R8, 0._R8, 0._R8, 0._R8, cos(a), sin(a), 0._R8, -sin(a), cos(a)], [3,3])
    y = x
    y(2:4) = matmul(R, x(2:4))
    if (size(x) == 12) then
      P = reshape([x(5), x(6), x(7), x(6), x(8), x(9), x(7), x(9), x(10)], [3,3])
      P = matmul(R, matmul(P, transpose(R)))
      y(5:10) = [P(1,1), P(1,2), P(1,3), P(2,2), P(2,3), P(3,3)]
    end if
  end function turn

  !> The largest difference of a and b (12 slots) in the slots 1..10 over their scale, and in T and n over theirs
  real(R8) function dev(a, b)
    real(R8), intent(in) :: a(:), b(:)
    dev = max(maxval(abs(a(1:10) - b(1:10)))/maxval(abs(b(1:10))), maxval(abs(a(11:12) - b(11:12))/abs(b(11:12))))
  end function dev

  !> One 200 record of the cell (1,1,k) on face f
  subroutine record(r, k, f)
    integer, intent(in) :: r, k, f
    grid%bc(r)%b = 1 ; grid%bc(r)%i = 1 ; grid%bc(r)%j = 1 ; grid%bc(r)%k = k
    grid%bc(r)%f = f ; grid%bc(r)%p = 1 ; grid%bc(r)%type = 200
  end subroutine record

  subroutine check(ok, what, val)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    real(R8),         intent(in) :: val
    if (ok) then
      write(*,'(A,ES10.2,A)') '   OK   '//what//' (', val, ')'
    else
      write(*,'(A,ES10.2,A)') '   FAIL '//what//' (', val, ')'
      nfail = nfail + 1
    endif
  end subroutine check

end program test_sector_fill
