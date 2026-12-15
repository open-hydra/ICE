!> Unit test of a cut-overlap mesh's exchange with a coupler (ICE_Mod_Exchange), of the group rules of the step that
!> the exchange reads, and of the time step of its cut cells, on the stored pairs of test/Cut, each read through
!> Setup_BC and Setup_Cut on its mesh as test_cut_reader reads them. Two MK families: 1 burns (Beckstead, without a
!> residue, generating into 2), 2 is inert.
!>   X1 cut_class, holder_of and cell_volume on MK-box against its unit/expect.txt: the class, the holder (0 0 0 for a
!>      retired cell), at a holder the group's volume, the sum of its two members' volumes as ICE holds them (the open
!>      one of a cut member, the mesh's of an active one) bit for bit, the file's sum within 1e-9 of it, the cell's own
!>      volume elsewhere (the open one of a cut cell); on the same mesh read without its cut file 0, the cell itself and
!>      its volume
!>   X2 add_birth_rate at a group's holder, then add_births and one Euler update (state_update): the group gains the
!>      rate times its volume times dt (to 1e-15 of it), its two members hold the same state bit for bit, the cells
!>      of the other groups do not move
!>   X3 fold_groups, through exchange_rate: at the holder the members' source, heat and generated mass weighted by
!>      their volumes over the group's, at the other member 0; members alike: the holder's kept bit for bit
!>   X4 gen_birth, time-accurate: what the two members of a group generated is born at the holder for the group, the
!>      generation family's group gaining dt times the members' gen_due weighted by their volumes (to 1e-14), both
!>      members alike, gen_due cleared
!>   X5 burnout_switch: the removals of a group's two members recorded at the holder per unit volume of the group, on
!>      top of what it held, the other member's 0; both members emptied; a retired cell holding drops of the removal
!>      size kept bit for bit, nothing removed or generated there
!>   T1 compute_dt on MK-aligned (2-D, one cell 1e-3 thick) and MK-wedge (a wedge of one degree): the cut cells, open
!>      whole with their face on the owner closed and its pieces over it, take the step of the same cell read without
!>      the cut file (to 1e-13), every active cell its step bit for bit, a retired cell 0
!>   T2 bound_empty_dt, steady, on MK-wedge, its drops swirling (w = 0.25 m/s): a lone cut cell, open whole, emptied
!>      with a birth rate takes the step of the same empty whole cell read without the cut file (to 1e-13), below
!>      the occupied cells' 1: an empty whole cell's bound has no swirl term, nor has an empty cut unit's
!>   G1 compute_ghost on MK-side, the owner's density varying cell to cell and every retired cell holding another,
!>      stale one: each retired cell takes the blend of its donors (to 1e-14), and the first ghost of each wall record of
!>      a retired cell (the records the fill takes again after the retired cells) the retired cell's new density
!> The coupled paths, on MK-box, the drops and the gas as test_combustion's where a leg burns (Gallier's aluminium,
!> combustion = direct, drag Stokes, heat-transfer Ranz-Marshall):
!>   S1 bound_burn_dt, steady, a group whose holder sees a gas of 3450 K and its other member one of 3000 K: each cell
!>      at most 0.5 rho over its burn (compute_source_'s at its state and gas), so the two members' bounds differ; then
!>      group_dt_min: both the smaller, bit for bit; a retired cell 0
!>   S2 compute_source of an inert family in a gas that varies cell to cell, then fold_groups, against the same mesh
!>      read without its cut file: exchange_rate at each group's holder and at every cell outside the groups bit for
!>      bit that of the cell without the cut file, at the other member 0, at a retired cell (stale before) 0
!>   S3 divert_burnout, steady, every cell's drops burning at a tenth of d-burnout (f = 1), from a residual of 0:
!>      each non-retired cell outside a group burns what flows out of it through its open faces of the block and its
!>      faces 400 (rho u.S summed over them, to 1e-13) over its volume; the two members of a group, one cell, what
!>      flows out of both through those faces but the one between them, over the group's volume, both alike; each
!>      cell takes back in its residual what leaves through the faces 400, nothing more but, in a group, the flux of
!>      the face between its members (out of one, into the other); the owner's 105 faces carry nothing to its burn; a
!>      retired cell burns nothing
!>   S4 gen_birth, steady, then add_births: the two members of a group gain dt times what both generated weighted by
!>      their volumes over the group's (to 1e-14), alike bit for bit
!>   S5 compute_source then gen_accumulate, time-accurate, a Beckstead family: the holder generates nu-gen times its
!>      burn (to 1e-15), the other member (a stale burn before) the same bit for bit, a retired cell (a stale burn
!>      before) nothing
!>   S6 bound_empty_dt, a group and a lone cut cell emptied with a birth rate at the holder and at the cell, the
!>      occupied cells at a step of 1 and the retired cells, occupied, at compute_dt's 0. Steady: each unit (the
!>      group's two members, the lone cell) at cfl times 2 V over the sum, over its open faces (the one between the
!>      members left out) and its pieces, of sum_c umax_c |S_c|, umax the family's largest speed (to 1e-14), below 1;
!>      the occupied cells and the retired ones as they were. Time-accurate: the global step the smaller of the two
!>      units' cfl times 2 V over the sum of |u.S| at the source's velocity (to 1e-14)
!>   S7 the steady burn-out of a group, one cell, through compute_residual: from S3's state the pieces' fluxes into the
!>      cut cells (piece_fluxes, piece_cells, as compute_bound), divert_burnout, gen_accumulate, compute_residual,
!>      gen_birth and add_births of the generation family, fold_groups. Every cut cell's residual after piece_cells the
!>      sum of its pieces' fluxes (to 1e-13 of the sum of their magnitudes, 0 without pieces). On a group with pieces
!>      whose holder is the smaller member and on one whose holder is the larger: the group's fluxes after the burn-out
!>      the sum of its pieces' fluxes (every face of G about it diverted at f = 1, the pieces carried, to 1e-13); the
!>      mass the group loses through its residual's source (the holder's residual change less the members' fluxes,
!>      over dt, times the group's volume) is what the coupler reads as burnt (- source times cell_volume, to 1e-13);
!>      nu-gen times it is what the generation family's group gains and what exchange_rate reports generated (to 1e-13)
!> Legs, each its own run of this program with the leg as its argument, on MK-box: add_birth, add_birth_rate,
!> add_absorption_rate and add_removal_rate at a group's other member and at a retired cell: exit status not 0 and the
!> line of the stop, its block the block's index.
!> Prints every assertion and exits non-zero if any failed.
program test_cut_exchange
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Global_m,          only: ngroups, ncond, ncond_max, nbase, mat_of, solid_of, ICE_phase_prefix, nrk, burn_dt_factor, &
                                   ndir
  use ICE_Advanced_Types_m,  only: ICE_domain_type
  use ICE_Config_Types_m,    only: obj_condensed, obj_time_scheme, obj_space_scheme, condensed_phase_t, COMB_DIRECT
  use ICE_Mod_Allocate_Data, only: Allocate_Block
  use ICE_Mod_Metrics,       only: setup_metrics
  use ICE_IO_BC,             only: Setup_BC
  use ICE_IO_Cut,            only: Setup_Cut
  use ICE_Lib_Model,         only: assign_all, model_prim_2_cons
  use ICE_Lib_Residual,      only: add_births, compute_residual, zero_residual
  use ICE_Lib_Newstate,      only: state_copy, state_update
  use ICE_Mod_Sources,       only: gen_birth, burnout_switch, compute_source, compute_source_, gen_accumulate, &
                                   bound_burn_dt
  use ICE_Mod_dt,            only: compute_dt, bound_empty_dt, group_dt_min
  use ICE_Mod_BC_Fluxes,     only: divert_save, divert_burnout, piece_fluxes, piece_cells
  use ICE_Lib_Riemann,       only: assign_riemann
  use ICE_Lib_Limiters,      only: assign_limiter
  use ICE_Lib_Drag,          only: assign_drag
  use ICE_Lib_Heat,          only: assign_heat
  use ICE_Lib_Ghost,         only: compute_ghost
  use ICE_Mod_GhostExchange, only: build_local_bc_index
  use ICE_Parameters_m,      only: guide
  use ICE_Mod_Exchange
  use Lib_ORION_data,        only: orion_data
  implicit none
  real(R8), parameter :: RHO = 1000._R8, CP = 1000._R8
  ! Gallier and Godfroy's aluminium and gas (test_combustion): drops of D0 at T_sat, a gas at PG of TG, or TC
  real(R8), parameter :: TSAT = 2791._R8, D0 = 120.e-6_R8, SLIP = 5._R8, TG = 3450._R8, TC = 3000._R8
  real(R8), parameter :: MU = 9.1e-5_R8, PR = 0.4_R8, GAM = 1.16_R8, CPG = 2000._R8, PG = 8.71e6_R8
  real(R8), parameter :: RG = CPG*(GAM - 1._R8)/GAM, KG = MU*CPG/PR
  character(len=512) :: exe, leg
  integer :: nfail = 0

  call setup_materials()
  call get_command_argument(0, exe)
  call get_command_argument(1, leg)
  if (len_trim(leg) > 0) then
    call run_leg(trim(leg))
    stop
  endif

  call accessors()
  call birth_rate_step()
  call fold()
  call births_of_groups()
  call burnout()
  call steps('aligned')
  call steps('wedge')
  call empty_steps_wedge()
  call refill()
  call burn_bound()
  call source_fold()
  call diverted()
  call steady_births()
  call accumulate()
  call empty_bound()
  call group_burnout()

  call leg_stopped('birth-partner',  'add_birth',           'member')
  call leg_stopped('birth-retired',  'add_birth',           'retired')
  call leg_stopped('rate-partner',   'add_birth_rate',      'member')
  call leg_stopped('rate-retired',   'add_birth_rate',      'retired')
  call leg_stopped('absorb-partner', 'add_absorption_rate', 'member')
  call leg_stopped('absorb-retired', 'add_absorption_rate', 'retired')
  call leg_stopped('remove-partner', 'add_removal_rate',    'member')
  call leg_stopped('remove-retired', 'add_removal_rate',    'retired')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_cut_exchange: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_cut_exchange: PASS'

contains

  !> Two MK materials of constant properties, one family each: 1 burns (Beckstead, T-ign 2350 K) and generates into 2
  subroutine setup_materials()
    integer :: f
    ngroups = 2
    allocate(ncond(2), nbase(2), mat_of(2), solid_of(2))
    ncond    = 6
    nbase    = 6
    mat_of   = [1, 2]
    solid_of = .false.
    nrk      = 1
    allocate(obj_time_scheme%model(2))
    obj_time_scheme%model = 'MK'
    allocate(obj_condensed(2))
    do f = 1, 2
      obj_condensed(f)%name   = achar(iachar('A') + f - 1)
      obj_condensed(f)%rho_al = RHO
      obj_condensed(f)%cs_al  = CP
    enddo
    obj_condensed(1)%combSelect = 1
    obj_condensed(1)%nBurn      = 1.8_R8
    obj_condensed(1)%Tign       = 2350._R8
    obj_condensed(1)%lv_al      = 10.8e6_R8
    obj_condensed(1)%genFam     = 2
    obj_condensed(1)%nuGen      = 1.89_R8
    obj_condensed(1)%dGen       = 1.e-6_R8
  end subroutine setup_materials


  !> The mesh of a pair (INPUT/<pair>-mesh.txt: the number of blocks and, on a wedge, its angle in degrees; per block
  !> its cells along i, j, k and its nodes along x, y (r on a wedge), z), its metrics, an empty BC table of its size, a
  !> drops' state in every cell of both families; with cut, its BC file and its cut file read
  subroutine build(pair, grid, cut)
    character(len=*),      intent(in)    :: pair
    type(ICE_domain_type), intent(inout) :: grid
    logical,               intent(in)    :: cut
    type(orion_data) :: io
    character(len=256) :: head
    integer :: u, nb, b, n(3), i, j, k, nbound, ios, p
    real(R8) :: deg, t
    real(R8), allocatable :: x(:), y(:), z(:)

    open(newunit=u, file='INPUT/'//pair//'-mesh.txt', status='old', action='read')
    read(u, '(A)') head
    deg = 0._R8
    read(head, *, iostat=ios) nb, deg
    if (ios /= 0) then
      deg = 0._R8
      read(head, *) nb
    endif
    grid%nb = nb
    allocate(grid%blk(nb), io%block(nb))
    nbound = 0
    do b = 1, nb
      read(u, *) n
      allocate(x(0:n(1)), y(0:n(2)), z(0:n(3)))
      read(u, *) x
      read(u, *) y
      read(u, *) z
      io%block(b)%Ni = n(1) ; io%block(b)%Nj = n(2) ; io%block(b)%Nk = n(3)
      allocate(io%block(b)%mesh(3, 0:n(1), 0:n(2), 0:n(3)))
      do k = 0, n(3) ; do j = 0, n(2) ; do i = 0, n(1)
        if (deg > 0._R8) then
          t = deg*(acos(-1._R8)/180._R8)*(real(k, R8) - 0.5_R8)
          io%block(b)%mesh(:, i, j, k) = [x(i), y(j)*cos(t), y(j)*sin(t)]
        else
          io%block(b)%mesh(:, i, j, k) = [x(i), y(j), z(k)]
        endif
      enddo ; enddo ; enddo
      deallocate(x, y, z)
      grid%blk(b)%dim = n
      call Allocate_Block(grid%blk(b), n)
      grid%blk(b)%ib = b
      nbound = nbound + 2*(n(2)*n(3) + n(1)*n(3) + n(1)*n(2))
      do p = 1, ngroups
        do k = lbound(grid%blk(b)%cond_phase(p)%prim, 4), ubound(grid%blk(b)%cond_phase(p)%prim, 4)
        do j = lbound(grid%blk(b)%cond_phase(p)%prim, 3), ubound(grid%blk(b)%cond_phase(p)%prim, 3)
        do i = lbound(grid%blk(b)%cond_phase(p)%prim, 2), ubound(grid%blk(b)%cond_phase(p)%prim, 2)
          grid%blk(b)%cond_phase(p)%prim(:, i, j, k) = drops()
        enddo ; enddo ; enddo
        grid%blk(b)%cond_phase(p)%source   = 0._R8
        grid%blk(b)%cond_phase(p)%residual = 0._R8
        grid%blk(b)%cond_phase(p)%heat     = 0._R8
        grid%blk(b)%cond_phase(p)%burn     = 0._R8
        grid%blk(b)%cond_phase(p)%removed  = 0._R8
        grid%blk(b)%cond_phase(p)%gen_rate = 0._R8
        grid%blk(b)%cond_phase(p)%gen_due  = 0._R8
        grid%blk(b)%cond_phase(p)%tau      = 1.e30_R8
        grid%blk(b)%cond_phase(p)%dt       = 1.e-3_R8
      enddo
    enddo
    close(u)
    call setup_metrics(grid, io)
    allocate(grid%bc(nbound*ngroups), grid%n_bf(nb, 6))
    if (.not. cut) return
    ICE_phase_prefix = pair//'-'
    call Setup_BC(grid, 1)
    call Setup_Cut(grid)
    if (.not. allocated(grid%cut)) then
      write(*,'(A)') 'test_cut_exchange: '//pair//': no cut file read'
      error stop 2
    endif
  end subroutine build


  !> An MK state: 0.1 kg/m^3 of drops moving at (1, 0.5, 0.25) m/s at 3000 K, 1e9 drops per m^3
  pure function drops() result(q)
    real(R8) :: q(6)
    q = [0.1_R8, 1._R8, 0.5_R8, 0.25_R8, 3000._R8, 1.e9_R8]
  end function drops


  !> X1
  subroutine accessors()
    type(ICE_domain_type), target :: grid, plain
    character(len=512) :: line
    character(len=8)   :: tag
    integer  :: u, ios, c(4), cls, hold(3), mate(3), h(3), bad(3), i, j, k, b, nfile, nsum
    real(R8) :: v, vg, x(3), want, worst

    call build('box', grid, .true.)
    bad = 0
    nfile = 0 ; nsum = 0 ; worst = 0._R8
    open(newunit=u, file='INPUT/box-expect.txt', status='old', action='read')
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      read(line, *) tag
      if (trim(tag) /= 'C') cycle
      read(line, *) tag, c, cls, hold, mate, v, vg, x
      associate (blk => grid%blk(c(1)))
        if (cut_class(blk, c(2), c(3), c(4)) /= cls) bad(1) = bad(1) + 1
        call holder_of(blk, c(2), c(3), c(4), h(1), h(2), h(3))
        if (any(h /= hold)) bad(2) = bad(2) + 1
        want = v
        if (cls /= 1) want = blk%vol(c(2), c(3), c(4))
        if (any(mate /= 0) .and. all(hold == c(2:4))) then
          want = blk%vol(c(2), c(3), c(4)) + blk%vol(mate(1), mate(2), mate(3))
          nsum = nsum + 1
          worst = max(worst, abs(vg/want - 1._R8))
          if (.not. abs(vg/want - 1._R8) <= 1.e-9_R8) nfile = nfile + 1
        endif
        if (cell_volume(blk, c(2), c(3), c(4)) /= want) bad(3) = bad(3) + 1
      end associate
    enddo
    close(u)
    call check(bad(1) == 0, 'X1 cut_class: the class of every cell of the cut file')
    call check(bad(2) == 0, 'X1 holder_of: the holder of every cell of the cut file, 0 0 0 for a retired cell')
    call check(bad(3) == 0, 'X1 cell_volume: at the '//trim(i2s(nsum))//' holders the sum of the members'' volumes '// &
               'as ICE holds them, bit for bit, the cell''s own elsewhere ('//trim(i2s(bad(3)))//' off)')
    call check(nsum > 0 .and. nfile == 0, 'X1 the file''s group volumes within 1e-9 of those sums (worst '// &
               e3(worst)//')')
    call build('box', plain, .false.)
    bad = 0
    do b = 1, plain%nb
      do k = 1, plain%blk(b)%dim(3) ; do j = 1, plain%blk(b)%dim(2) ; do i = 1, plain%blk(b)%dim(1)
        if (cut_class(plain%blk(b), i, j, k) /= 0) bad(1) = bad(1) + 1
        call holder_of(plain%blk(b), i, j, k, h(1), h(2), h(3))
        if (any(h /= [i, j, k])) bad(2) = bad(2) + 1
        if (cell_volume(plain%blk(b), i, j, k) /= plain%blk(b)%vol(i, j, k)) bad(3) = bad(3) + 1
      enddo ; enddo ; enddo
    enddo
    call check(all(bad == 0), 'X1 without a cut: class 0, the cell itself, its volume')
  end subroutine accessors


  !> X2
  subroutine birth_rate_step()
    type(ICE_domain_type), target :: grid
    type(ICE_domain_type)         :: before
    real(R8) :: pk(6), dt, gain, want, vh, vm, vg
    integer  :: g, h(4), m(4), bad, b

    call build('box', grid, .true.)
    call assign_all(2)
    dt = 1.e-3_R8
    pk = [100._R8, 30._R8, 20._R8, 10._R8, 3.e8_R8, 1.e12_R8]
    g  = 1
    h  = grid%cut%grp_hold(:, g)
    m  = grid%cut%grp_mate(:, g)
    call clear_import_rates(grid, 2)
    call add_birth_rate(grid%blk(h(1)), 2, h(2), h(3), h(4), pk)
    call state_copy(grid)
    before = grid
    call add_births(grid, 2)
    call state_update(grid, 2, 1)
    vh = grid%blk(h(1))%vol(h(2), h(3), h(4))
    vm = grid%blk(m(1))%vol(m(2), m(3), m(4))
    vg = grid%cut%grp_vol(g)
    gain = (grid%blk(h(1))%cond_phase(2)%prim(1, h(2), h(3), h(4)) - &
            before%blk(h(1))%cond_phase(2)%prim(1, h(2), h(3), h(4)))*vh + &
           (grid%blk(m(1))%cond_phase(2)%prim(1, m(2), m(3), m(4)) - &
            before%blk(m(1))%cond_phase(2)%prim(1, m(2), m(3), m(4)))*vm
    want = pk(1)*dt*vg
    call check(abs(gain - want) <= 1.e-15_R8*want, 'X2 add_birth_rate at a holder: the group gains rate x V_grp x dt '// &
               '(off by '//e3(abs(gain - want)/want)//' of it)')
    call check(all(grid%blk(h(1))%cond_phase(2)%prim(:, h(2), h(3), h(4)) == &
                   grid%blk(m(1))%cond_phase(2)%prim(:, m(2), m(3), m(4))), 'X2 both members hold one state, bit for bit')
    bad = 0
    do g = 2, grid%cut%ngroup
      h = grid%cut%grp_hold(:, g)
      if (abs(grid%blk(h(1))%cond_phase(2)%prim(1, h(2), h(3), h(4)) - drops_rho()) > 4._R8*epsilon(1._R8)*drops_rho()) &
        bad = bad + 1
    enddo
    do b = 1, grid%nb
      if (any(grid%blk(b)%cond_phase(1)%prim /= before%blk(b)%cond_phase(1)%prim)) bad = bad + 1
    enddo
    call check(bad == 0, 'X2 the other groups and the other family do not move')
  end subroutine birth_rate_step


  real(R8) function drops_rho()
    real(R8) :: q(6)
    q = drops()
    drops_rho = q(1)
  end function drops_rho


  !> X3
  subroutine fold()
    type(ICE_domain_type), target :: grid
    type(exchange_t) :: xh, xm
    real(R8) :: sh(6), sm(6), gh(5), gm(5), vh, vm, vg, wm, wh
    integer  :: g, h(4), m(4)

    call build('box', grid, .true.)
    g = 2
    h = grid%cut%grp_hold(:, g)
    m = grid%cut%grp_mate(:, g)
    sh = [-3._R8, -0.3_R8, 0.6_R8, -0.9_R8, -7.e6_R8, 0._R8]
    sm = [-1._R8, -0.2_R8, 0.1_R8, -0.5_R8, -2.e6_R8, 0._R8]
    gh = [1.5_R8, 0.1_R8, 0.2_R8, -0.4_R8, 2.e6_R8]
    gm = [0.5_R8, 0.3_R8, 0.1_R8, -0.2_R8, 1.e6_R8]
    grid%blk(h(1))%cond_phase(1)%source(:, h(2), h(3), h(4))   = sh
    grid%blk(m(1))%cond_phase(1)%source(:, m(2), m(3), m(4))   = sm
    grid%blk(h(1))%cond_phase(1)%gen_rate(:, h(2), h(3), h(4)) = gh
    grid%blk(m(1))%cond_phase(1)%gen_rate(:, m(2), m(3), m(4)) = gm
    grid%blk(h(1))%cond_phase(1)%heat(h(2), h(3), h(4)) = 1.1e7_R8
    grid%blk(m(1))%cond_phase(1)%heat(m(2), m(3), m(4)) = 0.3e7_R8
    call fold_groups(grid)
    vh = grid%blk(h(1))%vol(h(2), h(3), h(4))
    vm = grid%blk(m(1))%vol(m(2), m(3), m(4))
    vg = grid%cut%grp_vol(g)
    wh = vh/vg
    wm = vm/vg
    xh = exchange_rate(grid%blk(h(1)), 1, h(2), h(3), h(4))
    xm = exchange_rate(grid%blk(m(1)), 1, m(2), m(3), m(4))
    call check(near(xh%mass, -(wh*sh(1) + wm*sm(1)) - (wh*gh(1) + wm*gm(1)), 1.e-14_R8) .and. &
               near(xh%generated, wh*gh(1) + wm*gm(1), 1.e-14_R8) .and. &
               near(xh%energy, -(wh*sh(5) + wm*sm(5)) - (wh*gh(5) + wm*gm(5)), 1.e-14_R8) .and. &
               near(xh%heat, wh*1.1e7_R8 + wm*0.3e7_R8, 1.e-14_R8) .and. &
               all(abs(xh%momentum + (wh*sh(2:4) + wm*sm(2:4)) + (wh*gh(2:4) + wm*gm(2:4))) <= 1.e-14_R8), &
               'X3 exchange_rate at the holder: the members'' exchange weighted by their volumes')
    call check(xm%mass == 0._R8 .and. all(xm%momentum == 0._R8) .and. xm%energy == 0._R8 .and. &
               xm%generated == 0._R8 .and. xm%heat == 0._R8, 'X3 exchange_rate at the other member: 0')
    grid%blk(h(1))%cond_phase(1)%source(:, h(2), h(3), h(4)) = sh
    grid%blk(m(1))%cond_phase(1)%source(:, m(2), m(3), m(4)) = sh
    call fold_groups(grid)
    call check(all(grid%blk(h(1))%cond_phase(1)%source(:, h(2), h(3), h(4)) == sh), &
               'X3 members alike: the holder''s source kept bit for bit')
  end subroutine fold


  !> X4
  subroutine births_of_groups()
    type(ICE_domain_type), target :: grid
    real(R8) :: g1(6), g2(6), c0h(6), c0m(6), c1h(6), c1m(6), dt, vh, vm, vg, want(6)
    integer  :: g, h(4), m(4)

    call build('box', grid, .true.)
    obj_time_scheme%time_accurate = .true.
    dt = 1.e-3_R8
    g  = 3
    h  = grid%cut%grp_hold(:, g)
    m  = grid%cut%grp_mate(:, g)
    g1 = [2._R8, 1._R8, 0.5_R8, 0.2_R8, 7.e6_R8, 3.e10_R8]
    g2 = [4._R8, 3._R8, 0.1_R8, 0.4_R8, 9.e6_R8, 5.e10_R8]
    grid%blk(h(1))%cond_phase(1)%gen_due(:, h(2), h(3), h(4)) = g1
    grid%blk(m(1))%cond_phase(1)%gen_due(:, m(2), m(3), m(4)) = g2
    c0h = model_prim_2_cons(2, grid%blk(h(1))%cond_phase(2)%prim(:, h(2), h(3), h(4)), obj_condensed(2))
    c0m = model_prim_2_cons(2, grid%blk(m(1))%cond_phase(2)%prim(:, m(2), m(3), m(4)), obj_condensed(2))
    call gen_birth(grid)
    c1h = model_prim_2_cons(2, grid%blk(h(1))%cond_phase(2)%prim(:, h(2), h(3), h(4)), obj_condensed(2))
    c1m = model_prim_2_cons(2, grid%blk(m(1))%cond_phase(2)%prim(:, m(2), m(3), m(4)), obj_condensed(2))
    vh = grid%blk(h(1))%vol(h(2), h(3), h(4))
    vm = grid%blk(m(1))%vol(m(2), m(3), m(4))
    vg = grid%cut%grp_vol(g)
    want = dt*(vh*g1 + vm*g2)
    call check(all(abs((c1h - c0h)*vh + (c1m - c0m)*vm - want) <= 1.e-14_R8*abs(want)), &
               'X4 gen_birth: the group gains dt times what its members generated')
    call check(all(grid%blk(h(1))%cond_phase(2)%prim(:, h(2), h(3), h(4)) == &
                   grid%blk(m(1))%cond_phase(2)%prim(:, m(2), m(3), m(4))), 'X4 both members alike, bit for bit')
    call check(all(grid%blk(h(1))%cond_phase(1)%gen_due == 0._R8), 'X4 gen_due cleared')
    obj_time_scheme%time_accurate = .false.
  end subroutine births_of_groups


  !> X5
  subroutine burnout()
    type(ICE_domain_type), target :: grid
    real(R8) :: before(6), q(6), held(6), x(6), empty1, sm(6), want(6), kept(6)
    integer  :: g, h(4), m(4), r(4)

    call build('box', grid, .true.)
    call assign_all(1)
    g = 4
    h = grid%cut%grp_hold(:, g)
    m = grid%cut%grp_mate(:, g)
    before = [0.01_R8, 0.02_R8, 0.03_R8, 0.04_R8, 5.e4_R8, 0.006_R8]
    grid%blk(h(1))%cond_phase(1)%removed(:, h(2), h(3), h(4)) = before
    ! both members lose more than they hold in a step: gone
    grid%blk(h(1))%cond_phase(1)%source(1, h(2), h(3), h(4)) = -1.e3_R8
    grid%blk(m(1))%cond_phase(1)%source(1, m(2), m(3), m(4)) = -1.e3_R8
    q = drops()
    held = model_prim_2_cons(1, q, obj_condensed(1))
    r = grid%cut%ret(:, 1)
    grid%blk(r(1))%cond_phase(1)%prim(:, r(2), r(3), r(4)) = [0.1_R8, 1._R8, 0.5_R8, 0.25_R8, 3000._R8, 1.e20_R8]
    kept = grid%blk(r(1))%cond_phase(1)%prim(:, r(2), r(3), r(4))
    call burnout_switch(grid, 1)
    x = grid%blk(h(1))%cond_phase(1)%removed(:, h(2), h(3), h(4))
    empty1 = grid%blk(h(1))%cond_phase(1)%prim(1, h(2), h(3), h(4))
    ! what a member removes per unit volume: its drops, less the mass they generate (born in family 2), which is the
    ! record's sixth slot
    sm = birth_packet(2, obj_condensed(1)%nuGen*held(1), q(2:4), q(5), obj_condensed(1)%dGen)
    want = before + [held(1) - sm(1), held(2:4) - sm(2:4), held(5) - sm(5), sm(1)]
    call check(all(abs(x - want) <= 1.e-14_R8*abs(want)), &
               'X5 burnout_switch: the group''s removals at the holder, on top of what it held (off by '// &
               e3(maxval(abs(x - want)/abs(want)))//')')
    call check(all(grid%blk(m(1))%cond_phase(1)%removed(:, m(2), m(3), m(4)) == 0._R8), &
               'X5 burnout_switch: the other member''s record 0')
    call check(empty1 < drops_rho() .and. &
               all(grid%blk(h(1))%cond_phase(1)%prim(:, h(2), h(3), h(4)) == &
                   grid%blk(m(1))%cond_phase(1)%prim(:, m(2), m(3), m(4))), 'X5 both members emptied alike')
    call check(all(grid%blk(r(1))%cond_phase(1)%prim(:, r(2), r(3), r(4)) == kept) .and. &
               all(grid%blk(r(1))%cond_phase(1)%removed(:, r(2), r(3), r(4)) == 0._R8) .and. &
               all(grid%blk(r(1))%cond_phase(1)%gen_due(:, r(2), r(3), r(4)) == 0._R8), &
               'X5 a retired cell holding drops of the removal size: kept bit for bit, nothing removed or generated')
  end subroutine burnout


  !> T1 on one pair
  subroutine steps(pair)
    character(len=*), intent(in) :: pair
    type(ICE_domain_type), target :: grid, plain
    integer  :: b, i, j, k, ncut, bad_cut, bad_act, bad_ret
    real(R8) :: worst, dc, dp

    call build(pair, grid, .true.)
    call build(pair, plain, .false.)
    call assign_all(1)
    grid%iter  = 100
    plain%iter = 100
    grid%dtglobal  = 1.e5_R8
    plain%dtglobal = 1.e5_R8
    call compute_dt(1, 0.5_R8, 0, 1.e30_R8, 0._R8, grid)
    call compute_dt(1, 0.5_R8, 0, 1.e30_R8, 0._R8, plain)
    ncut = 0 ; bad_cut = 0 ; bad_act = 0 ; bad_ret = 0
    worst = 0._R8
    do b = 1, grid%nb
      do k = 1, grid%blk(b)%dim(3) ; do j = 1, grid%blk(b)%dim(2) ; do i = 1, grid%blk(b)%dim(1)
        dc = grid%blk(b)%cond_phase(1)%dt(i, j, k)
        dp = plain%blk(b)%cond_phase(1)%dt(i, j, k)
        select case (grid%blk(b)%cut_cls(i, j, k))
        case (1)
          ncut = ncut + 1
          worst = max(worst, abs(dc - dp)/dp)
          if (.not. abs(dc - dp) <= 1.e-13_R8*dp) bad_cut = bad_cut + 1
        case (2)
          if (dc /= 0._R8) bad_ret = bad_ret + 1
        case default
          if (dc /= dp) bad_act = bad_act + 1
        end select
      enddo ; enddo ; enddo
    enddo
    call check(ncut > 0 .and. bad_cut == 0, 'T1 '//pair//': the '//trim(i2s(ncut))//' cut cells step as the whole '// &
               'cells (worst '//e3(worst)//' of the step)')
    call check(bad_act == 0, 'T1 '//pair//': every active cell its step, bit for bit')
    call check(bad_ret == 0, 'T1 '//pair//': a retired cell 0')
    call check(grid%dtglobal == plain%dtglobal .or. abs(grid%dtglobal - plain%dtglobal) <= 1.e-13_R8*plain%dtglobal, &
               'T1 '//pair//': the smallest step as the whole cells''')
  end subroutine steps

  !> T2
  subroutine empty_steps_wedge()
    type(ICE_domain_type), target :: grid, plain
    real(R8) :: pk(6), dc, dp
    integer  :: q, b, c(4), lone(4)
    logical  :: accurate

    accurate = obj_time_scheme%time_accurate
    call build('wedge', grid, .true.)
    call build('wedge', plain, .false.)
    obj_time_scheme%time_accurate = .false.
    call assign_all(1)
    call steps_all(grid, 1, 1._R8)
    do b = 1, plain%nb
      plain%blk(b)%cond_phase(1)%dt = 1._R8
    enddo
    ! a cut cell in no group
    lone = 0
    do q = 1, grid%cut%ncut
      c = grid%cut%cut(:, q)
      if (all(grid%blk(c(1))%cut_mate(:, c(2), c(3), c(4)) == 0)) then
        lone = c
        exit
      endif
    enddo
    grid%blk(lone(1))%cond_phase(1)%prim(1, lone(2), lone(3), lone(4)) = 0._R8
    plain%blk(lone(1))%cond_phase(1)%prim(1, lone(2), lone(3), lone(4)) = 0._R8
    call clear_import_rates(grid, 1)
    call clear_import_rates(plain, 1)
    pk = [1._R8, 0.01_R8, 0._R8, 0._R8, 3.e5_R8, 1.e9_R8]
    call add_birth_rate(grid%blk(lone(1)), 1, lone(2), lone(3), lone(4), pk)
    call add_birth_rate(plain%blk(lone(1)), 1, lone(2), lone(3), lone(4), pk)
    call bound_empty_dt(1, 0.5_R8, grid)
    call bound_empty_dt(1, 0.5_R8, plain)
    dc = grid%blk(lone(1))%cond_phase(1)%dt(lone(2), lone(3), lone(4))
    dp = plain%blk(lone(1))%cond_phase(1)%dt(lone(2), lone(3), lone(4))
    call check(lone(1) > 0 .and. dp < 1._R8 .and. abs(dc - dp) <= 1.e-13_R8*dp, 'T2 wedge: an emptied lone cut '// &
               'cell a birth fills steps under bound_empty_dt as the same empty whole cell, '//e3(dc)//' against '// &
               e3(dp)//' (off by '//e3(abs(dc - dp)/dp)//')')
    obj_time_scheme%time_accurate = accurate
  end subroutine empty_steps_wedge


  !> G1
  subroutine refill()
    type(ICE_domain_type), target :: grid
    integer  :: b, i, j, k, r, q, n, d(4), t(4), g(3), nbad_ret, nbad_ghost, nref
    real(R8) :: want, worst

    call build('side', grid, .true.)
    call build_local_bc_index(grid)
    b = 2
    do k = lbound(grid%blk(b)%cond_phase(1)%prim, 4), ubound(grid%blk(b)%cond_phase(1)%prim, 4)
    do j = lbound(grid%blk(b)%cond_phase(1)%prim, 3), ubound(grid%blk(b)%cond_phase(1)%prim, 3)
    do i = lbound(grid%blk(b)%cond_phase(1)%prim, 2), ubound(grid%blk(b)%cond_phase(1)%prim, 2)
      grid%blk(b)%cond_phase(1)%prim(1, i, j, k) = 1._R8 + 0.01_R8*i + 0.02_R8*j + 0.03_R8*k
    enddo ; enddo ; enddo
    do r = 1, grid%cut%nret
      t = grid%cut%ret(:, r)
      grid%blk(t(1))%cond_phase(1)%prim(1, t(2), t(3), t(4)) = 7._R8
    enddo
    call compute_ghost(grid)
    nbad_ret = 0
    worst = 0._R8
    do r = 1, grid%cut%nret
      t = grid%cut%ret(:, r)
      want = 0._R8
      do q = grid%cut%ret_first(r), grid%cut%ret_first(r + 1) - 1
        d = grid%cut%ret_d(:, q)
        want = want + grid%cut%ret_w(q)*grid%blk(d(1))%cond_phase(1)%prim(1, d(2), d(3), d(4))
      enddo
      worst = max(worst, abs(grid%blk(t(1))%cond_phase(1)%prim(1, t(2), t(3), t(4)) - want)/want)
      if (.not. abs(grid%blk(t(1))%cond_phase(1)%prim(1, t(2), t(3), t(4)) - want) <= 1.e-14_R8*want) &
        nbad_ret = nbad_ret + 1
    enddo
    call check(grid%cut%nret > 0 .and. nbad_ret == 0, 'G1 side: the '//trim(i2s(grid%cut%nret))//' retired cells '// &
               'take the blend of their donors (worst '//e3(worst)//')')
    nbad_ghost = 0
    nref = 0
    do q = 1, size(grid%cut%refill)
      n = grid%cut%refill(q)
      if (grid%bc(n)%p /= 1) cycle
      nref = nref + 1
      g = [grid%bc(n)%i, grid%bc(n)%j, grid%bc(n)%k] - guide(grid%bc(n)%f, :)
      if (grid%blk(grid%bc(n)%b)%cond_phase(1)%prim(1, g(1), g(2), g(3)) /= &
          grid%blk(grid%bc(n)%b)%cond_phase(1)%prim(1, grid%bc(n)%i, grid%bc(n)%j, grid%bc(n)%k)) &
        nbad_ghost = nbad_ghost + 1
    enddo
    call check(nref > 0 .and. nbad_ghost == 0, 'G1 side: the first ghost of each of the '//trim(i2s(nref))// &
               ' records that read a retired cell holds its new density ('//trim(i2s(nbad_ghost))//' stale)')
  end subroutine refill


  !> Drag Stokes, heat-transfer Ranz-Marshall, no blowing correction (compute_source_)
  subroutine physics()
    call assign_drag('Stokes', obj_time_scheme%dragSelect)
    call assign_heat('Ranz-Marshall', obj_time_scheme%heatSelect)
    obj_time_scheme%blowSelect = 0
  end subroutine physics


  !> Gallier's aluminium burning (combustion = direct), with a residue of 60 um
  subroutine gallier(mat)
    type(condensed_phase_t), intent(inout) :: mat
    mat%rho_al = 2000._R8; mat%cs_al = 1177._R8; mat%lv_al = 10.8e6_R8; mat%emiss = 0._R8; mat%Tboil = TSAT
    mat%combSelect = COMB_DIRECT; mat%qComb = 9.53e6_R8; mat%dRes = 60.e-6_R8
  end subroutine gallier


  !> The gas at PG in every cell (allocated here), at temperature T0, or with vary at T0 + 10 (i + 2 j + 3 k) K, its
  !> velocity u; each material's fraction in it ICE alone's (default_gas_fraction)
  subroutine add_gas(grid, T0, u, vary)
    type(ICE_domain_type), intent(inout) :: grid
    real(R8),              intent(in)    :: T0, u(3)
    logical,               intent(in)    :: vary
    integer  :: b, i, j, k, n(3)
    real(R8) :: T
    do b = 1, grid%nb
      n = grid%blk(b)%dim
      if (.not. allocated(grid%blk(b)%gas_phase)) then
        allocate(grid%blk(b)%gas_phase)
        allocate(grid%blk(b)%gas_phase%prim(5, n(1), n(2), n(3)), grid%blk(b)%gas_phase%R(n(1), n(2), n(3)), &
                 grid%blk(b)%gas_phase%gam(n(1), n(2), n(3)), grid%blk(b)%gas_phase%k(n(1), n(2), n(3)), &
                 grid%blk(b)%gas_phase%mu(n(1), n(2), n(3)))
      endif
      if (.not. allocated(grid%blk(b)%gas_phase%x)) &
        allocate(grid%blk(b)%gas_phase%x(size(obj_condensed), n(1), n(2), n(3)))
      do i = 1, size(obj_condensed)
        grid%blk(b)%gas_phase%x(i,:,:,:) = default_gas_fraction(i)
      enddo
      do k = 1, n(3) ; do j = 1, n(2) ; do i = 1, n(1)
        T = T0
        if (vary) T = T0 + 10._R8*real(i + 2*j + 3*k, R8)
        call set_gas(grid%blk(b), i, j, k, PG/(RG*T), u, T, RG, GAM, MU, KG)
      enddo ; enddo ; enddo
    enddo
  end subroutine add_gas


  !> Family p's state q in every cell of grid, its ghosts too
  subroutine fill(grid, p, q)
    type(ICE_domain_type), intent(inout) :: grid
    integer,               intent(in)    :: p
    real(R8),              intent(in)    :: q(:)
    integer :: b, i, j, k
    do b = 1, grid%nb
      do k = lbound(grid%blk(b)%cond_phase(p)%prim, 4), ubound(grid%blk(b)%cond_phase(p)%prim, 4)
      do j = lbound(grid%blk(b)%cond_phase(p)%prim, 3), ubound(grid%blk(b)%cond_phase(p)%prim, 3)
      do i = lbound(grid%blk(b)%cond_phase(p)%prim, 2), ubound(grid%blk(b)%cond_phase(p)%prim, 2)
        grid%blk(b)%cond_phase(p)%prim(:, i, j, k) = q
      enddo ; enddo ; enddo
    enddo
  end subroutine fill


  !> Family p's step dt in every cell, 0 in the retired cells (as compute_dt leaves them)
  subroutine steps_all(grid, p, dt)
    type(ICE_domain_type), intent(inout) :: grid
    integer,               intent(in)    :: p
    real(R8),              intent(in)    :: dt
    integer :: b, r, c(4)
    do b = 1, grid%nb
      grid%blk(b)%cond_phase(p)%dt = dt
    enddo
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      grid%blk(c(1))%cond_phase(p)%dt(c(2), c(3), c(4)) = 0._R8
    enddo
  end subroutine steps_all


  !> S1
  subroutine burn_bound()
    type(ICE_domain_type), target :: grid
    type(condensed_phase_t) :: keep
    real(R8) :: q(6), s(6), tl, gh, bt(2), want(2), dth, dtm
    integer  :: g, h(4), m(4), c(4), e, r, nret

    keep = obj_condensed(1)
    call gallier(obj_condensed(1))
    call physics()
    call build('box', grid, .true.)
    call add_gas(grid, TG, [SLIP, 0._R8, 0._R8], .false.)
    g = 5
    h = grid%cut%grp_hold(:, g)
    m = grid%cut%grp_mate(:, g)
    call set_gas(grid%blk(m(1)), m(2), m(3), m(4), PG/(RG*TC), [SLIP, 0._R8, 0._R8], TC, RG, GAM, MU, KG)
    q = [1._R8, 0._R8, 0._R8, 0._R8, TSAT, 1._R8/(2000._R8*acos(-1._R8)/6._R8*D0**3)]
    call fill(grid, 1, q)
    call steps_all(grid, 1, 1._R8)
    obj_time_scheme%time_accurate = .false.
    call bound_burn_dt(grid, 1, 0._R8)
    do e = 1, 2
      c = merge(h, m, e == 1)
      tl = grid%blk(c(1))%cond_phase(1)%tau(c(2), c(3), c(4))
      s  = 0._R8
      call compute_source_(q, tl, grid%blk(c(1))%gas_phase%prim(:, c(2), c(3), c(4)), RG, GAM, KG, MU, &
                           grid%blk(c(1))%gas_phase%x(1, c(2), c(3), c(4)), s, obj_condensed(1), 6, &
                           gas_heat=gh, burnt=bt(e))
      want(e) = min(1._R8, burn_dt_factor*q(1)/bt(e))
    enddo
    dth = grid%blk(h(1))%cond_phase(1)%dt(h(2), h(3), h(4))
    dtm = grid%blk(m(1))%cond_phase(1)%dt(m(2), m(3), m(4))
    call check(near(dth, want(1), 1.e-15_R8) .and. near(dtm, want(2), 1.e-15_R8) .and. dth < dtm .and. &
               dtm < 1._R8, 'S1 bound_burn_dt: each member of a group at 0.5 rho over its burn, '//e3(dth)// &
               ' at the holder (gas 3450 K), '//e3(dtm)//' at the other member (3000 K)')
    call group_dt_min(grid, 1)
    call check(grid%blk(h(1))%cond_phase(1)%dt(h(2), h(3), h(4)) == dth .and. &
               grid%blk(m(1))%cond_phase(1)%dt(m(2), m(3), m(4)) == dth, &
               'S1 group_dt_min: both members the smaller bounded step, bit for bit')
    nret = 0
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      if (grid%blk(c(1))%cond_phase(1)%dt(c(2), c(3), c(4)) /= 0._R8) nret = nret + 1
    enddo
    call check(nret == 0, 'S1 a retired cell 0')
    obj_condensed(1) = keep
  end subroutine burn_bound


  !> S2
  subroutine source_fold()
    type(ICE_domain_type), target :: grid, plain
    type(exchange_t) :: xc, xp
    integer :: b, i, j, k, g, h(4), m(4), r, c(4), nh, nbad_h, nbad_m, nbad_r, nrest, nbad_rest

    call physics()
    call build('box', grid, .true.)
    call build('box', plain, .false.)
    call add_gas(grid, TG, [SLIP, 1._R8, 0._R8], .true.)
    call add_gas(plain, TG, [SLIP, 1._R8, 0._R8], .true.)
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      grid%blk(c(1))%cond_phase(2)%source(:, c(2), c(3), c(4)) = 7._R8
      grid%blk(c(1))%cond_phase(2)%heat(c(2), c(3), c(4))      = 7._R8
      grid%blk(c(1))%cond_phase(2)%burn(c(2), c(3), c(4))      = 7._R8
    enddo
    call compute_source(grid, 2)
    call compute_source(plain, 2)
    call fold_groups(grid)
    nh = 0 ; nbad_h = 0 ; nbad_m = 0
    do g = 1, grid%cut%ngroup
      h = grid%cut%grp_hold(:, g)
      m = grid%cut%grp_mate(:, g)
      nh = nh + 1
      if (.not. same_x(exchange_rate(grid%blk(h(1)), 2, h(2), h(3), h(4)), &
                       exchange_rate(plain%blk(h(1)), 2, h(2), h(3), h(4)))) nbad_h = nbad_h + 1
      if (.not. same_x(exchange_rate(grid%blk(m(1)), 2, m(2), m(3), m(4)), exchange_t())) nbad_m = nbad_m + 1
    enddo
    call check(nh > 0 .and. nbad_h == 0, 'S2 exchange_rate at the holders of the '//trim(i2s(nh))//' groups: '// &
               'the cell''s without the cut file, bit for bit ('//trim(i2s(nbad_h))//' differ)')
    call check(nbad_m == 0, 'S2 exchange_rate at the other members: 0 ('//trim(i2s(nbad_m))//' not)')
    nbad_r = 0
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      if (.not. same_x(exchange_rate(grid%blk(c(1)), 2, c(2), c(3), c(4)), exchange_t()) .or. &
          grid%blk(c(1))%cond_phase(2)%burn(c(2), c(3), c(4)) /= 0._R8) nbad_r = nbad_r + 1
    enddo
    call check(nbad_r == 0, 'S2 a retired cell, stale before: exchange 0, burn 0 ('//trim(i2s(nbad_r))//' not)')
    nrest = 0 ; nbad_rest = 0
    do b = 1, grid%nb
      do k = 1, grid%blk(b)%dim(3) ; do j = 1, grid%blk(b)%dim(2) ; do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i, j, k) == 2 .or. grid%blk(b)%cut_mate(1, i, j, k) /= 0) cycle
        endif
        nrest = nrest + 1
        if (.not. same_x(exchange_rate(grid%blk(b), 2, i, j, k), exchange_rate(plain%blk(b), 2, i, j, k))) &
          nbad_rest = nbad_rest + 1
      enddo ; enddo ; enddo
    enddo
    call check(nbad_rest == 0, 'S2 the '//trim(i2s(nrest))//' cells outside the groups: the exchange without the '// &
               'cut file, bit for bit ('//trim(i2s(nbad_rest))//' differ)')
  end subroutine source_fold


  logical function same_x(a, b)
    type(exchange_t), intent(in) :: a, b
    same_x = a%mass == b%mass .and. all(a%momentum == b%momentum) .and. a%energy == b%energy .and. &
             a%generated == b%generated .and. a%heat == b%heat
  end function same_x


  !> S3
  subroutine diverted()
    type(ICE_domain_type), target :: grid
    type(condensed_phase_t) :: keep
    real(R8) :: q(6), out, bout, fm, worst, wres, x, o2, b2, fin
    integer  :: b, i, j, k, c(3), mt(3), nc, nbad, nbad_res, nret, nh, ng, r, t(4)

    keep = obj_condensed(1)
    obj_condensed(1)%dBurn = 1.e-5_R8
    obj_time_scheme%time_accurate = .false.
    obj_space_scheme%space_reconstruction = 'first-order'
    call build('box', grid, .true.)
    call build_local_bc_index(grid)
    ! drops of 1e-16 kg, a tenth of d-burnout's diameter about, above T-ign
    q = [0.1_R8, 1._R8, 0.5_R8, 0.25_R8, 3000._R8, 1.e15_R8]
    call fill(grid, 1, q)
    call assign_all(1)
    call assign_limiter('IORD')
    call assign_riemann('Saurel', .false.)
    call compute_ghost(grid, 1)
    call divert_save(grid, 1)
    call divert_burnout(grid, 1)
    nc = 0 ; nbad = 0 ; nbad_res = 0 ; nh = 0 ; ng = 0
    worst = 0._R8 ; wres = 0._R8
    do b = 1, grid%nb
      do k = 1, grid%blk(b)%dim(3) ; do j = 1, grid%blk(b)%dim(2) ; do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i, j, k) == 2) cycle
        endif
        c = [i, j, k]
        mt = 0
        if (allocated(grid%blk(b)%cut_mate)) mt = grid%blk(b)%cut_mate(:, i, j, k)
        call outflow(grid, q, b, c, mt, out, bout, fin)
        nc = nc + 1
        if (b == 2 .and. any(c == grid%blk(b)%dim)) nh = nh + 1
        x = grid%blk(b)%cond_phase(1)%burn(i, j, k)
        if (any(mt /= 0)) then
          ! a member of a group: the group's outflow over the group's volume; its residual the flux of the face between
          ! the members besides, out of the lower one (the holder), into the upper one
          ng = ng + 1
          call outflow(grid, q, b, mt, c, o2, b2, fm)
          fm = (out + o2)/grid%blk(b)%cut_vgrp(i, j, k)
          worst = max(worst, abs(x - fm)/fm)
          if (.not. abs(x - fm) <= 1.e-13_R8*fm) nbad = nbad + 1
          if (all(grid%blk(b)%cut_hold(:, i, j, k) == c)) then
            fm = bout - fin
          else
            fm = bout + fin
          endif
          x = grid%blk(b)%cond_phase(1)%residual(1, i, j, k)
          wres = max(wres, abs(x - fm)/max(abs(bout), abs(fin)))
          if (.not. abs(x - fm) <= 1.e-13_R8*max(abs(bout), abs(fin))) nbad_res = nbad_res + 1
          cycle
        endif
        if (out > 0._R8) then
          fm = out/grid%blk(b)%vol(i, j, k)
          worst = max(worst, abs(x - fm)/fm)
          if (.not. abs(x - fm) <= 1.e-13_R8*fm) nbad = nbad + 1
        elseif (x /= 0._R8) then
          nbad = nbad + 1
        endif
        x = grid%blk(b)%cond_phase(1)%residual(1, i, j, k)
        if (bout > 0._R8) then
          wres = max(wres, abs(x - bout)/bout)
          if (.not. abs(x - bout) <= 1.e-13_R8*bout) nbad_res = nbad_res + 1
        elseif (x /= 0._R8) then
          nbad_res = nbad_res + 1
        endif
      enddo ; enddo ; enddo
    enddo
    call check(nc > 0 .and. ng > 0 .and. nbad == 0, 'S3 divert_burnout: each of the '//trim(i2s(nc))// &
               ' non-retired cells burns its outflow through its open faces and its faces 400, the '//trim(i2s(ng))// &
               ' members of groups their group''s but the face between them over its volume, the '//trim(i2s(nh))// &
               ' cells of the owner at its downstream 105 faces nothing through them (worst '//e3(worst)//', '// &
               trim(i2s(nbad))//' off)')
    call check(nbad_res == 0, 'S3 the residuals: what leaves through the faces 400 taken back, the face between a '// &
               'group''s members carried, 0 elsewhere (worst '//e3(wres)//', '//trim(i2s(nbad_res))//' off)')
    nret = 0
    do r = 1, grid%cut%nret
      t = grid%cut%ret(:, r)
      if (grid%blk(t(1))%cond_phase(1)%burn(t(2), t(3), t(4)) /= 0._R8 .or. &
          any(grid%blk(t(1))%cond_phase(1)%source(:, t(2), t(3), t(4)) /= 0._R8)) nret = nret + 1
    enddo
    call check(nret == 0, 'S3 a retired cell burns nothing ('//trim(i2s(nret))//' do)')
    obj_condensed(1) = keep
  end subroutine diverted


  !> S3's drops q, u > 0 along every direction: the face above cell cc of block bb along each direction is its outflow,
  !> rho u.S; the block's last faces are G's 400 faces (block 1) or H's 105 faces (block 2, carried as they are). ou:
  !> over its faces but the one to cell mm (the other member of its group, 0 0 0 outside one), bo: over its faces 400,
  !> fi: the flux of the face between cc and mm from the lower cell to the upper one
  subroutine outflow(grid, q, bb, cc, mm, ou, bo, fi)
    type(ICE_domain_type), intent(in) :: grid
    real(R8), intent(in)  :: q(6)
    integer,  intent(in)  :: bb, cc(3), mm(3)
    real(R8), intent(out) :: ou, bo, fi
    integer  :: d, e(3)
    ou = 0._R8 ; bo = 0._R8 ; fi = 0._R8
    do d = 1, 3
      e = 0
      e(d) = 1
      if (all(mm == cc - e)) fi = face_out(grid, q, bb, d, mm)
      if (all(mm == cc + e)) then
        fi = face_out(grid, q, bb, d, cc)
        cycle
      endif
      if (cc(d) < grid%blk(bb)%dim(d)) then
        ou = ou + face_out(grid, q, bb, d, cc)
      elseif (bb == 1) then
        ou = ou + face_out(grid, q, bb, d, cc)
        bo = bo + face_out(grid, q, bb, d, cc)
      endif
    enddo
  end subroutine outflow

  real(R8) function face_out(grid, q, bb, d, cc)
    type(ICE_domain_type), intent(in) :: grid
    real(R8), intent(in) :: q(6)
    integer,  intent(in) :: bb, d, cc(3)
    face_out = q(1)*dot_product(q(2:4), grid%blk(bb)%dir(d)%f(cc(1), cc(2), cc(3))%N)* &
               grid%blk(bb)%dir(d)%f(cc(1), cc(2), cc(3))%A
  end function face_out


  !> S4
  subroutine steady_births()
    type(ICE_domain_type), target :: grid
    real(R8) :: g1(6), g2(6), dt, vh, vm, vg, want(6), rh(6), rm(6)
    integer  :: g, h(4), m(4), b, nbad

    call build('box', grid, .true.)
    obj_time_scheme%time_accurate = .false.
    g = 6
    h = grid%cut%grp_hold(:, g)
    m = grid%cut%grp_mate(:, g)
    g1 = [2._R8, 1._R8, 0.5_R8, 0.2_R8, 7.e6_R8, 3.e10_R8]
    g2 = [4._R8, 3._R8, 0.1_R8, 0.4_R8, 9.e6_R8, 5.e10_R8]
    grid%blk(h(1))%cond_phase(1)%gen_due(:, h(2), h(3), h(4)) = g1
    grid%blk(m(1))%cond_phase(1)%gen_due(:, m(2), m(3), m(4)) = g2
    call gen_birth(grid)
    call add_births(grid, 2)
    vh = grid%blk(h(1))%vol(h(2), h(3), h(4))
    vm = grid%blk(m(1))%vol(m(2), m(3), m(4))
    vg = grid%cut%grp_vol(g)
    dt = grid%blk(h(1))%cond_phase(2)%dt(h(2), h(3), h(4))
    want = dt*(vh*g1 + vm*g2)/vg
    rh = grid%blk(h(1))%cond_phase(2)%residual(1:6, h(2), h(3), h(4))
    rm = grid%blk(m(1))%cond_phase(2)%residual(1:6, m(2), m(3), m(4))
    call check(all(abs(rh - want) <= 1.e-14_R8*abs(want)) .and. all(rh == rm), 'S4 gen_birth steady, add_births: '// &
               'both members gain dt times what both generated, weighted by their volumes over the group''s (off by '// &
               e3(maxval(abs(rh - want)/abs(want)))//'), alike bit for bit')
    rh = 0._R8
    grid%blk(h(1))%cond_phase(2)%residual(:, h(2), h(3), h(4)) = 0._R8
    grid%blk(m(1))%cond_phase(2)%residual(:, m(2), m(3), m(4)) = 0._R8
    nbad = 0
    do b = 1, grid%nb
      if (any(grid%blk(b)%cond_phase(2)%residual /= 0._R8)) nbad = nbad + 1
    enddo
    call check(nbad == 0, 'S4 no other cell gains anything')
  end subroutine steady_births


  !> S5
  subroutine accumulate()
    type(ICE_domain_type), target :: grid
    type(condensed_phase_t) :: keep
    real(R8) :: bh, gh(6)
    integer  :: g, h(4), m(4), r, c(4), nret

    keep = obj_condensed(1)
    obj_condensed(1)%Kburn = 1.e-8_R8
    call physics()
    call build('box', grid, .true.)
    call add_gas(grid, TG, [SLIP, 0._R8, 0._R8], .true.)
    obj_time_scheme%time_accurate = .true.
    g = 7
    h = grid%cut%grp_hold(:, g)
    m = grid%cut%grp_mate(:, g)
    grid%blk(m(1))%cond_phase(1)%burn(m(2), m(3), m(4)) = 5._R8
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      grid%blk(c(1))%cond_phase(1)%burn(c(2), c(3), c(4)) = 7._R8
    enddo
    call compute_source(grid, 1)
    call gen_accumulate(grid, 1, 1)
    bh = grid%blk(h(1))%cond_phase(1)%burn(h(2), h(3), h(4))
    gh = grid%blk(h(1))%cond_phase(1)%gen_due(:, h(2), h(3), h(4))
    call check(bh > 0._R8 .and. near(gh(1), obj_condensed(1)%nuGen*bh, 1.e-15_R8), 'S5 gen_accumulate: the holder '// &
               'generates nu-gen times its burn ('//e3(bh)//' kg/(m^3 s))')
    call check(all(grid%blk(m(1))%cond_phase(1)%gen_due(:, m(2), m(3), m(4)) == gh), &
               'S5 the other member (a stale burn before) the same, bit for bit')
    nret = 0
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      if (any(grid%blk(c(1))%cond_phase(1)%gen_due(:, c(2), c(3), c(4)) /= 0._R8) .or. &
          any(grid%blk(c(1))%cond_phase(1)%gen_rate(:, c(2), c(3), c(4)) /= 0._R8)) nret = nret + 1
    enddo
    call check(nret == 0, 'S5 a retired cell (a stale burn before) generates nothing ('//trim(i2s(nret))//' do)')
    obj_time_scheme%time_accurate = .false.
    obj_condensed(1) = keep
  end subroutine accumulate


  !> S6
  subroutine empty_bound()
    type(ICE_domain_type), target :: grid
    real(R8) :: pk(6), umax(3), want(2), got(3), worst, wsrc
    integer  :: g, h(4), m(4), c(4), lone(4), q, b, r, nbad_occ, nbad_ret

    call build('box', grid, .true.)
    obj_time_scheme%time_accurate = .false.
    call assign_all(1)
    call steps_all(grid, 1, 1._R8)
    g = 8
    h = grid%cut%grp_hold(:, g)
    m = grid%cut%grp_mate(:, g)
    ! a cut cell in no group
    lone = 0
    do q = 1, grid%cut%ncut
      c = grid%cut%cut(:, q)
      if (all(grid%blk(c(1))%cut_mate(:, c(2), c(3), c(4)) == 0)) then
        lone = c
        exit
      endif
    enddo
    grid%blk(h(1))%cond_phase(1)%prim(1, h(2), h(3), h(4)) = 0._R8
    grid%blk(m(1))%cond_phase(1)%prim(1, m(2), m(3), m(4)) = 0._R8
    grid%blk(lone(1))%cond_phase(1)%prim(1, lone(2), lone(3), lone(4)) = 0._R8
    call clear_import_rates(grid, 1)
    pk = [1._R8, 0.01_R8, 0._R8, 0._R8, 3.e5_R8, 1.e9_R8]
    call add_birth_rate(grid%blk(h(1)), 1, h(2), h(3), h(4), pk)
    call add_birth_rate(grid%blk(lone(1)), 1, lone(2), lone(3), lone(4), pk)
    call bound_empty_dt(1, 0.5_R8, grid)
    ! the family's largest speed, each component's: the drops' (1, 0.5, 0.25), above the source's 0.01
    umax = [1._R8, 0.5_R8, 0.25_R8]
    want(1) = 0.5_R8*2._R8*(grid%blk(h(1))%vol(h(2), h(3), h(4)) + grid%blk(m(1))%vol(m(2), m(3), m(4)))/ &
              unit_sum(grid, reshape([h, m], [4, 2]), umax)
    want(2) = 0.5_R8*2._R8*grid%blk(lone(1))%vol(lone(2), lone(3), lone(4))/unit_sum(grid, reshape(lone, [4, 1]), umax)
    got = [grid%blk(h(1))%cond_phase(1)%dt(h(2), h(3), h(4)), grid%blk(m(1))%cond_phase(1)%dt(m(2), m(3), m(4)), &
           grid%blk(lone(1))%cond_phase(1)%dt(lone(2), lone(3), lone(4))]
    worst = max(abs(got(1) - want(1))/want(1), abs(got(2) - want(1))/want(1), abs(got(3) - want(2))/want(2))
    call check(lone(1) > 0 .and. worst <= 1.e-14_R8 .and. all(got < 1._R8), 'S6 bound_empty_dt, steady: the '// &
               'emptied group''s members at '//e3(want(1))//', the lone cut cell at '//e3(want(2))//', cfl times 2 V '// &
               'over their faces'' and pieces'' sum_c umax_c |S_c| (off by '//e3(worst)//')')
    nbad_occ = 0
    do b = 1, grid%nb
      nbad_occ = nbad_occ + count(grid%blk(b)%cond_phase(1)%dt /= 1._R8)
    enddo
    nbad_ret = 0
    do r = 1, grid%cut%nret
      c = grid%cut%ret(:, r)
      if (grid%blk(c(1))%cond_phase(1)%dt(c(2), c(3), c(4)) /= 0._R8) nbad_ret = nbad_ret + 1
    enddo
    call check(nbad_occ == 3 + grid%cut%nret .and. nbad_ret == 0, 'S6 the occupied cells keep their step, the '// &
               'retired cells 0')
    ! time-accurate: the source's own step over the units' open geometry, at its velocity (0.01, 0, 0)
    obj_time_scheme%time_accurate = .true.
    grid%dtglobal = huge(1._R8)
    call bound_empty_dt(1, 0.5_R8, grid)
    wsrc = min(0.5_R8*2._R8*(grid%blk(h(1))%vol(h(2), h(3), h(4)) + grid%blk(m(1))%vol(m(2), m(3), m(4)))/ &
               unit_sum(grid, reshape([h, m], [4, 2]), abs(pk(2:4)/pk(1))), &
               0.5_R8*2._R8*grid%blk(lone(1))%vol(lone(2), lone(3), lone(4))/ &
               unit_sum(grid, reshape(lone, [4, 1]), abs(pk(2:4)/pk(1))))
    call check(near(grid%dtglobal, wsrc, 1.e-14_R8), 'S6 bound_empty_dt, time-accurate: the global step '// &
               e3(grid%dtglobal)//', the smaller unit''s cfl times 2 V over sum |u.S| at the source''s velocity ('// &
               e3(wsrc)//')')
    obj_time_scheme%time_accurate = .false.
  end subroutine empty_bound


  !> S7
  subroutine group_burnout()
    type(ICE_domain_type), target :: grid
    type(condensed_phase_t) :: keep
    type(exchange_t) :: x
    real(R8) :: q(6), vh, vm, vg, rsum(2), pcs(2), loss, burnt, gen, genx, dt1, dt2, worst, wpc, fsum(ncond_max), &
                fabs(ncond_max), dev, wcell
    integer  :: g, h(4), m(4), e, sel(2), npc(2), r, nc, ncell_pc, nbad
    character(len=24), parameter :: what(2) = ['the holder the smaller', 'the holder the larger ']

    keep = obj_condensed(1)
    obj_condensed(1)%dBurn = 1.e-5_R8
    obj_time_scheme%time_accurate = .false.
    obj_space_scheme%space_reconstruction = 'first-order'
    call build('box', grid, .true.)
    call build_local_bc_index(grid)
    ! S3's drops: a tenth of d-burnout's diameter about, above T-ign, f = 1 everywhere
    q = [0.1_R8, 1._R8, 0.5_R8, 0.25_R8, 3000._R8, 1.e15_R8]
    call fill(grid, 1, q)
    call assign_all(1)
    call assign_limiter('IORD')
    call assign_riemann('Saurel', .false.)
    ! a group whose holder is the smaller member, and one whose holder is the larger, each with pieces on a member
    sel = 0
    do g = 1, grid%cut%ngroup
      h = grid%cut%grp_hold(:, g)
      m = grid%cut%grp_mate(:, g)
      vh = grid%blk(h(1))%vol(h(2), h(3), h(4))
      vm = grid%blk(m(1))%vol(m(2), m(3), m(4))
      if (group_pieces(grid, g) == 0) cycle
      if (vh < vm .and. sel(1) == 0) sel(1) = g
      if (vh > vm .and. sel(2) == 0) sel(2) = g
    enddo
    call check(all(sel > 0), 'S7 MK-box has a group with pieces whose holder is the smaller member (group '// &
               trim(i2s(sel(1)))//') and one whose holder is the larger (group '//trim(i2s(sel(2)))//')')
    if (any(sel == 0)) return
    ! the stage's boundary part on a cut mesh: the pieces' fluxes into the cut cells (compute_bound), then the burn-out
    call compute_ghost(grid, 1)
    call zero_residual(grid, 1)
    call piece_fluxes(grid, 1)
    call piece_cells(grid, 1)
    ! every cut cell's residual, after zero_residual and piece_cells alone: the sum of its pieces' fluxes
    nc = ncond(1)
    ncell_pc = 0 ; nbad = 0 ; wcell = 0._R8
    do e = 1, grid%cut%ncut
      h = grid%cut%cut(:, e)
      fsum(1:nc) = 0._R8 ; fabs(1:nc) = 0._R8
      do r = grid%cut%cell_first(e), grid%cut%cell_first(e + 1) - 1
        fsum(1:nc) = fsum(1:nc) + grid%cut%pc_F(1:nc, grid%cut%cell_pc(r))
        fabs(1:nc) = fabs(1:nc) + abs(grid%cut%pc_F(1:nc, grid%cut%cell_pc(r)))
      enddo
      if (grid%cut%cell_first(e + 1) > grid%cut%cell_first(e)) ncell_pc = ncell_pc + 1
      dev = maxval(abs(grid%blk(h(1))%cond_phase(1)%residual(1:nc, h(2), h(3), h(4)) - fsum(1:nc)))
      if (maxval(fabs(1:nc)) > 0._R8) wcell = max(wcell, dev/maxval(fabs(1:nc)))
      if (.not. dev <= 1.e-13_R8*maxval(fabs(1:nc))) nbad = nbad + 1
    enddo
    call check(ncell_pc > 0 .and. nbad == 0, 'S7 each of the '//trim(i2s(grid%cut%ncut))//' cut cells'' residual '// &
               'after piece_cells the sum of its pieces'' fluxes ('//trim(i2s(ncell_pc))//' with pieces, worst '// &
               e3(wcell)//', '//trim(i2s(nbad))//' off)')
    do e = 1, 2
      npc(e) = group_pieces(grid, sel(e), pcs(e))
    enddo
    call divert_save(grid, 1)
    call divert_burnout(grid, 1)
    call gen_accumulate(grid, 1, 1)
    ! the members' fluxes, before compute_residual: at f = 1 every face of G inside the group's cells carries nothing
    ! but the face between the two members (its flux in one, out of the other), so the pieces' fluxes alone
    wpc = 0._R8
    do e = 1, 2
      h = grid%cut%grp_hold(:, sel(e))
      m = grid%cut%grp_mate(:, sel(e))
      rsum(e) = grid%blk(h(1))%cond_phase(1)%residual(1, h(2), h(3), h(4)) + &
                grid%blk(m(1))%cond_phase(1)%residual(1, m(2), m(3), m(4))
      wpc = max(wpc, abs(rsum(e) - pcs(e))/abs(pcs(e)))
    enddo
    call check(all(pcs /= 0._R8) .and. wpc <= 1.e-13_R8, 'S7 the two groups'' fluxes after the burn-out the sums of '// &
               'their pieces'' fluxes ('//trim(i2s(npc(1)))//' and '//trim(i2s(npc(2)))//' pieces, '//e3(pcs(1))// &
               ' and '//e3(pcs(2))//' kg/s, off by '//e3(wpc)//')')
    call compute_residual(grid, 1)
    call gen_birth(grid)
    call add_births(grid, 2)
    call fold_groups(grid)
    do e = 1, 2
      g = sel(e)
      h = grid%cut%grp_hold(:, g)
      m = grid%cut%grp_mate(:, g)
      vh = grid%blk(h(1))%vol(h(2), h(3), h(4))
      vm = grid%blk(m(1))%vol(m(2), m(3), m(4))
      vg = grid%cut%grp_vol(g)
      dt1 = grid%blk(h(1))%cond_phase(1)%dt(h(2), h(3), h(4))
      dt2 = grid%blk(h(1))%cond_phase(2)%dt(h(2), h(3), h(4))
      ! what the group's residual loses through its source, per unit time
      loss = -(grid%blk(h(1))%cond_phase(1)%residual(1, h(2), h(3), h(4))/dt1*vg - rsum(e))
      x = exchange_rate(grid%blk(h(1)), 1, h(2), h(3), h(4))
      burnt = (x%mass + x%generated)*cell_volume(grid%blk(h(1)), h(2), h(3), h(4))
      genx  = x%generated*cell_volume(grid%blk(h(1)), h(2), h(3), h(4))
      gen   = grid%blk(h(1))%cond_phase(2)%residual(1, h(2), h(3), h(4))/dt2*vg
      worst = max(abs(burnt - loss)/loss, abs(gen - obj_condensed(1)%nuGen*loss)/(obj_condensed(1)%nuGen*loss), &
                  abs(genx - obj_condensed(1)%nuGen*loss)/(obj_condensed(1)%nuGen*loss))
      call check(loss > 0._R8 .and. worst <= 1.e-13_R8 .and. &
                 all(grid%blk(h(1))%cond_phase(2)%residual(:, h(2), h(3), h(4)) == &
                     grid%blk(m(1))%cond_phase(2)%residual(:, m(2), m(3), m(4))), &
                 'S7 group '//trim(i2s(g))//', '//trim(what(e))//' (V_h/V_m '//e3(vh/vm)//'): the group loses '// &
                 e3(loss)//' kg/s through its residual''s source, the coupler reads '//e3(burnt)//' burnt, the '// &
                 'generation family''s group gains '//e3(gen)//' and exchange_rate reports '//e3(genx)// &
                 ' generated, nu-gen times the loss (off by '//e3(worst)//')')
    enddo
    obj_condensed(1) = keep
  end subroutine group_burnout

  !> The number of pieces of group g's members, and the sum of their mass fluxes (pc_F, after piece_fluxes)
  integer function group_pieces(grid, g, flux)
    type(ICE_domain_type), intent(in)  :: grid
    integer,               intent(in)  :: g
    real(R8), optional,    intent(out) :: flux
    integer :: e, q, r
    group_pieces = 0
    if (present(flux)) flux = 0._R8
    do e = 1, grid%cut%unit_n(g)
      q = grid%cut%unit_q(e, g)
      if (q == 0) cycle
      do r = grid%cut%cell_first(q), grid%cut%cell_first(q + 1) - 1
        group_pieces = group_pieces + 1
        if (present(flux)) flux = flux + grid%cut%pc_F(1, grid%cut%cell_pc(r))
      enddo
    enddo
  end function group_pieces


  !> Over the cells cs(:, 1:n) of one unit (a group's two members or a lone cut cell): the sum, over their faces along
  !> the directions the mesh resolves (the one between two of them left out) and over their pieces, of sum_c w_c |S_c|,
  !> S the open area vector
  real(R8) function unit_sum(grid, cs, w)
    type(ICE_domain_type), intent(in) :: grid
    integer,               intent(in) :: cs(:, :)
    real(R8),              intent(in) :: w(3)
    integer :: e, o, d, p, lo(3)
    logical :: inner_lo, inner_up
    unit_sum = 0._R8
    do e = 1, size(cs, 2)
      do d = 1, ndir
        lo = cs(2:4, e)
        lo(d) = lo(d) - 1
        inner_lo = .false. ; inner_up = .false.
        do o = 1, size(cs, 2)
          if (o == e) cycle
          inner_lo = inner_lo .or. all(cs(2:4, o) == lo)
          inner_up = inner_up .or. (all(cs(2:4, o) == cs(2:4, e) + merge(1, 0, [1, 2, 3] == d)))
        enddo
        associate (f => grid%blk(cs(1, e))%dir(d)%f)
          if (.not. inner_lo) unit_sum = unit_sum + f(lo(1), lo(2), lo(3))%A*sum(w*abs(f(lo(1), lo(2), lo(3))%N))
          if (.not. inner_up) unit_sum = unit_sum + f(cs(2, e), cs(3, e), cs(4, e))%A* &
                                                    sum(w*abs(f(cs(2, e), cs(3, e), cs(4, e))%N))
        end associate
      enddo
      do p = 1, grid%cut%npiece
        if (all(grid%cut%pc_g(:, p) == cs(:, e))) unit_sum = unit_sum + sum(w*abs(grid%cut%pc_S(:, p)))
      enddo
    enddo
  end function unit_sum


  !> One leg, in this process: the setter at a cell it must refuse. Prints the line the stop must print (EXPECT ...)
  !> before the call and "returned" after it.
  subroutine run_leg(name)
    character(len=*), intent(in) :: name
    type(ICE_domain_type), target :: grid
    character(len=:), allocatable :: why, who, reason
    character(len=64) :: buf
    real(R8) :: pk(6), tk(6)
    integer  :: c(4), g

    call build('box', grid, .true.)
    g = 1
    if (index(name, 'partner') > 0) then
      c = grid%cut%grp_mate(:, g)
      write(buf, '(I0,3(1X,I0))') grid%blk(c(1))%ib, grid%cut%grp_hold(2:4, g)
      reason = 'a member of the group held by cell ('//trim(buf)//'): write to the holder'
    else
      c = grid%cut%ret(:, 1)
      reason = 'a retired cell of a cut overlap: it holds the owner block''s values'
    endif
    select case (name(1:index(name, '-') - 1))
    case ('birth');  who = 'add_birth'
    case ('rate');   who = 'add_birth_rate'
    case ('absorb'); who = 'add_absorption_rate'
    case ('remove'); who = 'add_removal_rate'
    case default
      write(*,'(A)') 'test_cut_exchange: no leg '//name
      error stop 2
    end select
    write(buf, '(A,I0,A,3(1X,I0))') ', block ', grid%blk(c(1))%ib, ', cell', c(2:4)
    write(*,'(A)') 'EXPECT  [ERROR] [ICE::'//who//'] family 2'//trim(buf)//': '//reason
    call clear_import_rates(grid, 2)
    pk = [1._R8, 1._R8, 1._R8, 1._R8, 1.e6_R8, 1.e9_R8]
    select case (who)
    case ('add_birth');           call add_birth(grid%blk(c(1)), 2, c(2), c(3), c(4), pk)
    case ('add_birth_rate');      call add_birth_rate(grid%blk(c(1)), 2, c(2), c(3), c(4), pk)
    case ('add_absorption_rate'); call add_absorption_rate(grid%blk(c(1)), 2, c(2), c(3), c(4), pk(1:5), why)
    case ('add_removal_rate');    call add_removal_rate(grid%blk(c(1)), 2, c(2), c(3), c(4), 0.01_R8, tk, why)
    end select
    write(*,'(A)') 'test_cut_exchange: leg '//name//' returned'
  end subroutine run_leg

  !> A leg that must stop: exit status not 0, and its output holds the line the leg expects, whole, which names the
  !> setter and the reason (a member of a group, a retired cell)
  subroutine leg_stopped(name, who, kind)
    character(len=*), intent(in) :: name, who, kind
    character(len=512), allocatable :: lines(:)
    character(len=:), allocatable :: want
    integer :: st, q
    logical :: found
    call execute_command_line(trim(exe)//' '//name//' > leg-'//name//'.log 2>&1', exitstat=st)
    call read_lines('leg-'//name//'.log', lines)
    want = ''
    do q = 1, size(lines)
      if (lines(q)(1:7) == 'EXPECT ') want = trim(lines(q)(8:))
    enddo
    found = .false.
    do q = 1, size(lines)
      if (len(want) > 0 .and. trim(lines(q)) == want) found = .true.
    enddo
    call check(st /= 0 .and. found .and. index(want, '[ICE::'//who//']') > 0 .and. index(want, kind) > 0, &
               'leg '//name//': stopped (exit '//trim(i2s(st))//') with'//want)
  end subroutine leg_stopped

  subroutine read_lines(file, lines)
    character(len=*), intent(in) :: file
    character(len=512), allocatable, intent(out) :: lines(:)
    character(len=512) :: buf
    integer :: u, ios, n
    n = 0
    open(newunit=u, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      allocate(lines(0))
      return
    endif
    do
      read(u, '(A)', iostat=ios) buf
      if (ios /= 0) exit
      n = n + 1
    enddo
    rewind(u)
    allocate(lines(n))
    do n = 1, size(lines)
      read(u, '(A)') lines(n)
    enddo
    close(u)
  end subroutine read_lines

  logical function near(a, b, tol)
    real(R8), intent(in) :: a, b, tol
    near = abs(a - b) <= tol*abs(b)
  end function near

  function e3(x) result(s)
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: buf
    write(buf, '(ES10.3)') x
    s = trim(adjustl(buf))
  end function e3

  function i2s(n) result(s)
    integer, intent(in) :: n
    character(len=16) :: s
    write(s, '(I0)') n
  end function i2s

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

end program test_cut_exchange
