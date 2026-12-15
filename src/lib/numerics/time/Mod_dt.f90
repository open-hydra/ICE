module ICE_Mod_dt
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ICE_Mod_MPI, only: is_local_block

  implicit none
  private
  public :: compute_dt, set_dt_global, bound_empty_dt, bound_removal_dt, group_dt_min

contains

  subroutine compute_dt (p, cfl, cfl_rampa_iter, dt_max, tau_factor, grid)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_sim_param
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    integer(kind=I4), intent(in)  :: p
    real(kind=R8), intent(in)     :: cfl
    integer(kind=I4), intent(in)  :: cfl_rampa_iter
    real(kind=R8), intent(in)     :: dt_max
    real(kind=R8), intent(in)     :: tau_factor
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: b, i, j, k
    integer(kind=I4) :: n, tid, g, m, s, i1, j1, k1, i2, j2, k2
    real(kind=R8)    :: dtmin, tau
    logical          :: tau_limit

    tau_limit = (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) .and. tau_factor > 0._R8

    !> Per-thread minimum, merged once below: updating grid%dtglobal inside the
    !> worksharing loop would race between threads, and so would reading it here
    !> while another thread merges (the blocks carry no barrier between them).
    dtmin = huge(dtmin)

    !> Thread groups: each thread its slice of its group's blocks, the same statements
    if (n_tgroups > 1) then
      tid = 0
      !$ tid = omp_get_thread_num()
      call thread_group(tid, g, m, s)
      do n = tg_first(g), tg_first(g+1) - 1
        b = tg_blocks(n)
        call cell_slice(grid%blk(b)%dim, m, s, i1, j1, k1, i2, j2, k2)
        do k = k1, k2
        do j = merge(j1, 1, k == k1), merge(j2, grid%blk(b)%dim(2), k == k2)
        do i = merge(i1, 1, k == k1 .and. j == j1), merge(i2, grid%blk(b)%dim(1), k == k2 .and. j == j2)
            if (allocated(grid%blk(b)%cut_cls)) then
              if (grid%blk(b)%cut_cls(i,j,k) /= 0 .or. grid%blk(b)%cut_mate(1,i,j,k) /= 0) cycle
            end if
            grid%blk(b)%cond_phase(p)%dt(i,j,k) = 1e+5
            call compute_dt_ (grid%blk(b)%cond_phase(p)%prim(:,i,j,k), &
                              grid%blk(b)%M(i,j,k)%c,                  &
                              grid%blk(b)%cond_phase(p)%dt(i,j,k))
            grid%blk(b)%cond_phase(p)%dt(i,j,k) = grid%blk(b)%cond_phase(p)%dt(i,j,k) * cfl
            if (grid%iter <= cfl_rampa_iter) then
              grid%blk(b)%cond_phase(p)%dt(i,j,k) = grid%blk(b)%cond_phase(p)%dt(i,j,k) * grid%iter / cfl_rampa_iter
            endif
            grid%blk(b)%cond_phase(p)%dt(i,j,k) = min(grid%blk(b)%cond_phase(p)%dt(i,j,k), dt_max)
            if (tau_limit) then
              tau = grid%blk(b)%cond_phase(p)%tau(i,j,k)
              if (grid%blk(b)%cond_phase(p)%prim(1,i,j,k) > rho_empty .and. ieee_is_finite(tau) .and. tau > 0._R8) &
                grid%blk(b)%cond_phase(p)%dt(i,j,k) = min(grid%blk(b)%cond_phase(p)%dt(i,j,k), tau_factor*tau)
            endif
            dtmin = min (dtmin, grid%blk(b)%cond_phase(p)%dt(i,j,k))
        enddo ; enddo ; enddo
      enddo
    else
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle

      !$omp do collapse(3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)

        !> A mesh with cut-overlap boundaries: a cut cell and a group's members step on their open geometry
        !  (cut_dt), a retired cell not at all
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) /= 0 .or. grid%blk(b)%cut_mate(1,i,j,k) /= 0) cycle
        end if

        grid%blk(b)%cond_phase(p)%dt(i,j,k) = 1e+5

        call compute_dt_ (grid%blk(b)%cond_phase(p)%prim(:,i,j,k), &
                          grid%blk(b)%M(i,j,k)%c,                  &
                          grid%blk(b)%cond_phase(p)%dt(i,j,k))

         
        grid%blk(b)%cond_phase(p)%dt(i,j,k) = grid%blk(b)%cond_phase(p)%dt(i,j,k) * cfl

        if (grid%iter <= cfl_rampa_iter) then
          grid%blk(b)%cond_phase(p)%dt(i,j,k) = grid%blk(b)%cond_phase(p)%dt(i,j,k) * grid%iter / cfl_rampa_iter
        endif

        !> dt-max is a ceiling on the step actually taken, so it comes after the CFL
        !  factor and after the ramp. Its job is to bound the explicit source terms,
        !  whose relaxation times the CFL condition knows nothing about.
        grid%blk(b)%cond_phase(p)%dt(i,j,k) = min(grid%blk(b)%cond_phase(p)%dt(i,j,k), dt_max)

        !> Coupled runs: the explicit relaxation sources bound the step by the relaxation time
        !  of the cells that carry the phase; an empty cell has no meaningful tau
        if (tau_limit) then
          tau = grid%blk(b)%cond_phase(p)%tau(i,j,k)
          if (grid%blk(b)%cond_phase(p)%prim(1,i,j,k) > rho_empty .and. ieee_is_finite(tau) .and. tau > 0._R8) &
            grid%blk(b)%cond_phase(p)%dt(i,j,k) = min(grid%blk(b)%cond_phase(p)%dt(i,j,k), tau_factor*tau)
        endif

        dtmin = min (dtmin, grid%blk(b)%cond_phase(p)%dt(i,j,k))

      enddo ; enddo ; enddo
      !$omp end do nowait
    enddo
    end if

    if (allocated(grid%cut)) call cut_dt(p, cfl, cfl_rampa_iter, dt_max, tau_limit, tau_factor, grid, dtmin)

    !$omp critical (ice_dtglobal)
    grid%dtglobal = min (grid%dtglobal, dtmin)
    !$omp end critical (ice_dtglobal)
    !$omp barrier

  end subroutine compute_dt    


  !> The step of each unit of a mesh with cut-overlap boundaries (a group, or a cut cell in no group), on its open
  !> geometry: 1/dt = sum_f ( |u . n_f| + a(n_f) ) |S_f| / (2 V) over the faces of its members along the directions
  !> the mesh resolves (the face between the two members excluded) and over their pieces, V its open volume, the
  !> holder's state; on a parallelepiped cut nowhere it is compute_dt_'s rule. Then the cfl factor, the ramp and the
  !> ceilings as compute_dt, for both members. A retired cell takes no step (dt 0) and does not bound the others.
  !> On an axisymmetric wedge the sum takes compute_dt_'s two terms in the swirl |w|: |w| |(n_f)_yz| |S_f| on each face
  !> and piece, and 2 V |w| 2 sin(delthe/2) |grad xi_3| of the holder; zero without swirl.
  !> Orphaned: every thread of compute_dt's region calls it, its loops are shared.
  !> The rate's sum is unit_rate's with prim (bound_empty_dt's): the two loops change together.
  subroutine cut_dt (p, cfl, cfl_rampa_iter, dt_max, tau_limit, tau_factor, grid, dtmin)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Lib_Model
    use ICE_Mod_Metrics, only: delthe
    implicit none
    integer(kind=I4),      intent(in)    :: p, cfl_rampa_iter
    real(kind=R8),         intent(in)    :: cfl, dt_max, tau_factor
    logical,               intent(in)    :: tau_limit
    type(ICE_domain_type), intent(inout) :: grid
    real(kind=R8),         intent(inout) :: dtmin
    integer(kind=I4) :: u, e, d, q, r, cb, ci, cj, ck, ob, oi, oj, ok, lo(3), up(3), nb
    real(kind=R8)    :: rate, dt, tau, area, prim(ncond_max), swirl

    !$omp do schedule(dynamic, 16)
    do u = 1, grid%cut%nunit
      nb = size(grid%blk(grid%cut%unit_c(1,1,u))%cond_phase(p)%prim, 1)
      cb = grid%cut%unit_c(1,1,u) ; ci = grid%cut%unit_c(2,1,u)
      cj = grid%cut%unit_c(3,1,u) ; ck = grid%cut%unit_c(4,1,u)
      prim(1:nb) = grid%blk(cb)%cond_phase(p)%prim(:,ci,cj,ck)
      !> The swirl of an axisymmetric wedge (compute_dt_): at the holder, then on each face and piece
      swirl = 0._R8
      rate  = 0._R8
      if (ndir == 2 .and. delthe /= 0._R8) then
        swirl = abs(prim(4))
        rate  = 2._R8*grid%cut%unit_v(u) * swirl*2._R8*sin(0.5_R8*delthe)*norm2(grid%blk(cb)%M(ci,cj,ck)%c(3,:))
      end if
      do e = 1, grid%cut%unit_n(u)
        cb = grid%cut%unit_c(1,e,u) ; ci = grid%cut%unit_c(2,e,u)
        cj = grid%cut%unit_c(3,e,u) ; ck = grid%cut%unit_c(4,e,u)
        ob = 0 ; oi = 0 ; oj = 0 ; ok = 0
        if (grid%cut%unit_n(u) == 2) then
          ob = grid%cut%unit_c(1,3-e,u) ; oi = grid%cut%unit_c(2,3-e,u)
          oj = grid%cut%unit_c(3,3-e,u) ; ok = grid%cut%unit_c(4,3-e,u)
        end if
        do d = 1, ndir
          lo = [ci, cj, ck] ; lo(d) = lo(d) - 1
          up = [ci, cj, ck] ; up(d) = up(d) + 1
          if (.not. all([oi, oj, ok] == lo)) rate = rate + face_rate(grid%blk(cb)%dir(d)%f(lo(1),lo(2),lo(3)))
          if (.not. all([oi, oj, ok] == up)) rate = rate + face_rate(grid%blk(cb)%dir(d)%f(ci,cj,ck))
        enddo
        q = grid%cut%unit_q(e,u)
        if (q == 0) cycle
        do r = grid%cut%cell_first(q), grid%cut%cell_first(q+1) - 1
          area = norm2(grid%cut%pc_S(:,grid%cut%cell_pc(r)))
          if (area > 0._R8) rate = rate + (abs(dot_product(prim(2:4), grid%cut%pc_S(:,grid%cut%cell_pc(r))/area)) + &
                                           wavespeed_make(prim(1:nb), grid%cut%pc_S(:,grid%cut%cell_pc(r))/area) + &
                                           swirl*norm2(grid%cut%pc_S(2:3,grid%cut%cell_pc(r))/area))*area
        enddo
      enddo
      dt = 1e+5
      if (rate > 0._R8) dt = min(dt, 2._R8*grid%cut%unit_v(u)/rate)
      dt = dt * cfl
      if (grid%iter <= cfl_rampa_iter) dt = dt * grid%iter / cfl_rampa_iter
      dt = min(dt, dt_max)
      cb = grid%cut%unit_c(1,1,u) ; ci = grid%cut%unit_c(2,1,u)
      cj = grid%cut%unit_c(3,1,u) ; ck = grid%cut%unit_c(4,1,u)
      if (tau_limit) then
        tau = grid%blk(cb)%cond_phase(p)%tau(ci,cj,ck)
        if (prim(1) > rho_empty .and. ieee_is_finite(tau) .and. tau > 0._R8) dt = min(dt, tau_factor*tau)
      endif
      do e = 1, grid%cut%unit_n(u)
        cb = grid%cut%unit_c(1,e,u) ; ci = grid%cut%unit_c(2,e,u)
        cj = grid%cut%unit_c(3,e,u) ; ck = grid%cut%unit_c(4,e,u)
        grid%blk(cb)%cond_phase(p)%dt(ci,cj,ck) = dt
      enddo
      dtmin = min(dtmin, dt)
    enddo
    !$omp end do nowait
    !$omp do schedule(static)
    do r = 1, grid%cut%nret
      cb = grid%cut%ret(1,r) ; ci = grid%cut%ret(2,r) ; cj = grid%cut%ret(3,r) ; ck = grid%cut%ret(4,r)
      grid%blk(cb)%cond_phase(p)%dt(ci,cj,ck) = 0._R8
    enddo
    !$omp end do nowait

  contains

    !> |S_f| (|u . n_f| + a(n_f)) of a face, the unit's state
    real(kind=R8) function face_rate(f)
      type(ICE_f_metrics_type), intent(in) :: f
      face_rate = 0._R8
      if (.not. f%A > 0._R8) return
      face_rate = (abs(dot_product(prim(2:4), f%N)) + wavespeed_make(prim(1:nb), f%N) + swirl*norm2(f%N(2:3)))*f%A
    end function face_rate

  end subroutine cut_dt


  !> The sum over the faces of unit u's members along the directions the mesh resolves (the face between the two
  !> members left out) and over their pieces of |S_f| times a speed along n_f, the sum cut_dt takes: with prim,
  !> |u . n_f| + a(n_f) of that state; with umax, sum_c umax_c |n_f,c|, which bounds |u . n_f| for every velocity
  !> whose components are at most umax_c in magnitude. 2 V over it is the unit's step at cfl 1 (bound_empty_dt).
  !> The loop is cut_dt's rate loop: the two change together; so do the two terms in the swirl of an axisymmetric
  !> wedge, |w| that of prim, or umax(3).
  real(kind=R8) function unit_rate (grid, u, prim, umax) result(rate)
    use ICE_Global_m,         only: ndir
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Lib_Model,        only: wavespeed_make
    use ICE_Mod_Metrics,      only: delthe
    implicit none
    type(ICE_domain_type),   intent(in) :: grid
    integer(kind=I4),        intent(in) :: u
    real(kind=R8), optional, intent(in) :: prim(:), umax(3)
    integer(kind=I4) :: e, d, q, r, cb, ci, cj, ck, ob, oi, oj, ok, lo(3), up(3)
    real(kind=R8)    :: area, swirl

    swirl = 0._R8
    rate  = 0._R8
    if (ndir == 2 .and. delthe /= 0._R8) then
      if (present(prim)) then
        swirl = abs(prim(4))
      else
        swirl = umax(3)
      end if
      cb = grid%cut%unit_c(1,1,u) ; ci = grid%cut%unit_c(2,1,u)
      cj = grid%cut%unit_c(3,1,u) ; ck = grid%cut%unit_c(4,1,u)
      rate = 2._R8*grid%cut%unit_v(u) * swirl*2._R8*sin(0.5_R8*delthe)*norm2(grid%blk(cb)%M(ci,cj,ck)%c(3,:))
    end if
    do e = 1, grid%cut%unit_n(u)
      cb = grid%cut%unit_c(1,e,u) ; ci = grid%cut%unit_c(2,e,u)
      cj = grid%cut%unit_c(3,e,u) ; ck = grid%cut%unit_c(4,e,u)
      ob = 0 ; oi = 0 ; oj = 0 ; ok = 0
      if (grid%cut%unit_n(u) == 2) then
        ob = grid%cut%unit_c(1,3-e,u) ; oi = grid%cut%unit_c(2,3-e,u)
        oj = grid%cut%unit_c(3,3-e,u) ; ok = grid%cut%unit_c(4,3-e,u)
      end if
      do d = 1, ndir
        lo = [ci, cj, ck] ; lo(d) = lo(d) - 1
        up = [ci, cj, ck] ; up(d) = up(d) + 1
        if (.not. all([oi, oj, ok] == lo)) rate = rate + face_rate(grid%blk(cb)%dir(d)%f(lo(1),lo(2),lo(3))%A, &
                                                             grid%blk(cb)%dir(d)%f(lo(1),lo(2),lo(3))%N)
        if (.not. all([oi, oj, ok] == up)) rate = rate + face_rate(grid%blk(cb)%dir(d)%f(ci,cj,ck)%A, &
                                                             grid%blk(cb)%dir(d)%f(ci,cj,ck)%N)
      enddo
      q = grid%cut%unit_q(e,u)
      if (q == 0) cycle
      do r = grid%cut%cell_first(q), grid%cut%cell_first(q+1) - 1
        area = norm2(grid%cut%pc_S(:,grid%cut%cell_pc(r)))
        if (area > 0._R8) rate = rate + face_rate(area, grid%cut%pc_S(:,grid%cut%cell_pc(r))/area)
      enddo
    enddo

  contains

    !> |S_f| times the speed along n_f
    real(kind=R8) function face_rate(A, N)
      real(kind=R8), intent(in) :: A, N(3)
      face_rate = 0._R8
      if (.not. A > 0._R8) return
      if (present(prim)) then
        face_rate = (abs(dot_product(prim(2:4), N)) + wavespeed_make(prim, N) + swirl*norm2(N(2:3)))*A
      else
        face_rate = (sum(umax*abs(N)) + swirl*norm2(N(2:3)))*A
      end if
    end function face_rate

  end function unit_rate


  !> A group of a mesh with cut-overlap boundaries steps as one: after the bounds, both members take the smaller of
  !> their two steps. Outside parallel regions.
  subroutine group_dt_min (grid, p)
    use ICE_Advanced_Types_m
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p
    integer(kind=I4) :: g, hb, hi, hj, hk, mb, mi, mj, mk
    real(kind=R8)    :: dt

    if (.not. allocated(grid%cut)) return
    do g = 1, grid%cut%ngroup
      hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
      hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
      mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
      mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
      dt = min(grid%blk(hb)%cond_phase(p)%dt(hi,hj,hk), grid%blk(mb)%cond_phase(p)%dt(mi,mj,mk))
      grid%blk(hb)%cond_phase(p)%dt(hi,hj,hk) = dt
      grid%blk(mb)%cond_phase(p)%dt(mi,mj,mk) = dt
    enddo

  end subroutine group_dt_min
  
  



  !> The step of the cells a family does not occupy (bulk density at or below rho_empty) where births fill them (the
  !> births in force, births_gen and the coupler's imports, in any cell) or where the family burns
  !> (empties: its drops burn down to ICE's empty state and its flux fills the cells beyond). Their own state bounds
  !> nothing (velocity ~0, no relaxation time), but the source fills them in the first stage of this step, at its own
  !> velocity, or the cells it fills fill them, and the later stages and the reconstruction move that content with the
  !> cell's step.
  !> Steady (each cell its own step): an empty cell steps no further than the family's smallest step over the cells it
  !> occupies and over the empty cells the source fills (at the source's velocity: its momentum over its mass), nor
  !> than its own width allows at the family's largest speed, each Cartesian component's largest magnitude over those
  !> cells (sum_d sum_c umax_c |M(d,c)| bounds sum_d |u.M(d,:)| for each of their velocities: on a graded mesh an empty
  !> cell can be narrower than every occupied one).
  !> Time-accurate (one step, compute_dt's minimum over the cells, the occupied ones with it): the step no further than
  !> the source's step in the empty cells it fills; the minimum over the ranks follows, with the step's own.
  !> A family no source fills and that does not burn keeps compute_dt's steps, bit for bit. A steady run's bound takes
  !> this rank's cells: a source on another rank fills this rank's cells through a connection face unbounded.
  !> A mesh with cut-overlap boundaries: a cut cell and a group's members (a unit of cut_dt) step on their open geometry,
  !> 2 V over unit_rate at the source's state or at the family's largest speed, V the unit's volume (compute_dt_'s rule
  !> on a parallelepiped cut nowhere); a retired cell is left out. Outside parallel regions.
  subroutine bound_empty_dt (p, cfl, grid, empties)
    use ICE_Global_m,         only: rho_empty, ndir
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_time_scheme
    implicit none
    integer(kind=I4),      intent(in)    :: p
    real(kind=R8),         intent(in)    :: cfl
    type(ICE_domain_type), intent(inout) :: grid
    logical, optional,     intent(in)    :: empties
    integer(kind=I4) :: b, i, j, k, d, u, e, cb, ci, cj, ck
    real(kind=R8)    :: floor_dt, src_dt, dts, s(4), umax(3), rate
    real(kind=R8), allocatable :: prim_s(:)
    logical          :: filled, any_src

    filled = .false.
    if (present(empties)) filled = empties
    any_src = .false.
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      any_src = any_src .or. allocated(grid%blk(b)%cond_phase(p)%births_gen) &
                        .or. allocated(grid%blk(b)%cond_phase(p)%imports)
    enddo
    if (.not. (filled .or. any_src)) return
    floor_dt = huge(floor_dt)
    src_dt   = huge(src_dt)
    umax     = 0._R8
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      associate (cp => grid%blk(b)%cond_phase(p))
      if (.not. allocated(prim_s)) allocate(prim_s(size(cp%prim, 1)))
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
        s = 0._R8
        if (allocated(cp%births_gen)) s = s + cp%births_gen(1:4,i,j,k)
        if (allocated(cp%imports))    s = s + cp%imports(1:4,i,j,k)
        if (s(1) > 0._R8) filled = .true.
        if (cp%prim(1,i,j,k) > rho_empty) then
          floor_dt = min(floor_dt, cp%dt(i,j,k))
          umax     = max(umax, abs(cp%prim(2:4,i,j,k)))
          cycle
        endif
        if (.not. s(1) > 0._R8) cycle
        prim_s = cp%prim(:,i,j,k)
        prim_s(2:4) = s(2:4)/s(1)
        umax = max(umax, abs(prim_s(2:4)))
        if (in_unit(b, i, j, k)) cycle
        dts = 1e+5
        call compute_dt_(prim_s, grid%blk(b)%M(i,j,k)%c, dts)
        src_dt = min(src_dt, dts*cfl)
      enddo ; enddo ; enddo
      end associate
    enddo
    ! the empty members of the units a source fills: the unit's step at the source's state
    if (allocated(grid%cut)) then
      do u = 1, grid%cut%nunit
        do e = 1, grid%cut%unit_n(u)
          cb = grid%cut%unit_c(1,e,u) ; ci = grid%cut%unit_c(2,e,u)
          cj = grid%cut%unit_c(3,e,u) ; ck = grid%cut%unit_c(4,e,u)
          if (.not. is_local_block(cb)) cycle
          associate (cp => grid%blk(cb)%cond_phase(p))
          if (cp%prim(1,ci,cj,ck) > rho_empty) cycle
          s = 0._R8
          if (allocated(cp%births_gen)) s = s + cp%births_gen(1:4,ci,cj,ck)
          if (allocated(cp%imports))    s = s + cp%imports(1:4,ci,cj,ck)
          if (.not. s(1) > 0._R8) cycle
          prim_s = cp%prim(:,ci,cj,ck)
          prim_s(2:4) = s(2:4)/s(1)
          rate = unit_rate(grid, u, prim=prim_s)
          dts = 1e+5
          if (rate > 0._R8) dts = min(dts, 2._R8*grid%cut%unit_v(u)/rate)
          src_dt = min(src_dt, dts*cfl)
          end associate
        enddo
      enddo
    end if
    if (.not. filled) return
    if (obj_time_scheme%time_accurate) then
      grid%dtglobal = min(grid%dtglobal, src_dt)
      return
    endif
    floor_dt = min(floor_dt, src_dt)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      associate (cp => grid%blk(b)%cond_phase(p))
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
        if (cp%prim(1,i,j,k) > rho_empty) cycle
        if (in_unit(b, i, j, k)) cycle
        rate = 0._R8
        do d = 1, ndir
          rate = rate + sum(umax*abs(grid%blk(b)%M(i,j,k)%c(d,1:3)))
        enddo
        dts = floor_dt
        if (rate > 0._R8) dts = min(dts, cfl/rate)
        cp%dt(i,j,k) = min(cp%dt(i,j,k), dts)
      enddo ; enddo ; enddo
      end associate
    enddo
    ! the empty members of the units: the unit's step at the family's largest speed
    if (allocated(grid%cut)) then
      do u = 1, grid%cut%nunit
        rate = -1._R8
        do e = 1, grid%cut%unit_n(u)
          cb = grid%cut%unit_c(1,e,u) ; ci = grid%cut%unit_c(2,e,u)
          cj = grid%cut%unit_c(3,e,u) ; ck = grid%cut%unit_c(4,e,u)
          if (.not. is_local_block(cb)) cycle
          associate (cp => grid%blk(cb)%cond_phase(p))
          if (cp%prim(1,ci,cj,ck) > rho_empty) cycle
          if (rate < 0._R8) rate = unit_rate(grid, u, umax=umax)
          dts = floor_dt
          if (rate > 0._R8) dts = min(dts, cfl*2._R8*grid%cut%unit_v(u)/rate)
          cp%dt(ci,cj,ck) = min(cp%dt(ci,cj,ck), dts)
          end associate
        enddo
      enddo
    end if

  contains

    !> Cell (bb, ii, jj, kk) of a mesh with cut-overlap boundaries is a cut cell or a member of a group
    logical function in_unit(bb, ii, jj, kk)
      integer(kind=I4), intent(in) :: bb, ii, jj, kk
      in_unit = .false.
      if (.not. allocated(grid%blk(bb)%cut_cls)) return
      in_unit = grid%blk(bb)%cut_cls(ii,jj,kk) == 1 .or. grid%blk(bb)%cut_mate(1,ii,jj,kk) /= 0
    end function in_unit

  end subroutine bound_empty_dt


  !> The step of the cells a coupler takes mass out of (add_removal_rate): no further than the step that takes all
  !> the cell holds. Steady: each such cell's own step; time-accurate: the global step, before the minimum over the
  !> ranks. A family with no removal keeps its steps, bit for bit. Outside parallel regions.
  subroutine bound_removal_dt (p, grid)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_time_scheme
    implicit none
    integer(kind=I4),      intent(in)    :: p
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: b, i, j, k
    real(kind=R8)    :: out, dts

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      if (.not. allocated(grid%blk(b)%cond_phase(p)%imports)) cycle
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        out = - grid%blk(b)%cond_phase(p)%imports(1,i,j,k)
        if (.not. out > 0._R8) cycle
        dts = grid%blk(b)%cond_phase(p)%prim(1,i,j,k)/out
        if (obj_time_scheme%time_accurate) then
          grid%dtglobal = min(grid%dtglobal, dts)
        else
          grid%blk(b)%cond_phase(p)%dt(i,j,k) = min(grid%blk(b)%cond_phase(p)%dt(i,j,k), dts)
        endif
      enddo ; enddo ; enddo
    enddo

  end subroutine bound_removal_dt


  !> The step of a cell, one rule over the directions the mesh resolves:
  !>   1/dt = sum_d ( |u . grad xi_d| + a_d |grad xi_d| ),  d = 1, ..., ndir,
  !> with grad xi_d the row d of the metric tensor, normal to the d faces with the modulus of the
  !> inverse width of the cell across them (the edge of a skewed cell is longer), and a_d the signal
  !> speed of the closure along it. A scheme that is not split by direction needs the sum of the
  !> direction limits, not the smallest of them. The directions of a single cell add no limit: their
  !> faces give a mode only to the components odd across mirror faces, which setup_freeze does not
  !> integrate (it warns where the faces are not mirror planes). With the linearised MUSCL scheme
  !> (the van Leer, van Albada and MC slopes in smooth flow) the rule is stable for cfl <= 1 with RK2
  !> (Heun) and cfl <= 1.17 with RK3. On an axisymmetric wedge (ndir 2, delthe /= 0) the side faces are
  !> no mirrors and have no such mode (wedge_flux), but their flux turns the velocity in the (y, z) plane:
  !> the centrifugal and Coriolis terms 2 sin(delthe/2) A/V (rho w^2, -rho v w) rotate (v, w) at the rate
  !> lambda = 2 sin(delthe/2) |w| A/V = |w|/r, A/V = |grad xi_3| the inverse width across the wedge. A
  !> cloud that turns about the axis can have no speed along any resolved direction, so two terms in |w|
  !> join the sum: lambda itself, a turn of at most cfl radians per step, inside RK3's stability interval
  !> on the imaginary axis (|lambda dt| <= sqrt(3); Heun and Euler amplify a pure rotation by (1 +
  !> (lambda dt)^4/4)^(1/2) and (1 + (lambda dt)^2)^(1/2) per step, as on the resolved directions without
  !> their upwind dissipation); and, on each resolved direction d, |w| times the (y, z) part of its
  !> normal, |(grad xi_d)_yz|, as the turn can bring the swirl onto that direction within the step
  !> (without it a pure swirl takes a step of r/|w|, and its centrifugal velocity then crosses r/dr
  !> cells in it). Without swirl both are zero and the step is unchanged. The caller applies the cfl
  !> factor, the ramp and the ceilings; a cell with nothing to carry (rate 0) keeps the dt it was given.
  subroutine compute_dt_ (prim, tensor, dt)
    use ICE_Lib_Model
    use ICE_Global_m, only: ndir
    use ICE_Mod_Metrics, only: delthe
    implicit none
    real(kind=R8), dimension(:),   intent(in)    :: prim
    real(kind=R8), dimension(:,:), intent(in)    :: tensor
    real(kind=R8),                 intent(inout) :: dt

    integer(kind=I4) :: d
    real(kind=R8)    :: versor(3), gn, rate

    rate = 0._R8
    do d = 1, ndir
      gn     = norm2 ( tensor(d,:) )
      versor = tensor(d,:) / gn
      rate   = rate + ( abs( dot_product (prim(2:4), versor) ) + wavespeed_make(prim, versor) ) * gn
    enddo
    if (ndir == 2 .and. delthe /= 0._R8) rate = rate + abs(prim(4))*(2._R8*sin(0.5_R8*delthe)*norm2(tensor(3,:)) &
                                         + norm2(tensor(1,2:3)) + norm2(tensor(2,2:3)))
    if (rate > 0._R8) dt = min (dt, 1._R8/rate)

  end subroutine compute_dt_

  
  subroutine set_dt_global (grid)
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: b, p, i, j, k
    integer(kind=I4) :: n, tid, g, m, s, i1, j1, k1, i2, j2, k2

    !> Thread groups: each thread its slice of its group's blocks (orphaned: no worksharing)
    if (n_tgroups > 1) then
      tid = 0
      !$ tid = omp_get_thread_num()
      call thread_group(tid, g, m, s)
      do n = tg_first(g), tg_first(g+1) - 1
        b = tg_blocks(n)
        call cell_slice(grid%blk(b)%dim, m, s, i1, j1, k1, i2, j2, k2)
        do p = 1, ngroups
        do k = k1, k2
        do j = merge(j1, 1, k == k1), merge(j2, grid%blk(b)%dim(2), k == k2)
        do i = merge(i1, 1, k == k1 .and. j == j1), merge(i2, grid%blk(b)%dim(1), k == k2 .and. j == j2)
            grid%blk(b)%cond_phase(p)%dt(i,j,k) = grid%dtglobal
        enddo ; enddo ; enddo
        enddo
      enddo
      return
    end if

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      do p = 1, ngroups

        !$omp do collapse(3) schedule(runtime)
        do k = 1, grid%blk(b)%dim(3)
        do j = 1, grid%blk(b)%dim(2)
        do i = 1, grid%blk(b)%dim(1)
        
          grid%blk(b)%cond_phase(p)%dt(i,j,k) = grid%dtglobal
        
        end do ; end do ; end do
        !$omp end do nowait
      enddo
    enddo  
  
  end subroutine set_dt_global
  

end module ICE_Mod_dt