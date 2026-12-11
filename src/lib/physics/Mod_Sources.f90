module ICE_Mod_Sources
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
  use ICE_Mod_MPI, only: is_local_block

  implicit none
  private
  public :: compute_source, burnout_switch, gen_accumulate, gen_birth, bound_burn_dt, prime_tau, gas_relaxation_step
  !> compute_source_ for the unit test; cell_surface for the unit test and the probes
  public :: compute_source_, cell_surface

  !> Families already warned of an unresolved evaporation step under boiling = ZGR
  logical, allocatable :: stiff_warned(:)

contains

  !> The sources of family p. The slots frozen at set-up (setup_freeze) exchange nothing with the gas:
  !> their source is zero, also for a coupler, which reads the exchange from it (exchange_rate).
  subroutine compute_source (grid, p)
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Mod_ThreadGroups, only: n_tgroups
    use ICE_Mod_Freeze,       only: nfrozen, frozen
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k, nf
    logical          :: zgr
    real(kind=R8)    :: stiff

    if (n_tgroups > 1) then
      call compute_source_grouped(grid, p)
      return
    end if

    nf = 0
    if (allocated(nfrozen)) nf = nfrozen(p)
    zgr   = obj_condensed(mat_of(p))%boilSelect > 0
    stiff = 0._R8

    !$OMP PARALLEL REDUCTION(max:stiff)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
  
      !$OMP DO COLLAPSE(3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)

        if (allocated(grid%blk(b)%cut_cls)) then
          if (source_apart(grid%blk(b), p, i, j, k)) cycle
        end if
        call compute_source_ (grid%blk(b)%cond_phase(p)%prim(:,i,j,k),   &
                              grid%blk(b)%cond_phase(p)%tau(i,j,k),      &
                              grid%blk(b)%gas_phase%prim(:,i,j,k),       &
                              grid%blk(b)%gas_phase%R(i,j,k),            &
                              grid%blk(b)%gas_phase%gam(i,j,k),          &
                              grid%blk(b)%gas_phase%k(i,j,k),            &
                              grid%blk(b)%gas_phase%mu(i,j,k),           &
                              grid%blk(b)%gas_phase%x(mat_of(p),i,j,k),  &
                              grid%blk(b)%cond_phase(p)%source(:,i,j,k), &
                              obj_condensed(mat_of(p)), nbase(p),        &
                              gas_heat=grid%blk(b)%cond_phase(p)%heat(i,j,k), &
                              burnt=grid%blk(b)%cond_phase(p)%burn(i,j,k))
        if (nf > 0) grid%blk(b)%cond_phase(p)%source(frozen(1:nf,p),i,j,k) = 0._R8
        if (zgr) stiff = max(stiff, step_mass_fraction(grid%blk(b)%cond_phase(p), i, j, k))
  
      enddo ; enddo ; enddo
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL
    if (allocated(grid%cut)) call group_source(grid, p)

    if (zgr) call stiff_warning(grid, p, stiff)

  end subroutine compute_source
          
  
  !> compute_source with thread groups: each thread sweeps its slice of its group's blocks.
  subroutine compute_source_grouped(grid, p)
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    !$ use omp_lib, only: omp_get_thread_num
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Mod_Freeze,       only: nfrozen, frozen
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k, n, tid, g, m, s, i1, j1, k1, i2, j2, k2, nf
    logical          :: zgr
    real(kind=R8)    :: stiff

    nf = 0
    if (allocated(nfrozen)) nf = nfrozen(p)
    zgr   = obj_condensed(mat_of(p))%boilSelect > 0
    stiff = 0._R8

    !$OMP PARALLEL PRIVATE(b, i, j, k, n, tid, g, m, s, i1, j1, k1, i2, j2, k2) REDUCTION(max:stiff)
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
            if (source_apart(grid%blk(b), p, i, j, k)) cycle
          end if
          call compute_source_ (grid%blk(b)%cond_phase(p)%prim(:,i,j,k),   &
                                grid%blk(b)%cond_phase(p)%tau(i,j,k),      &
                                grid%blk(b)%gas_phase%prim(:,i,j,k),       &
                                grid%blk(b)%gas_phase%R(i,j,k),            &
                                grid%blk(b)%gas_phase%gam(i,j,k),          &
                                grid%blk(b)%gas_phase%k(i,j,k),            &
                                grid%blk(b)%gas_phase%mu(i,j,k),           &
                                grid%blk(b)%gas_phase%x(mat_of(p),i,j,k),  &
                                grid%blk(b)%cond_phase(p)%source(:,i,j,k), &
                                obj_condensed(mat_of(p)), nbase(p),        &
                                gas_heat=grid%blk(b)%cond_phase(p)%heat(i,j,k), &
                                burnt=grid%blk(b)%cond_phase(p)%burn(i,j,k))
          if (nf > 0) grid%blk(b)%cond_phase(p)%source(frozen(1:nf,p),i,j,k) = 0._R8
          if (zgr) stiff = max(stiff, step_mass_fraction(grid%blk(b)%cond_phase(p), i, j, k))
      enddo ; enddo ; enddo
    enddo
    !$OMP END PARALLEL
    if (allocated(grid%cut)) call group_source(grid, p)

    if (zgr) call stiff_warning(grid, p, stiff)

  end subroutine compute_source_grouped


  !> On a mesh with cut-overlap boundaries: whether compute_source leaves out cell (i,j,k) of blk, a retired cell
  !> (it exchanges nothing: source, heat and burn 0) or the other member of a group (it takes its holder's, the
  !> source of the same state with the holder's gas: group_source)
  logical function source_apart(blk, p, i, j, k)
    use ICE_Advanced_Types_m
    type(ICE_block_type), intent(inout) :: blk
    integer(kind=I4),     intent(in)    :: p, i, j, k
    source_apart = .false.
    if (blk%cut_cls(i,j,k) == 2) then
      blk%cond_phase(p)%source(:,i,j,k) = 0._R8
      blk%cond_phase(p)%heat(i,j,k)     = 0._R8
      blk%cond_phase(p)%burn(i,j,k)     = 0._R8
      source_apart = .true.
    else if (blk%cut_mate(1,i,j,k) /= 0) then
      source_apart = any(blk%cut_hold(:,i,j,k) /= [i, j, k])
    end if
  end function source_apart


  !> The other member of each group of family p takes its holder's source, heat, burn and relaxation time
  subroutine group_source(grid, p)
    use ICE_Advanced_Types_m
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p
    integer(kind=I4) :: g, hb, hi, hj, hk, mb, mi, mj, mk
    do g = 1, grid%cut%ngroup
      hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
      hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
      mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
      mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
      grid%blk(mb)%cond_phase(p)%source(:,mi,mj,mk) = grid%blk(hb)%cond_phase(p)%source(:,hi,hj,hk)
      grid%blk(mb)%cond_phase(p)%heat(mi,mj,mk)     = grid%blk(hb)%cond_phase(p)%heat(hi,hj,hk)
      grid%blk(mb)%cond_phase(p)%burn(mi,mj,mk)     = grid%blk(hb)%cond_phase(p)%burn(hi,hj,hk)
      grid%blk(mb)%cond_phase(p)%tau(mi,mj,mk)      = grid%blk(hb)%cond_phase(p)%tau(hi,hj,hk)
    enddo
  end subroutine group_source


  !> Steady runs, a burning family: no cell steps further than its burn can take its drops' mass. The burn per unit
  !> mass grows without bound as the drops burn down (Beckstead 3 K X/(n d^n), direct as d^-2) and nothing else bounds
  !> the step by it (the tau cap bounds the drag, and only above rho_empty): each cell's step at most burn_dt_factor
  !> times its bulk density over its burn, the burn as compute_source_ evaluates it at the cell's state (the cell's tau
  !> kept), in every cell, whatever its density; and a cell at or below rho_empty that holds drops, the burnt-down tail
  !> whose relaxation time falls with the drops' size, takes compute_dt's tau cap too. A bound on the step moves no
  !> fixed point. After compute_dt.
  subroutine bound_burn_dt (grid, p, tau_factor)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Lib_Model,      only: assign_all, cons_2_prim
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p
    real(kind=R8),         intent(in)    :: tau_factor
    integer(kind=I4) :: b, i, j, k
    real(kind=R8)    :: tl, gh, bt, s(ncond(p)), zero(ncond(p)), empty1

    if (.not. obj_condensed(mat_of(p))%combSelect > 0) return
    ! compute_source_ takes the closure's procedures: this family's, before its stages bind them
    call assign_all(p)
    ! ICE's empty state, which holds no drops
    zero   = 0._R8
    s      = cons_2_prim(zero, obj_condensed(mat_of(p)))
    empty1 = s(1)
    !$OMP PARALLEL PRIVATE(b, i, j, k, tl, gh, bt, s) SHARED(empty1)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      !$OMP DO COLLAPSE(3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
        tl = grid%blk(b)%cond_phase(p)%tau(i,j,k)
        s  = 0._R8
        call compute_source_ (grid%blk(b)%cond_phase(p)%prim(:,i,j,k), tl,     &
                              grid%blk(b)%gas_phase%prim(:,i,j,k),             &
                              grid%blk(b)%gas_phase%R(i,j,k),                  &
                              grid%blk(b)%gas_phase%gam(i,j,k),                &
                              grid%blk(b)%gas_phase%k(i,j,k),                  &
                              grid%blk(b)%gas_phase%mu(i,j,k),                 &
                              grid%blk(b)%gas_phase%x(mat_of(p),i,j,k),        &
                              s, obj_condensed(mat_of(p)), nbase(p), gas_heat=gh, burnt=bt)
        if (bt > 0._R8) grid%blk(b)%cond_phase(p)%dt(i,j,k) = &
          min(grid%blk(b)%cond_phase(p)%dt(i,j,k), burn_dt_factor*grid%blk(b)%cond_phase(p)%prim(1,i,j,k)/bt)
        ! the drops of the burnt-down tail, at or below rho_empty, relax as fast as their size makes them: compute_dt's
        ! tau cap there too, with the tau of this state, wherever the cell holds drops
        if (grid%blk(b)%cond_phase(p)%prim(1,i,j,k) <= rho_empty .and.                                  &
            grid%blk(b)%cond_phase(p)%prim(1,i,j,k) > empty1 .and.                                     &
            grid%blk(b)%cond_phase(p)%prim(nbase(p),i,j,k) > 0._R8 .and. ieee_is_finite(tl) &
            .and. tl > 0._R8 .and. tau_factor > 0._R8) &
          grid%blk(b)%cond_phase(p)%dt(i,j,k) = min(grid%blk(b)%cond_phase(p)%dt(i,j,k), tau_factor*tl)
      enddo ; enddo ; enddo
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL

  end subroutine bound_burn_dt


  !> The relaxation times of compute_dt's tau cap at the first step of a run or of a grid level, which no source has
  !> set yet: an occupied cell whose tau is not finite takes the tau compute_source_ gives at its state, the value the
  !> step's first stage computes. A tau already set (a restart's hand-off) is kept. Before compute_dt.
  subroutine prime_tau (grid, p, tau_factor)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_condensed, obj_sim_param
    use ICE_Lib_Model,      only: assign_all
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p
    real(kind=R8),         intent(in)    :: tau_factor
    integer(kind=I4) :: b, i, j, k
    real(kind=R8)    :: gh, bt, s(ncond(p))

    if (.not. ((obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) .and. tau_factor > 0._R8)) return
    ! compute_source_ takes the closure's procedures: this family's
    call assign_all(p)
    !$OMP PARALLEL PRIVATE(b, i, j, k, gh, bt, s)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      !$OMP DO COLLAPSE(3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
        if (.not. grid%blk(b)%cond_phase(p)%prim(1,i,j,k) > rho_empty) cycle
        if (ieee_is_finite(grid%blk(b)%cond_phase(p)%tau(i,j,k))) cycle
        s = 0._R8
        call compute_source_ (grid%blk(b)%cond_phase(p)%prim(:,i,j,k),   &
                              grid%blk(b)%cond_phase(p)%tau(i,j,k),      &
                              grid%blk(b)%gas_phase%prim(:,i,j,k),       &
                              grid%blk(b)%gas_phase%R(i,j,k),            &
                              grid%blk(b)%gas_phase%gam(i,j,k),          &
                              grid%blk(b)%gas_phase%k(i,j,k),            &
                              grid%blk(b)%gas_phase%mu(i,j,k),           &
                              grid%blk(b)%gas_phase%x(mat_of(p),i,j,k),  &
                              s, obj_condensed(mat_of(p)), nbase(p), gas_heat=gh, burnt=bt)
      enddo ; enddo ; enddo
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL

  end subroutine prime_tau


  !> The relaxation time of drops of radius Rp and density rho_mat at the speed slip in a gas of density rho_g, with the
  !> drag coefficient Cd (infinite without drag).
  pure real(R8) function drag_time(Cd, rho_mat, Rp, rho_g, slip)
    implicit none
    real(kind=R8), intent(in) :: Cd, rho_mat, Rp, rho_g, slip

    if (Cd == 0._R8) then
      drag_time = ieee_value(1._R8, ieee_positive_inf)
    else
      drag_time = 8._R8*rho_mat*Rp / (3._R8*rho_g*Cd*slip + 1e-20)
    endif

  end function drag_time


  !> The largest step [s] over which the gas and the drops of a cell can relax to each other when each takes its step
  !> with the other's state held: tau_factor over the rate of their slip, and over that of their temperature
  !> difference. Each rate is the drops' own (the fastest family's) plus the gas's (the sum over the families), which
  !> grows with the load of drops: for one family and Stokes drag, tau/(1 + rho_p/rho_g). Heat takes the heat law's
  !> Nusselt number and the radiation. Smallest over the cells of this rank; huge with tau_factor = 0, which bounds no
  !> step by the relaxation. On a mesh with cut-overlap boundaries the cells that exchange nothing of their own are left
  !> out, as compute_source leaves them out (source_apart): a retired cell, and the other member of a group, which
  !> takes its holder's exchange. Outside parallel regions.
  real(R8) function gas_relaxation_step(grid, tau_factor) result(dt)
    use ICE_Global_m
    use ICE_Parameters_m,     only: pi, sigma_SB
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_condensed, obj_time_scheme
    use ICE_Lib_Drag,         only: drag
    use ICE_Lib_Properties,   only: mat_cp, mat_emiss
    implicit none
    type(ICE_domain_type), intent(in) :: grid
    real(kind=R8),         intent(in) :: tau_factor
    real(kind=R8), allocatable :: own(:,:,:,:), gas(:,:,:,:)   ! (slip | temperature, cell) [1/s]
    real(kind=R8)    :: rho_mat, Rp, Re, Ma, Pr, Nu, Ts, TB, rp_, rg, h, n, v, T, cvg, rate
    integer(kind=I4) :: b, p, i, j, k, nb_
    logical          :: boiling

    dt = huge(dt)
    if (.not. tau_factor > 0._R8) return

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      associate (d => grid%blk(b)%dim, g => grid%blk(b)%gas_phase)
      allocate(own(2,d(1),d(2),d(3)), gas(2,d(1),d(2),d(3)), source=0._R8)

      do p = 1, ngroups
        nb_ = nbase(p)
        associate (c => grid%blk(b)%cond_phase(p), mat => obj_condensed(mat_of(p)))
        !$OMP PARALLEL DO COLLAPSE(3) schedule(runtime) DEFAULT(SHARED) &
        !$OMP PRIVATE(i, j, k, rho_mat, Rp, Re, Ma, Pr, Nu, Ts, TB, boiling, rp_, rg, h, n, v, T, cvg)
        do k = 1, d(3)
        do j = 1, d(2)
        do i = 1, d(1)
          if (allocated(grid%blk(b)%cut_cls)) then
            if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
            if (any(grid%blk(b)%cut_hold(:,i,j,k) /= [i, j, k])) cycle
          end if
          rp_ = c%prim(1,i,j,k)
          n   = c%prim(nb_,i,j,k)
          if (.not. (rp_ > rho_empty .and. n > 0._R8)) cycle
          T   = c%prim(nb_-1,i,j,k)
          rg  = g%prim(1,i,j,k)
          cvg = g%R(i,j,k)/(g%gam(i,j,k) - 1._R8)
          call cell_surface(c%prim(:,i,j,k), g%prim(:,i,j,k), g%R(i,j,k), g%gam(i,j,k), g%k(i,j,k), g%mu(i,j,k), &
                            g%x(mat_of(p),i,j,k), mat, &
                            nb_, rho_mat, Rp, Re, Ma, Pr, Nu, Ts, TB, boiling)
          ! the slip
          v = 1._R8/drag_time(drag(Re, Ma, g%gam(i,j,k), Ts/g%prim(5,i,j,k), obj_time_scheme%dragSelect), rho_mat, Rp, &
                              rg, norm2(g%prim(2:4,i,j,k) - c%prim(2:4,i,j,k)))
          own(1,i,j,k) = max(own(1,i,j,k), v)
          gas(1,i,j,k) = gas(1,i,j,k) + v*rp_/rg
          ! the temperature difference: h [W/K] of one drop, by conduction and radiation
          h = 2._R8*Nu*g%k(i,j,k)*pi*Rp + &
              16._R8*mat_emiss(mat, Ts)*sigma_SB*pi*Rp*Rp*max(g%prim(5,i,j,k), Ts)**3
          own(2,i,j,k) = max(own(2,i,j,k), h*n/(rp_*mat_cp(mat, T)))
          gas(2,i,j,k) = gas(2,i,j,k) + h*n/(rg*cvg)
        enddo ; enddo ; enddo
        !$OMP END PARALLEL DO
        end associate
      enddo

      rate = maxval(own + gas)
      if (rate > 0._R8) dt = min(dt, tau_factor/rate)
      deallocate(own, gas)
      end associate
    enddo

  end function gas_relaxation_step


  !> The fraction of a cell's bulk density its mass source removes in one step, dt |S_1|/rho_p (0 in an empty cell)
  pure function step_mass_fraction(phase, i, j, k) result(f)
    use ICE_Global_m,          only: rho_empty
    use ICE_Advanced_Types_m
    implicit none
    type(ICE_cond_phase_type), intent(in) :: phase
    integer(kind=I4),          intent(in) :: i, j, k
    real(kind=R8) :: f

    f = 0._R8
    if (phase%prim(1,i,j,k) > rho_empty) f = phase%dt(i,j,k)*abs(phase%source(1,i,j,k))/phase%prim(1,i,j,k)

  end function step_mass_fraction


  !> Once per family: a step that removes more than half of a cell's drop mass leaves the switch at the boiling
  !> temperature unresolved, and the result of the run is not to be trusted
  subroutine stiff_warning(grid, p, stiff)
    use ICE_Global_m,         only: ngroups, mat_of
    use ICE_Advanced_Types_m
    use ICE_Mod_MPI,          only: mpi_rank_
    implicit none
    type(ICE_domain_type), intent(in) :: grid
    integer(kind=I4),      intent(in) :: p
    real(kind=R8),         intent(in) :: stiff

    if (.not. allocated(stiff_warned)) then
      allocate(stiff_warned(ngroups))
      stiff_warned = .false.
    end if
    if (stiff <= 0.5_R8 .or. stiff_warned(p)) return
    stiff_warned(p) = .true.
    write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES10.3,A,ES10.3,A)') ' [WARNING] boiling = ZGR, family ', p, ' (material ', &
      mat_of(p), ', rank ', mpi_rank_, '): at iteration ', grid%iter, ', time ', grid%time, &
      ', a step removes ', stiff, ' of a cell''s drop mass (more than 0.5): the step does not resolve the '// &
      'evaporation at the boiling temperature and the result is not trusted; lower dt-max'

  end subroutine stiff_warning


  !> The kinematics and the surface of a cell's drops, the only place they are formed: the source takes them, and
  !> so does the probe of the surface temperature. Ts is the mean temperature without P2T and below the boiling
  !> regime (boiling, at the boiling temperature TB).
  subroutine cell_surface(cond_prim, gas_prim, gas_R, gas_gam, gas_k, gas_mu, gas_x, mat, nb, rho_mat, Rp, Re, Ma, Pr, &
                          Nu, Ts, &
                          TB, boiling)
    use ICE_Parameters_m, only: pi, I4
    use ICE_Config_Types_m, only: condensed_phase_t, obj_time_scheme
    use ICE_Lib_Heat
    use ICE_Lib_Properties, only: mat_rho
    use ICE_Lib_Drop_Surface, only: drop_surface
    use ICE_Lib_Evaporation, only: evaporation, blowingFactor, nep, iLv, icpv
    use ICE_Lib_Properties, only: mat_rho, mat_psat, mat_lv, mat_cpv, mat_emiss
    implicit none
    real(kind=R8), dimension(:), intent(in)  :: cond_prim, gas_prim
    real(kind=R8),               intent(in)  :: gas_R, gas_gam, gas_k, gas_mu
    real(kind=R8),               intent(in)  :: gas_x   !> the material's fraction in the gas (set_gas_fraction)
    type(condensed_phase_t),     intent(in)  :: mat
    integer(kind=I4),            intent(in)  :: nb
    real(kind=R8),               intent(out) :: rho_mat, Rp, Re, Ma, Pr, Nu, Ts, TB
    logical,                     intent(out) :: boiling

    integer(kind=I4) :: n

    !> Slots of the closure: T is n-1, the number density n
    n = nb

    !> Condensed-material density at the particle temperature
    rho_mat = mat_rho(mat, cond_prim(n-1))

    !> Particles radius 
    Rp = (0.75_R8*cond_prim(1) / (cond_prim(n)*pi*rho_mat))**(1._R8/3._R8)

    !> Reynolds number
    Re = 2._R8*gas_prim(1)*Rp*norm2(gas_prim(2:4)-cond_prim(2:4))/gas_mu
    !Re = max(Re,1.e-15_R8)
  
    !> Mach number
    Ma = norm2(gas_prim(2:4)-cond_prim(2:4)) / (gas_gam*gas_R*gas_prim(5))**0.5_R8

    !> Prandtl number
    Pr = gas_gam/(gas_gam-1._R8)*gas_R*gas_mu/gas_k

    !> Nusselt number of the heat law
    Nu = heat(Re,Pr,Ma,obj_time_scheme%heatSelect)

    !> Surface temperature
    call drop_surface(cond_prim, gas_prim, gas_R, gas_gam, gas_k, gas_mu, gas_x, mat, n, rho_mat, Rp, Re, Nu, Ts, TB, &
                      boiling)

  end subroutine cell_surface


  !> The burn-out of family p, after its last stage (of every family's, ICE_Mod_Explicit). Its drops burn without a residue (d-stop 0): in a cell where they
  !> burn (direct at its burning temperature, Beckstead from T-ign) and are at or below the removal size (d-burnout,
  !> else a drop mass of m_burnout), or where the mass the step took is all that is left, every drop goes at once.
  !> The cell is emptied (every primitive to ICE's empty state but its velocity, which stays). What it held is added
  !> to the cell's record of removals (removed), which a coupler takes with take_removed: the mass, momentum and
  !> energy the gas receives, and the mass generated from the remnant, which is born in the generation family.
  subroutine burnout_switch (grid, p)
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Parameters_m,   only: pi
    use ICE_Config_Types_m, only: obj_condensed, obj_sim_param, COMB_DIRECT
    use ICE_Lib_Model,      only: prim_2_cons, cons_2_prim
    use ICE_Lib_Properties, only: mat_rho
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k, n, g
    real(kind=R8)    :: mb, dt, held(ncond(p)), zero(ncond(p)), empty(ncond(p)), Ton, sm(6), q(ncond(p)), s1
    real(kind=R8), allocatable :: before(:,:)
    logical          :: gone, step_mean

    !> A mesh with cut-overlap boundaries: what each group's holder held before (the group's, per unit volume of
    !> the group; its other member holds 0)
    if (allocated(grid%cut)) then
      allocate(before(6, grid%cut%ngroup))
      do g = 1, grid%cut%ngroup
        before(:,g) = grid%blk(grid%cut%grp_hold(1,g))%cond_phase(p)%removed(:,grid%cut%grp_hold(2,g), &
                                                                             grid%cut%grp_hold(3,g), grid%cut%grp_hold(4,g))
      enddo
    end if

    n    = nbase(p)
    ! the mass the step took: the step's rate (add_stage_source), which the gas receives, whether or not ICE has
    ! handed it yet (hand_step_source)
    step_mean = obj_sim_param%twcoupled .and. nrk > 1
    zero = 0._R8
    associate (mat => obj_condensed(mat_of(p)))
    empty = cons_2_prim(zero, mat)
    ! the temperature from which the drops burn: as the burning branches of compute_source_ test it
    Ton = mat%Tign
    if (mat%combSelect == COMB_DIRECT) Ton = mat%Tboil*(1._R8 - 1.e-10_R8)
    ! the cell's state is copied in and out: an associate name inside the loop is shared by the threads under ifx
    !$OMP PARALLEL PRIVATE(b, i, j, k, mb, dt, held, gone, sm, q, s1)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      !$OMP DO COLLAPSE(3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
          q  = grid%blk(b)%cond_phase(p)%prim(:,i,j,k)
          if (step_mean) then
            s1 = grid%blk(b)%cond_phase(p)%source_step(1,i,j,k)
          else
            s1 = grid%blk(b)%cond_phase(p)%source(1,i,j,k)
          endif
          if (.not. (q(1) > empty(1) .and. q(n) > 0._R8)) cycle
          ! a drop that does not burn is not removed: it stays an inert drop, whatever its size
          if (q(n-1) < Ton) cycle
          dt = grid%blk(b)%cond_phase(p)%dt(i,j,k)
          mb = m_burnout
          if (mat%dBurn > 0._R8) mb = pi/6._R8*mat_rho(mat, q(n-1))*mat%dBurn**3
          gone = q(1) <= mb*q(n)
          if (s1 < 0._R8) gone = gone .or. q(1) <= -s1*dt
          if (.not. (gone .and. dt > 0._R8)) cycle
          held = prim_2_cons(q, mat)
          ! the remnant burns at once. The mass it generates is born with its velocity, at its temperature, with
          ! the step's other births at the end of the step (gen_due holds rates, so it takes sm/dt); the gas gets
          ! the rest
          sm = 0._R8
          if (mat%genFam > 0) then
            sm = gen_of(held(1), q(2:4), q(n-1), mat)
            grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k) = grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k) + sm/dt
          endif
          grid%blk(b)%cond_phase(p)%removed(1,i,j,k)   = grid%blk(b)%cond_phase(p)%removed(1,i,j,k)   + held(1) - sm(1)
          grid%blk(b)%cond_phase(p)%removed(2:4,i,j,k) = grid%blk(b)%cond_phase(p)%removed(2:4,i,j,k) + held(2:4) &
                                                       - sm(2:4)
          grid%blk(b)%cond_phase(p)%removed(5,i,j,k)   = grid%blk(b)%cond_phase(p)%removed(5,i,j,k)   + held(n-1) &
                                                       - sm(5)
          grid%blk(b)%cond_phase(p)%removed(6,i,j,k)   = grid%blk(b)%cond_phase(p)%removed(6,i,j,k)   + sm(1)
          ! the drops are gone: ICE's empty state but for the velocity, which stays, since the MK flux upwinds at the
          ! mean of two cells' normal velocities and an emptied cell at rest halves its inflow; the temperature too goes
          ! to the empty state, below T-ign, or the empty state's one large drop would burn
          grid%blk(b)%cond_phase(p)%prim(1,i,j,k)  = empty(1)
          grid%blk(b)%cond_phase(p)%prim(5:,i,j,k) = empty(5:)
      enddo ; enddo ; enddo
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL
    end associate
    if (allocated(grid%cut)) call fold_removed()

  contains

    !> Each group's holder takes what both members removed in this call, weighted by their volumes, per unit volume
    !> of the group, and the other member's record is 0 again: the holder's whole gain when the two are alike
    subroutine fold_removed()
      integer(kind=I4) :: hb, hi, hj, hk, mb, mi, mj, mk
      real(kind=R8)    :: w, gain(6)
      do g = 1, grid%cut%ngroup
        hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
        hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
        mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
        mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
        w = grid%blk(mb)%vol(mi,mj,mk)/grid%cut%grp_vol(g)
        gain = grid%blk(hb)%cond_phase(p)%removed(:,hi,hj,hk) - before(:,g)
        grid%blk(hb)%cond_phase(p)%removed(:,hi,hj,hk) = grid%blk(hb)%cond_phase(p)%removed(:,hi,hj,hk) &
          + w*(grid%blk(mb)%cond_phase(p)%removed(:,mi,mj,mk) - gain)
        grid%blk(mb)%cond_phase(p)%removed(:,mi,mj,mk) = 0._R8
      enddo
    end subroutine fold_removed

  end subroutine burnout_switch


  !> The birth packet of the mass generated by a mass dm of the burning material mat, burning with velocity u at
  !> temperature T: nuGen dm born in the material's generation family, each drop with the diameter d-gen
  !> (birth_packet). dm is an amount [kg/m^3] or a rate [kg/(m^3 s)], and the packet is the same.
  pure function gen_of(dm, u, T, mat) result(sm)
    use ICE_Config_Types_m, only: condensed_phase_t
    use ICE_Mod_Exchange,   only: birth_packet
    real(kind=R8),           intent(in) :: dm, u(3), T
    type(condensed_phase_t), intent(in) :: mat
    real(kind=R8) :: sm(6)
    sm = birth_packet(mat%genFam, mat%nuGen*dm, u, T, mat%dGen)
  end function gen_of


  !> In stage srk of family p, after its fluxes: the mass its burning generates in this stage, at the stage's state,
  !> added to the step's sum with the weight the update gives the stage (RK_accumulate, on a sum that starts from 0:
  !> Euler r1, RK2 (r1 + r2)/2, RK3 r1/6 + r2/6 + 2 r3/3). Over the step the generation family so receives what the
  !> burning family burnt. gen_due holds the sum as a birth packet; gen_rate its mass, momentum and energy, which
  !> the gas does not receive (exchange_rate). A two-way coupled gas with more than one stage takes each stage's
  !> exchange: gen_rate is then the stage's, and the step's sum after the step (hand_step_source).
  subroutine gen_accumulate (grid, p, srk)
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_condensed, obj_sim_param
    use ICE_Lib_RK,         only: RK_accumulate
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p, srk
    integer(kind=I4) :: b, i, j, k, n
    real(kind=R8)    :: r(6)
    logical          :: stage_rates

    if (obj_condensed(mat_of(p))%genFam == 0) return
    n = nbase(p)
    stage_rates = obj_sim_param%twcoupled .and. nrk > 1
    associate (mat => obj_condensed(mat_of(p)))
    !$OMP PARALLEL PRIVATE(b, i, j, k, r)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      !$OMP DO COLLAPSE(3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)
        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
        r = 0._R8
        if (grid%blk(b)%cond_phase(p)%burn(i,j,k) > 0._R8) &
          r = gen_of(grid%blk(b)%cond_phase(p)%burn(i,j,k), grid%blk(b)%cond_phase(p)%prim(2:4,i,j,k), &
                     grid%blk(b)%cond_phase(p)%prim(n-1,i,j,k), mat)
        grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k)  = &
          RK_accumulate(srk, nrk, grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k), r)
        ! the rate of the stage when the gas takes each stage's exchange (add_stage_source sums it), else the sum
        if (stage_rates) then
          grid%blk(b)%cond_phase(p)%gen_rate(:,i,j,k) = r(1:5)
        else
          grid%blk(b)%cond_phase(p)%gen_rate(:,i,j,k) = grid%blk(b)%cond_phase(p)%gen_due(1:5,i,j,k)
        endif
      enddo ; enddo ; enddo
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL
    end associate

  end subroutine gen_accumulate


  !> At the end of a step, once every family has taken it: the mass each burning family generated (gen_due) is born
  !> in its generation family, and gen_due is cleared. A time-accurate run (one dt for every family) adds dt times it
  !> to the cells at once (add_birth). A steady run (each cell its own dt) makes it the births in force on the
  !> generation family over its next step (births_gen), so that the fixed point does not depend on either family's dt.
  subroutine gen_birth (grid)
    use ICE_Global_m
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m, only: obj_condensed, obj_time_scheme
    use ICE_Mod_Exchange,   only: add_birth
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: b, i, j, k, p, ps
    logical :: steady

    steady = .not. obj_time_scheme%time_accurate
    ! a steady run: this step's births replace the last step's
    if (steady) then
      do p = 1, ngroups
        ps = obj_condensed(mat_of(p))%genFam
        if (ps == 0) cycle
        do b = 1, grid%nb
          if (.not. is_local_block(b)) cycle
          if (.not. allocated(grid%blk(b)%cond_phase(ps)%births_gen)) &
            allocate(grid%blk(b)%cond_phase(ps)%births_gen(6, grid%blk(b)%dim(1), grid%blk(b)%dim(2), &
                                                           grid%blk(b)%dim(3)))
          grid%blk(b)%cond_phase(ps)%births_gen = 0._R8
        enddo
      enddo
    endif
    do p = 1, ngroups
      ps = obj_condensed(mat_of(p))%genFam
      if (ps == 0) cycle
      if (allocated(grid%cut) .and. .not. steady) call birth_groups()
      !$OMP PARALLEL PRIVATE(b, i, j, k)
      do b = 1, grid%nb
        if (.not. is_local_block(b)) cycle
        !$OMP DO COLLAPSE(3) schedule(runtime)
        do k = 1, grid%blk(b)%dim(3)
        do j = 1, grid%blk(b)%dim(2)
        do i = 1, grid%blk(b)%dim(1)
          if (allocated(grid%blk(b)%cut_cls)) then
            if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
          end if
          if (all(grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k) == 0._R8)) cycle
          if (steady) then
            grid%blk(b)%cond_phase(ps)%births_gen(:,i,j,k) = grid%blk(b)%cond_phase(ps)%births_gen(:,i,j,k) &
                                                           + grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k)
          else
            call add_birth(grid%blk(b), ps, i, j, k, &
                           grid%blk(b)%cond_phase(p)%dt(i,j,k)*grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k))
          endif
          grid%blk(b)%cond_phase(p)%gen_due(:,i,j,k) = 0._R8
        enddo ; enddo ; enddo
        !$OMP END DO nowait
      enddo
      !$OMP END PARALLEL
    enddo

  contains

    !> A mesh with cut-overlap boundaries, a time-accurate run: what the two members of each group of family p
    !> generated, weighted by their volumes, is born at the group's holder for the group (add_birth), and both are
    !> cleared, so that the cell loop leaves them; a group's other member takes no birth of its own
    subroutine birth_groups()
      integer(kind=I4) :: g, hb, hi, hj, hk, mb, mi, mj, mk
      real(kind=R8)    :: w, due(6)
      do g = 1, grid%cut%ngroup
        hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
        hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
        mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
        mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
        w = grid%blk(mb)%vol(mi,mj,mk)/grid%cut%grp_vol(g)
        due = grid%blk(hb)%cond_phase(p)%gen_due(:,hi,hj,hk)
        due = due + w*(grid%blk(mb)%cond_phase(p)%gen_due(:,mi,mj,mk) - due)
        if (any(due /= 0._R8)) call add_birth(grid%blk(hb), ps, hi, hj, hk, &
                                              grid%blk(hb)%cond_phase(p)%dt(hi,hj,hk)*due)
        grid%blk(hb)%cond_phase(p)%gen_due(:,hi,hj,hk) = 0._R8
        grid%blk(mb)%cond_phase(p)%gen_due(:,mi,mj,mk) = 0._R8
      enddo
    end subroutine birth_groups

  end subroutine gen_birth


  !> The source of one cell. gas_heat is the heat the gas receives that the source does not carry [W/m^3]: the heat of
  !> reaction of a burning material (combustion = direct), 0 otherwise; the gas takes -source plus gas_heat.
  subroutine compute_source_ (cond_prim, cond_tau, gas_prim, gas_R, gas_gam, gas_k, gas_mu, gas_x, source, mat, nb, &
                              gas_heat, &
                              Ts_out, burnt)
    use ICE_Parameters_m, only: pi, sigma_SB, I4
    use ICE_Config_Types_m, only: condensed_phase_t, obj_time_scheme, COMB_DIRECT, COMB_BECKSTEAD
    use ICE_Lib_Model
    use ICE_Lib_Drag
    use ICE_Lib_Evaporation, only: evaporation, blowingFactor, zgrBoiling, burnRate, becksteadRate, nep, iLv, icpv, iYinf
    use ICE_Lib_Properties, only: mat_psat, mat_lv, mat_cpv, mat_emiss, mat_e, mat_cp_const, mat_kl
    implicit none
    real(kind=R8), dimension(:), intent(in)    :: cond_prim, gas_prim
    real(kind=R8),               intent(inout) :: cond_tau
    real(kind=R8),               intent(in)    :: gas_R, gas_gam, gas_k, gas_mu
    !> the material's fraction in the gas around the drops (set_gas_fraction): the vapour mass fraction of an evaporating
    !> material, the effective oxidiser mole fraction of a Beckstead one
    real(kind=R8),               intent(in)    :: gas_x
    real(kind=R8), dimension(:), intent(inout) :: source
    type(condensed_phase_t),     intent(in)    :: mat
    integer(kind=I4),            intent(in)    :: nb
    real(kind=R8),               intent(out)   :: gas_heat
    real(kind=R8), optional,     intent(out)   :: Ts_out
    real(kind=R8), optional,     intent(out)   :: burnt   !> the mass the drops burn per unit volume and time [kg/(m^3 s)]

    integer(kind=I4) :: n, ng
    real(kind=R8)    :: Rp, Re, Ma, Pr, Tr, Ts, TB
    real(kind=R8)    :: Cd, Nu
    real(kind=R8)    :: rho_mat, mdot, Qconv, Qevap, carry, cpg, Lv, Qburn, burnt_
    logical          :: override_Qdot, boiling
    real(kind=R8)    :: force(6)
    real(kind=R8)    :: ep(nep)

    !> Slots of the closure: T is n-1, the number density n
    n = nb
    ng = size(gas_prim)

    !> Density, radius, Re, Ma, Pr, Nu, the surface temperature Ts and the boiling regime
    call cell_surface(cond_prim, gas_prim, gas_R, gas_gam, gas_k, gas_mu, gas_x, mat, n, rho_mat, Rp, Re, Ma, Pr, Nu, &
                      Ts, TB, boiling)

    !> Temperature ratio
    Tr = Ts/gas_prim(5)

    !> Drag coefficient
    Cd = drag(Re,Ma,gas_gam,Tr,obj_time_scheme%dragSelect)

    !> Slip velocity
    force(2:4) = gas_prim(2:4) - cond_prim(2:4)

    !> Convective heat exchange of a single particle [W]
    Qconv = 2._R8*Nu*gas_k*pi*Rp*(gas_prim(ng)-Ts)

    !> Mass exchange of a single particle [kg/s], negative while the particle
    !  evaporates, from the surface state. Qevap comes back in W; the latent sink is not
    !  included here, every closure's source_make adds it as -force(1)*L_v(T). A Psat
    !  column in the property table replaces the Clausius-Clapeyron curve, and Lv and Cpv
    !  columns replace the INI values at the surface temperature.
    ep = mat%ep
    if (mat%evapSelect > 0) ep(iYinf) = gas_x
    if (mat%use_lv)  ep(iLv)  = mat_lv(mat, Ts)
    if (mat%use_cpv) ep(icpv) = mat_cpv(mat, Ts)
    if (boiling) then
      !> ZGR: the flash fed by the superheat (by the parabolic conduction of a P2T drop) and the heat-fed rate
      cpg = gas_gam*gas_R/(gas_gam - 1._R8)
      if (mat%liqSelect == 1) then
        call zgrBoiling(cond_prim(n-1), TB, 2._R8*Rp, gas_k, cpg, Nu, gas_prim(ng), ep(iLv), mdot, Qevap, &
                        kCond=mat_kl(mat, cond_prim(n-1)))
      else
        call zgrBoiling(cond_prim(n-1), TB, 2._R8*Rp, gas_k, cpg, Nu, gas_prim(ng), ep(iLv), mdot, Qevap)
      endif
      override_Qdot = .true.
    elseif (mat%use_psat) then
      call evaporation(gas_prim(1), gas_prim(ng), gas_gam, gas_R, gas_mu, gas_k,  &
                       Ts, 2._R8*Rp, Re,                                          &
                       mat%evapSelect, mat%intfSelect,                            &
                       ep, mdot, Qevap, override_Qdot,                  &
                       psatExt=mat_psat(mat, Ts))
    else
      call evaporation(gas_prim(1), gas_prim(ng), gas_gam, gas_R, gas_mu, gas_k,  &
                       Ts, 2._R8*Rp, Re,                                          &
                       mat%evapSelect, mat%intfSelect,                            &
                       ep, mdot, Qevap, override_Qdot)
    endif

    if (override_Qdot) then
      !> ASM and TC resolve the gas-side heat inside their own film, Stefan flow
      !  included, so their value replaces the Nusselt one rather than correcting it
      Qconv = Qevap
    elseif (obj_time_scheme%blowSelect == 1) then
      !> Outgoing vapour thickens the thermal film and cuts the convective heat
      Qconv = Qconv * blowingFactor(gas_gam, gas_R, gas_mu, gas_k, rho_mat, &
                                    2._R8*Rp, 4._R8/3._R8*pi*Rp**3*rho_mat, mdot)
    endif

    !> force(1) is the mass leaving the condensed phase per unit volume and time,
    !  force(5) the heat entering it
    force(1) = - mdot*cond_prim(n)
    force(5) = Qconv*cond_prim(n)                  
      
    !> Radiative heat exchange over the whole particle surface
    force(5) = force(5) + mat_emiss(mat, Ts)*sigma_SB * 4._R8*pi*Rp*Rp*cond_prim(n)*(gas_prim(ng)**4._I4-Ts**4._I4)

    !> P2T or boiling: the vapour leaves at the surface temperature; the closure's latent sink at the mean temperature
    !  is corrected to Lv(Ts) + e(Ts) - e(T)
    if (mat%liqSelect == 1 .or. boiling) then
      if (mat%cs_varies) then
        carry = mat_e(mat, Ts) - mat_e(mat, cond_prim(n-1))
      else
        carry = mat_cp_const(mat)*(Ts - cond_prim(n-1))
      endif
      force(5) = force(5) - force(1)*((ep(iLv) - mat_lv(mat, cond_prim(n-1))) + carry)
    endif

    !> Direct combustion: a drop at or above its burning temperature and larger than the residue burns while its rate is
    !  positive. Every heat it receives feeds the vapour, so the closure's latent sink cancels it and the drop keeps
    !  its temperature; the vapour leaves with the drop's energy and its heat of reaction goes to the gas. Otherwise
    !  the drop exchanges as an inert one. The temperature is compared within 1e-10 of boiling-temperature, so that
    !  the round-off of the energy does not switch a drop held there off.
    Qburn = 0._R8; burnt_ = 0._R8
    if (mat%combSelect == COMB_DIRECT) then
      if (cond_prim(n-1) >= mat%Tboil*(1._R8 - 1.e-10_R8) .and. 2._R8*Rp > mat%dRes) then
        cpg  = gas_gam*gas_R/(gas_gam - 1._R8)
        !> the model's latent heat is the material's at the burning temperature; the closure's sink, the material's
        !  at the drop's temperature, is cancelled as it is
        Lv   = mat_lv(mat, mat%Tboil)
        mdot = burnRate(gas_prim(ng), gas_k, cpg, cond_prim(n-1), 2._R8*Rp, Nu, Lv, mat%qComb)
        if (mdot > 0._R8) then
          force(1) = mdot*cond_prim(n)
          force(5) = force(1)*mat_lv(mat, cond_prim(n-1))
          Qburn    = force(1)*mat%qComb
          burnt_   = force(1)
        endif
      endif
    elseif (mat%combSelect == COMB_BECKSTEAD) then
      !> Beckstead: a drop at or above T-ign and larger than the residue burns on the d^n law. The law has no latent
      !  sink, so the closure's is cancelled; beta-part of the heat of reaction heats the drop, and the gas, which
      !  receives the whole of it, pays that share through the drop's energy.
      if (cond_prim(n-1) >= mat%Tign .and. 2._R8*Rp > mat%dRes) then
        mdot     = becksteadRate(2._R8*Rp, rho_mat, mat%Kburn, mat%nBurn, gas_x)
        force(1) = mdot*cond_prim(n)
        force(5) = force(5) + force(1)*(mat_lv(mat, cond_prim(n-1)) + mat%betaPart*mat%qComb)
        Qburn    = force(1)*mat%qComb
        burnt_   = force(1)
      endif
    endif
    gas_heat = Qburn
    if (present(burnt)) burnt = burnt_

    !> Particles relaxation time (infinite without drag, so every relaxation term vanishes exactly)
    cond_tau = drag_time(Cd, rho_mat, Rp, gas_prim(1), norm2(gas_prim(2:4)-cond_prim(2:4)))
    !> Use only for Vie validation test
    !> cond_tau = 5.0_R8
    force(6) = cond_tau

    !> Source terms
    source = source_make(cond_prim,force,mat)

    if (present(Ts_out)) Ts_out = Ts

  end subroutine compute_source_
    

end module ICE_Mod_Sources