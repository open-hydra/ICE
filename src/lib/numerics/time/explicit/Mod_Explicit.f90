module ICE_Mod_Explicit
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Explicit_Step, Compute_Step
  public :: Shared_Step_Begin, Shared_Step_Stage, Shared_Step_Events, Shared_Step_End

contains

  !> The step of every family and cell from the state of the grid, and in a time-accurate run the one step they all
  !> take, grid%dtglobal, the smallest of them over the ranks. The iteration of the step is the one grid%iter and
  !> iter_from_call already count. Outside parallel regions.
  subroutine Compute_Step(grid)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_sim_param, obj_time_scheme, obj_condensed
    use ICE_Global_m,         only: ngroups, mat_of
    use ICE_Lib_Model,        only: assign_wavespeed_make
    use ICE_Mod_dt,           only: compute_dt, bound_empty_dt, bound_removal_dt, group_dt_min
    use ICE_Mod_Sources,      only: prime_tau, bound_burn_dt
    use ICE_Mod_MPI,          only: mpi_allreduce_min_r8
    use ICE_Mod_Timers,       only: timer_sync_begin, timer_sync_end, timer_region_begin, timer_region_end, TR_DT
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: p
    real(R8)         :: dtlocal

    grid%dtglobal = 1e+5

    call timer_region_begin(TR_DT)
    do p = 1, ngroups
      !> the first step of a run or of a grid level: the tau cap from the relaxation times of the step's state
      if (obj_sim_param%iter_from_call == 1) call prime_tau(grid, p, obj_time_scheme%tau_factor)
      call assign_wavespeed_make(p)
      !$omp parallel
      call compute_dt(p, obj_time_scheme%cfl, obj_time_scheme%cfl_rampa_iter, &
                      obj_time_scheme%dt_max, obj_time_scheme%tau_factor, grid)
      !$omp end parallel
      !> a steady run: a burning cell steps no further than its burn can take its mass
      if (.not. obj_time_scheme%time_accurate .and. (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled)) &
        call bound_burn_dt(grid, p, obj_time_scheme%tau_factor)
      !> an empty cell a source fills, or a burning family empties, steps no further than what fills it
      call bound_empty_dt(p, obj_time_scheme%cfl, grid, empties=obj_condensed(mat_of(p))%combSelect > 0 .and. &
                          (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled))
      !> a cell a coupler takes mass out of steps no further than empties it
      call bound_removal_dt(p, grid)
      !> a mesh with cut-overlap boundaries: a group steps as one, by the smaller of its members' bounded steps
      if (allocated(grid%cut)) call group_dt_min(grid, p)
    end do
    call timer_region_end(TR_DT)

    !> Global time step: smallest over all ranks. Only a time-accurate run reads
    !  it (set_dt_global, the time, the shell line); a steady run steps each cell
    !  by its own dt and would pay the collective for nothing.
    if (obj_time_scheme%time_accurate) then
      call timer_sync_begin()
      call mpi_allreduce_min_r8(grid%dtglobal, dtlocal)
      call timer_sync_end()
      grid%dtglobal = dtlocal
    end if

  end subroutine Compute_Step


  subroutine Explicit_Step(grid)
    use ICE_Advanced_Types_m
    use ICE_Global_m
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: p, srk

    call Shared_Step_Begin(grid)
    do p = 1, ngroups
      do srk = 1, nrk
        call Family_Stage(grid, p, srk)
      end do
    end do
    call Shared_Step_Events(grid)
    call Shared_Step_End(grid)

  end subroutine Explicit_Step


  ! ---------------------------------------------------------------------------------------------------------------------
  !  A step in four parts. Explicit_Step takes every stage of a family before the next family's; a coupler that drives
  !  the step stage by stage (a partitioned Runge-Kutta scheme with the gas) calls Shared_Step_Stage, every family's
  !  stage srk, for srk = 1 .. nrk, handing ICE the gas of the stage's state before each. The families do not meet
  !  within a step, so the two orders give the same step.
  ! ---------------------------------------------------------------------------------------------------------------------

  !> The start of a step: the iteration counted, the step (the coupler's or the grid's), the time, the state saved,
  !> the number of stages
  subroutine Shared_Step_Begin(grid)
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m
    use ICE_Global_m
    use ICE_Lib_Model
    use ICE_Lib_Riemann,  only: assign_riemann
    use ICE_Mod_dt
    use ICE_Lib_Newstate
    use ICE_Mod_Sources
    use ICE_Mod_BC_Fluxes
    use ICE_Mod_Fluxes
    use ICE_Lib_Residual
    use ICE_Lib_IRS,        only: residual_smoothing
    use ICE_Mod_Diagnostic, only: residual_norm
    use ICE_Mod_MPI,        only: is_local_block
    use ICE_Mod_Inflow400,  only: count_400_inflow
    use ICE_Mod_Timers,     only: timer_source_begin, timer_source_end,   &
                                  timer_flux_begin,   timer_flux_end,     &
                                  timer_halo_begin,   timer_halo_end,     &
                                  timer_region_begin, timer_region_end,   &
                                  TR_COPY, TR_ZERO, TR_SOURCE, TR_GHOST1, TR_GHOST2, &
                                  TR_BOUND, TR_FLUX, TR_RESID, TR_IRS, TR_UPDATE, TR_DIAG
    implicit none
    type(ICE_domain_type), intent(inout) :: grid

    grid%iter                    = grid%iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    obj_sim_param%iter_general   = obj_sim_param%iter_general + 1

    !> The step of the grid's state, or the one a coupler has given for this iteration (ICE_Mod_Step)
    if (grid%dt_given > 0._R8) then
      grid%dtglobal = grid%dt_given
      grid%dt_given = 0._R8
      grid%dt_limit = 0._R8
    else
      call Compute_Step(grid)
    end if
    if (obj_time_scheme%time_accurate) grid%time = grid%time + grid%dtglobal

    call timer_region_begin(TR_COPY)
    !$omp parallel
    if (obj_time_scheme%time_accurate) call set_dt_global(grid)
    call state_copy(grid)
    !$omp end parallel
    call timer_region_end(TR_COPY)

    !> The stages of the scheme (ICE_Global_m nrk)
    select case (trim(obj_time_scheme%solver_type))
    case ('euler'); nrk = 1
    case ('RK2');   nrk = 2
    case ('RK3');   nrk = 3
    case default
      write(*,'(A)') '  [ERROR] unknown time-scheme "'//trim(obj_time_scheme%solver_type)// &
                     '"; choose euler, RK2 or RK3.'
      error stop 1
    end select

  end subroutine Shared_Step_Begin


  !> Stage srk of every family
  subroutine Shared_Step_Stage(grid, srk)
    use ICE_Global_m, only: ngroups
    use ICE_Advanced_Types_m, only: ICE_domain_type
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: srk
    integer(kind=I4) :: p

    do p = 1, ngroups
      call Family_Stage(grid, p, srk)
    end do

  end subroutine Shared_Step_Stage


  !> Stage srk of family p: its models and Riemann solver, its source at the stage's state, fluxes, residual, update
  subroutine Family_Stage(grid, p, srk)
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m
    use ICE_Global_m
    use ICE_Lib_Model
    use ICE_Lib_Riemann,  only: assign_riemann
    use ICE_Mod_dt
    use ICE_Lib_Newstate
    use ICE_Mod_Sources
    use ICE_Mod_BC_Fluxes
    use ICE_Mod_Fluxes
    use ICE_Lib_Residual
    use ICE_Lib_IRS,        only: residual_smoothing
    use ICE_Mod_Diagnostic, only: residual_norm
    use ICE_Mod_MPI,        only: is_local_block, mpi_is_root
    use ICE_Mod_Inflow400,  only: count_400_inflow
    use ICE_Mod_Timers,     only: timer_source_begin, timer_source_end,   &
                                  timer_flux_begin,   timer_flux_end,     &
                                  timer_halo_begin,   timer_halo_end,     &
                                  timer_region_begin, timer_region_end,   &
                                  TR_COPY, TR_ZERO, TR_SOURCE, TR_GHOST1, TR_GHOST2, &
                                  TR_BOUND, TR_FLUX, TR_RESID, TR_IRS, TR_UPDATE, TR_DIAG
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p, srk

    call assign_all(p)
    if (len_trim(obj_time_scheme%riemann) == 0) then
      select case (trim(obj_time_scheme%model(p)))
      case ('MK');     call assign_riemann('Saurel', solid_of(p))
      case default;    call assign_riemann('Rusanov')
      end select
    else
      !> Saurel with a non-MK family is refused at set-up and at each re-read
      !  (Check_Riemann_Solver).
      call assign_riemann(trim(obj_time_scheme%riemann), solid_of(p))
    endif

    call timer_region_begin(TR_ZERO)
    call zero_residual(grid, p)
    call timer_region_end(TR_ZERO)

    if (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) then
      call timer_source_begin()
      call timer_region_begin(TR_SOURCE)
      call compute_source(grid, p)
      call timer_region_end(TR_SOURCE)
      call timer_source_end()
    end if

    call timer_halo_begin()
    call timer_region_begin(TR_GHOST1)
    call compute_ghost(grid, p)
    call timer_region_end(TR_GHOST1)
    call timer_region_begin(TR_GHOST2)
    call fill_second_ghost(grid, p)
    call timer_region_end(TR_GHOST2)
    call timer_halo_end()

    !> Particles entering through extrapolation faces (400): counted, the flux unchanged
    call count_400_inflow(grid, p)

    !> The shock-detector weights of this stage, before any face reads them: the
    !  boundary fluxes as well as the interior ones. Timed as flux.
    call timer_flux_begin()
    call timer_region_begin(TR_FLUX)
    call compute_beta(grid, p)
    call timer_region_end(TR_FLUX)
    call timer_flux_end()

    call timer_halo_begin()
    call timer_region_begin(TR_BOUND)
    call compute_bound(grid, p)
    call timer_region_end(TR_BOUND)
    call timer_halo_end()

    !> A steady burn-out keeps the boundary fluxes, from which it rebuilds the residuals it changes
    if (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) call divert_save(grid, p)

    call timer_flux_begin()
    call timer_region_begin(TR_FLUX)
    call compute_flux(grid, p)
    call timer_region_end(TR_FLUX)

    !> A steady burn-out: f of what leaves a cell whose drops are near the removal size burns at its exit. Then
    !> the mass the stage's burn generates and the stage's source in the step's rates, both of the final source
    if (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) then
      call divert_burnout(grid, p)
      call gen_accumulate(grid, p, srk)
      if (obj_sim_param%twcoupled .and. nrk > 1) call add_stage_source(grid, p, srk)
    end if

    call timer_region_begin(TR_RESID)
    call compute_residual(grid, p)
    call add_births(grid, p)
    call timer_region_end(TR_RESID)

    if (obj_irs%enabled) then
      !> irs is read again during the run: on a mesh with cut-overlap boundaries the smoothing stops the run
      if (allocated(grid%cut)) then
        if (mpi_is_root) write(*,'(A)') '[ERROR] ICE: input.ini read again: [ICE-Numerics] irs = true on a '// &
          'mesh with cut-overlap boundaries (105/106) is not supported by this version'
        error stop 1
      end if
      call timer_region_begin(TR_IRS)
      call residual_smoothing(grid, p)
      call timer_region_end(TR_IRS)
    end if

    call timer_region_begin(TR_UPDATE)
    call state_update(grid, p, srk)
    call timer_region_end(TR_UPDATE)
    call timer_flux_end()


  end subroutine Family_Stage


  !> After the last stage of every family: the drops that burn out leave (time-accurate), and the mass the burning
  !> families generated is born
  subroutine Shared_Step_Events(grid)
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m
    use ICE_Global_m
    use ICE_Mod_Sources, only: burnout_switch, gen_birth
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: p

    !> A burning family without a residue, time-accurate: the drops of a cell that are gone leave together. A steady
    !> run burns f of what leaves such a cell at its exit (divert_burnout): a removal at once has no fixed point
    if ((obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) .and. obj_time_scheme%time_accurate) then
      do p = 1, ngroups
        if (obj_condensed(mat_of(p))%combSelect > 0 .and. .not. obj_condensed(mat_of(p))%dRes > 0._R8) &
          call burnout_switch(grid, p)
      end do
    end if

    !> The mass the burning families generated in this step is born in its families, after every family's step
    if (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) call gen_birth(grid)

  end subroutine Shared_Step_Events


  !> The end of a step: the step's rates handed, the residual norm, the decision to go on, write or stop (TODO)
  subroutine Shared_Step_End(grid)
    use ICE_Advanced_Types_m
    use ICE_Config_Types_m
    use ICE_Global_m
    use ICE_Mod_Diagnostic, only: residual_norm
    use ICE_Mod_Exchange,   only: fold_groups
    use ICE_Mod_Timers,     only: timer_region_begin, timer_region_end, TR_DIAG
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: p
    logical          :: endsim, iosim, need_norm, res_stop

    !> A two-way coupled gas takes the step's rates, not the last stage's
    if (obj_sim_param%twcoupled .and. nrk > 1) then
      do p = 1, ngroups
        call hand_step_source(grid, p)
      end do
    end if
    !> A mesh with cut-overlap boundaries: a group's exchange at its holder, per unit volume of the group
    if (allocated(grid%cut)) call fold_groups(grid)

    !> res-threshold ends steady runs only, on the finest level: the density change of a
    !  time step says nothing of convergence, and a transient whose density happens to be
    !  stationary -- a cloud relaxing in velocity only -- would be declared converged at
    !  its first iteration. A time-accurate run ends on time-threshold or iter-threshold.
    !  res-threshold = 0 means "never stop on the residual".
    res_stop = .not. obj_time_scheme%time_accurate .and. obj_multigrid%MG_level == 1 &
               .and. obj_sim_param%res_threshold > 0._R8

    !> The residual norm, only on a step that reads it: the stop test, the
    !  residual file, the shell line, the last step. Every key can change at run
    !  time, so the conditions are evaluated here, every step.
    need_norm = res_stop &
           .or. due(grid%iter, obj_io%res_diter) .or. due(grid%iter, obj_io%shell_diter) &
           .or. (obj_sim_param%iter_from_call >= grid%itermax)                          &
           .or. (grid%time >= obj_sim_param%time_threshold)
    if (need_norm) then
      call timer_region_begin(TR_DIAG)
      call residual_norm(grid, obj_sim_param%residuotot, obj_sim_param%residuofam)
      call timer_region_end(TR_DIAG)
    end if

    !> A steady run ends when its density residual has fallen by res-threshold from the first
    !  non-zero one: the residual scales with the loading and with the square root of the cell
    !  count, so an absolute threshold stops the same flow at different iterations, and a dilute
    !  cloud at its first iteration. Not the first iteration's own: a cloud at rest that the gas
    !  starts to move can have no density change at its first step (none with a one-stage
    !  scheme, whose step reads the velocities at its start). While no non-zero residual has
    !  come, the residual ends nothing.
    if (res_stop .and. obj_sim_param%res_reference == 0._R8) &
      obj_sim_param%res_reference = obj_sim_param%residuotot(1)

    iosim  = (mod(grid%iter, obj_io%sol_diter) == 0) &
         .or. (grid%time >= obj_sim_param%time_from_call + obj_io%sol_dtime)

    endsim = (obj_sim_param%iter_from_call >= grid%itermax)                                   &
         .or. (res_stop .and. obj_sim_param%res_reference > 0._R8 .and.                       &
               obj_sim_param%residuotot(1) <= obj_sim_param%res_threshold * obj_sim_param%res_reference) &
         .or. (grid%time >= obj_sim_param%time_threshold)

    if (endsim) then
      obj_sim_param%TODO = 3
    elseif (iosim) then
      obj_sim_param%TODO = 2
    else
      obj_sim_param%TODO = 1
    end if

    !> Every rank took this decision from the same numbers: the iteration count,
    !  the time after the dt minimum, and a residual norm summed in one order on
    !  every rank. Nothing needs to be broadcast.

  end subroutine Shared_Step_End


  !> Iteration `iter` is one at which something happens every `every` steps.
  pure logical function due(iter, every)
    integer, intent(in) :: iter, every
    due = (every > 0) .and. (mod(iter, every) == 0)
  end function due


  !> Adds the source, heat and generation rate of stage srk of family p to the step's running sums, weighted as the update weighs
  !> the stage's residual (RK_accumulate). The first stage starts the sums afresh: RK_accumulate returns its value alone.
  subroutine add_stage_source(grid, p, srk)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Global_m,         only: nrk
    use ICE_Lib_RK,           only: RK_accumulate
    use ICE_Mod_MPI,          only: is_local_block
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p, srk
    integer(kind=I4) :: b

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      if (.not. allocated(grid%blk(b)%cond_phase(p)%source_step)) then
        allocate(grid%blk(b)%cond_phase(p)%source_step, mold=grid%blk(b)%cond_phase(p)%source)
        allocate(grid%blk(b)%cond_phase(p)%heat_step,   mold=grid%blk(b)%cond_phase(p)%heat)
        allocate(grid%blk(b)%cond_phase(p)%gen_step,    mold=grid%blk(b)%cond_phase(p)%gen_rate)
        grid%blk(b)%cond_phase(p)%source_step = 0._R8
        grid%blk(b)%cond_phase(p)%heat_step   = 0._R8
        grid%blk(b)%cond_phase(p)%gen_step    = 0._R8
      end if
      grid%blk(b)%cond_phase(p)%source_step = RK_accumulate(srk, nrk, grid%blk(b)%cond_phase(p)%source_step, &
                                                            grid%blk(b)%cond_phase(p)%source)
      grid%blk(b)%cond_phase(p)%heat_step   = RK_accumulate(srk, nrk, grid%blk(b)%cond_phase(p)%heat_step,   &
                                                            grid%blk(b)%cond_phase(p)%heat)
      grid%blk(b)%cond_phase(p)%gen_step    = RK_accumulate(srk, nrk, grid%blk(b)%cond_phase(p)%gen_step,    &
                                                            grid%blk(b)%cond_phase(p)%gen_rate)
    end do

  end subroutine add_stage_source


  !> After the last stage: source, heat and generation rate of family p become the step's, what the update integrated and so what
  !> the phase exchanged with the gas over the step.
  subroutine hand_step_source(grid, p)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Mod_MPI,          only: is_local_block
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p
    integer(kind=I4) :: b

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      grid%blk(b)%cond_phase(p)%source = grid%blk(b)%cond_phase(p)%source_step
      grid%blk(b)%cond_phase(p)%heat   = grid%blk(b)%cond_phase(p)%heat_step
      grid%blk(b)%cond_phase(p)%gen_rate = grid%blk(b)%cond_phase(p)%gen_step
    end do

  end subroutine hand_step_source


end module ICE_Mod_Explicit
