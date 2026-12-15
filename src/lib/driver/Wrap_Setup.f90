module ICE_Wrap_Setup

  implicit none
  private
  public :: ICE_setup

contains

  subroutine ICE_setup(sim, IOgas)
    use Lib_ORION_data
    use ICE_Advanced_Types_m,  only: ICE_simulation_type
    use ICE_Config_Types_m
    use ICE_Read_Ini,          only: Read_Inifile
    use ICE_Assign_Setup,      only: Assign_Setup
    use ICE_IO_Solution
    use ICE_Global_m
    use ICE_Mod_Allocate_Data
    use ICE_Mod_Metrics
    use ICE_IO_BC,          only: Setup_BC
    use ICE_IO_Cut,         only: Setup_Cut
    use ICE_Mod_CutBand,    only: setup_cut_band
    use ICE_Setup_Materials, only: Setup_Materials
    use ICE_Lib_Heat,       only: heat_formula
    use ICE_IO_Probes,      only: Setup_Probes, Restart_Probes
    use ICE_Mod_BC_Fluxes
    use ICE_Mod_Phase
    use ICE_Mod_Multigrid,  only: Setup_Multigrid
    use ICE_Mod_Freeze,     only: setup_freeze
    use ICE_Mod_MPI,        only: mpi_is_root, partition_blocks
    use ICE_Mod_ThreadGroups, only: setup_thread_groups
    use ICE_Mod_GhostExchange, only: build_ghost_schedule, build_local_bc_index, report_bc_mix
    use ICE_Mod_Timers,     only: timer_run_begin
    use ICE_Mod_Diagnostic, only: residual_columns
    use iso_fortran_env,    only: int64
    !$ use omp_lib,         only: omp_set_schedule, omp_sched_static, omp_sched_dynamic, omp_sched_guided
    implicit none
    type(ICE_simulation_type), intent(inout)  :: sim
    type(orion_data), intent(inout), optional :: IOgas
    !> The time of a steady run, which has none: a value no time-based test
    !> reaches, written in the residual rows, the same in a new run and in a
    !> restart
    real(8), parameter :: steady_time = -1.12358132135_8
    logical :: coupled, resume
    integer :: ios, b, m

    ! Print header
    if (mpi_is_root) call Print_Header()

    ! Read and validate input.ini
    call Read_Inifile()

    ! Post-read: assign solvers, compute ncond, detect coupling
    call Assign_Setup()

    ! The materials of the phase file, their models, and the property table
    call Setup_Materials()

    obj_sim_param%HYDRA_MG = (obj_multigrid%MGL > 1)

    coupled = obj_sim_param%owcoupled .or. obj_sim_param%twcoupled

    ! Wire IO procedure pointers and resolve IC file paths
    call input_solution_setup()

    ! Allocate domain and ODP arrays (one per multigrid level)
    allocate(sim%domain(obj_multigrid%MGL))
    allocate(sim%ODP(obj_multigrid%MGL))

    ! Read mesh and initial conditions into fine level
    if (coupled) then
      if (present(IOgas)) then
        call read_ic(sim%ODP(1))
        call copyORION(IOgas, sim%OCP)
      else
        call read_ic(sim%ODP(1), sim%OCP)
      end if
    else
      call read_ic(sim%ODP(1))
    end if

    ! An error of the read, or a value that is not finite, stops the run here,
    ! before anything takes the values
    call check_ic(sim%ODP(1), gas_read = coupled .and. .not. present(IOgas))

    ! The blocks over the ranks and, inside the rank, over the thread groups
    ! (ICE_THREAD_GROUPS, default one group: every block over the whole team), decided
    ! before anything is allocated: with several groups a block's fields are first
    ! touched by its own group's threads. partition_blocks runs again below, with the
    ! same result and its report.
    call partition_blocks(size(sim%ODP(1)%block), [(sim%ODP(1)%block(b)%Ni * sim%ODP(1)%block(b)%Nj * &
                          sim%ODP(1)%block(b)%Nk, b = 1, size(sim%ODP(1)%block))], quiet=.true.)
    call setup_thread_groups(size(sim%ODP(1)%block), [(sim%ODP(1)%block(b)%Ni * sim%ODP(1)%block(b)%Nj * &
                             sim%ODP(1)%block(b)%Nk, b = 1, size(sim%ODP(1)%block))])

    ! Allocate data structure for fine level
    call allocate_data(sim%domain(1), coupled, sim%ODP(1))

    ! Setup metrics for fine level
    call setup_metrics(sim%domain(1), sim%ODP(1))

    ! Setup boundaries. Each grid level reads its own file: the fine level
    ! <prefix>bc.txt, a coarse level <prefix>bc<level>.txt (see Setup_Multigrid).
    call Setup_BC(sim%domain(1), 1)

    ! The set-up, the physical model and the numerical scheme, onto the logfile/shell
    if (mpi_is_root) call print_simulation_info()

    ! Distribute the blocks over the MPI ranks (every rank keeps the whole domain but
    ! updates only its own blocks) and build the halo exchange for the ghost fill
    call partition_blocks(sim%domain(1)%nb, &
                          [(product(sim%domain(1)%blk(b)%dim), b = 1, sim%domain(1)%nb)])
    call build_ghost_schedule(sim%domain(1), 1)
    call build_local_bc_index(sim%domain(1))

    ! A mesh with cut-overlap boundaries (105, 106): its cut file read, checked and stored, the open
    ! volumes and faces in place of the whole ones (a mesh without them is left as it is); at second order the band
    ! next to the cut (setup_cut_band). Such a mesh is solved without implicit residual smoothing
    call Setup_Cut(sim%domain(1))
    if (allocated(sim%domain(1)%cut) .and. trim(obj_space_scheme%space_reconstruction) == 'MUSCL') &
      call setup_cut_band(sim%domain(1))
    if (allocated(sim%domain(1)%cut) .and. obj_irs%enabled) then
      if (mpi_is_root) write(*,'(A)') '[ERROR] ICE: [ICE-Numerics] irs = true on a mesh with cut-overlap boundaries '// &
        '(105/106) is not supported by this version: set irs = false'
      error stop 1
    end if
    ! Nor with a periodic sector (setup_sectors): the band next to the cut takes a sector's turned seam for a plain
    ! connection
    if (allocated(sim%domain(1)%cut)) then
      do b = 1, sim%domain(1)%nb
        if (sim%domain(1)%blk(b)%sang == 0._R8) cycle
        if (mpi_is_root) write(*,'(A,I0,A)') '[ERROR] ICE: block ', b, ' is a periodic sector (200 on its k faces), '// &
          'and a periodic sector on a mesh with cut-overlap boundaries (105/106) is not supported by this version'// &
          ': run the sector without the cut, or the cut on a wedge or a planar mesh'
        error stop 1
      end do
    end if

    ! Setup gaseous phase (fine level only)
    if (coupled) call setup_gas(sim%domain(1), sim%OCP)

    ! Setup condensed phase (fine level)
    call setup_cond(sim%domain(1), sim%ODP(1))
    ! A mesh with cut-overlap boundaries: the two members of a group hold one state
    if (allocated(sim%domain(1)%cut)) call merge_cut_groups(sim%domain(1))

    ! The components odd across mirror faces one cell apart (the k faces of a 2-D mesh, the j and k
    ! faces of a 1-D one): set to zero before the coarse levels take the field, and not integrated
    call setup_freeze(sim%domain(1))

    ! With multigrid, build the coarse levels: grid, metrics, boundaries, halo
    ! schedule and the initial solution restricted onto each of them.
    if (obj_multigrid%MGL > 1) then
      call Setup_Multigrid(sim)
      ! Start solver on coarsest level; level cycling is handled in Wrap_Solve
      obj_multigrid%MG_level = obj_multigrid%MGL
    end if

    ! Fine-level itermax: iter-threshold governs for MGL=1; min with level1-iter when using MG
    if (obj_multigrid%MGL > 1) then
      sim%domain(1)%itermax = min(obj_sim_param%iter_threshold, obj_multigrid%iter_threshold(1))
    else
      sim%domain(1)%itermax = obj_sim_param%iter_threshold
    end if

    call output_solution_setup(sim%ODP(1), cut=allocated(sim%domain(1)%cut))
    ! The output buffers of the coarse levels, at their sizes: a level writes its own
    ! solution and diagnostic files (field-level<n>, residuals-level<n>, ICE_postprocess)
    do m = 2, obj_multigrid%MGL
      call output_solution_setup(sim%ODP(m))
    end do

    ! Setup probes (no-op if nprobes == 0)
    call Setup_Probes(sim%domain(1))

    ! A restart from a solution that a run went on past: the history rows
    ! written after it go, before the files take new rows
    if (.not. obj_sim_param%newrun) call Drop_History_Rows(sim%ODP(1))

    ! Open residuals file (written by root only)
    if (mpi_is_root) &
      open(newunit=obj_io%unitRES, &
           file='OUTPUT/'//trim(ICE_phase_prefix)//'residual-history.dat', &
           status='unknown', form='formatted')

    if (.not. obj_sim_param%newrun) then
      if (mpi_is_root) then
        ios = 0
        do while (ios == 0)
          read(obj_io%unitRES, *, iostat=ios)
        end do
        backspace(obj_io%unitRES)
      end if

      ! The time of the solution read (restart_time): its physical time, or the
      ! global iteration count of a steady one. A time-accurate run that starts
      ! from a steady solution starts at t = 0.
      if (obj_time_scheme%time_accurate) then
        if (restart_steady) then
          sim%domain(1)%time         = 0._8
        else
          sim%domain(1)%time         = sim%ODP(1)%solutiontime
        end if
        obj_sim_param%iter_general   = 0
      else
        obj_sim_param%iter_general   = int(sim%ODP(1)%solutiontime)
        sim%domain(1)%time           = steady_time
      end if

      ! Time-based probe rows fall on the multiples of their dtime: a restart
      ! that goes on in time writes the next one its time has not reached
      call Restart_Probes(sim%domain(1)%time, resume = obj_time_scheme%time_accurate)
    else
      if (obj_time_scheme%time_accurate) then
        sim%domain(1)%time = 0._8
      else
        sim%domain(1)%time = steady_time
      end if
      obj_sim_param%iter_general = 0
    end if

    obj_sim_param%time_from_call = sim%domain(1)%time
    sim%domain(1)%iter           = 0
    obj_sim_param%iter_from_call = 0
    obj_sim_param%res_reference  = 0._R8

    ! The counters stored with the solution (read_vtk_tec): the restart goes on
    ! as the uninterrupted run would -- CFL ramp, output cadence and numbering,
    ! residual and probe rows, grid level, the unit of res-threshold -- when
    ! that run was of the same kind, steady or time-accurate. Otherwise, or
    ! from a solution without them, the counters start as those of a new run.
    resume = .not. obj_sim_param%newrun .and. obj_io%restart%found .and. &
             (restart_steady .neqv. obj_time_scheme%time_accurate)
    if (resume) then
      obj_sim_param%iter_general   = obj_io%restart%cycle
      ! The solution is that of the finest level, and so is its iteration count
      sim%domain(1)%iter           = obj_io%restart%iteration
      obj_multigrid%MG_level       = max(1, min(obj_multigrid%MGL, obj_io%restart%grid_level))
      obj_sim_param%time_from_call = obj_io%restart%last_output_time
      obj_io%output_number         = obj_io%restart%output_number
      obj_sim_param%res_reference  = obj_io%restart%res_reference
    end if
    ! Without them a steady restart takes the first non-zero density residual
    ! of its own for the unit of res-threshold, as a new run
    if (.not. (obj_sim_param%newrun .or. obj_time_scheme%time_accurate .or. resume) .and. mpi_is_root .and. &
        obj_sim_param%res_threshold > 0._R8) write(*,'(A)') &
      ' [WARNING] restart: the solution holds no ICE_RES_REFERENCE, so res-threshold is relative to the first '// &
      'non-zero density residual of this run, not of the run it continues'

    ! A residual row: the global iteration, the time and residual_columns() norms
    if (.not. allocated(obj_sim_param%residuofam)) allocate(obj_sim_param%residuofam(5, ngroups))
    obj_sim_param%residuofam = 0._R8
    write(obj_io%unitRES_format, '(A11,I0,A7)') '(I8,E20.10,', residual_columns(), 'E20.10)'

    call Cpu_Time(obj_sim_param%cputime(1))

    ! The timers start here, at the end of set-up, so that the loop cost
    ! excludes the I/O and the partitioning, the cycle counters attach to the
    ! OpenMP pool at its full size, and a coupled run -- hydra calls ICE%setup,
    ! never ICE's own main -- gets them too.
    !> The step's per-cell loops are SCHEDULE(RUNTIME) and ICE sets that schedule
    !> itself: static. OMP_SCHEDULE therefore has no effect on ICE (a dynamic
    !> schedule on these loops dispatches per cell and cost up to 25x at 80
    !> threads); ICE_OMP_SCHEDULE=<kind>[,<chunk>] is the measurement override.
    !> ICE_TILES_PER_THREAD sets the flux kernel's tiles per thread (default 4:
    !> its tile loops are scheduled dynamically). Neither changes a result: which
    !> thread sweeps a cell is not arithmetic.
    block
      character(len=32) :: env
      integer :: status, ios, chunk
      !$ call omp_set_schedule(omp_sched_static, 0)
      call get_environment_variable('ICE_OMP_SCHEDULE', env, status=status)
      if (status == 0) then
        chunk = 0
        if (index(env, ',') > 0) then
          read(env(index(env, ',')+1:), *, iostat=ios) chunk
          if (ios /= 0) chunk = 0
          env = env(1:index(env, ',')-1)
        end if
        select case (trim(adjustl(env)))
        !$ case ('dynamic'); call omp_set_schedule(omp_sched_dynamic, chunk)
        !$ case ('guided');  call omp_set_schedule(omp_sched_guided,  chunk)
        !$ case ('static');  call omp_set_schedule(omp_sched_static,  chunk)
        case default
          if (mpi_is_root) write(*,'(A)') '  OpenMP: ICE_OMP_SCHEDULE not understood, static kept'
        end select
        if (mpi_is_root) write(*,'(A)') '  OpenMP: cell loops scheduled '//trim(env)
      end if
      call get_environment_variable('ICE_TILES_PER_THREAD', env, status=status)
      if (status == 0) then
        read(env, *, iostat=ios) tiles_per_thread
        if (ios /= 0 .or. tiles_per_thread < 1) tiles_per_thread = 1
      end if
      if (status == 0 .and. mpi_is_root) &
        write(*,'(A,I0)') '  OpenMP: flux tiles per thread ', tiles_per_thread
    end block
    if (obj_io%timers) call report_bc_mix(sim%domain(1))
    call timer_run_begin(obj_io%timers, count_cells(sim))


  contains


    !> The rows of residual-history.dat and of the probe files that a run wrote
    !> after the solution a restart reads (it went on past its last output and
    !> stopped, killed or at the time limit of a queue): the restart writes those
    !> iterations again, so they are dropped (Drop_Rows_After). Only where the
    !> solution places them exactly. One that holds the counters, in any format
    !> (restart_counters), gives its global iteration count, CYCLE: the residual
    !> rows and the iteration rows of a probe of later iterations go, and in a
    !> time-accurate run the time rows of a probe of later times too. A Tecplot
    !> ASCII solution without them holds its time and tells a steady one
    !> (restart_time): a steady restart takes back the global iteration count,
    !> and the rows of later iterations go; a time-accurate one takes back the
    !> time and counts the iterations from 0: the residual rows of later times go
    !> (their time, written E20.10, against the restart time rounded up to those
    !> digits), the time rows of a probe too, and its iteration rows stay. Any
    !> other solution (vtk and Tecplot binary without the counters, a solution of
    !> the other mode) drops nothing; one without a time stopped the run before
    !> (check_ic).
    subroutine Drop_History_Rows(IOfield)
      use iso_fortran_env, only: R8 => real64
      use ICE_IO_Probes,   only: Drop_Probe_Rows, Drop_Rows_After
      type(orion_data), intent(in) :: IOfield
      character(len=20) :: printed
      character(llen)   :: resfile
      real(R8)          :: last
      integer           :: ncol

      if (restart_steady .eqv. obj_time_scheme%time_accurate) return

      ! A residual row: the global iteration, the time and the residuals
      resfile = 'OUTPUT/'//trim(ICE_phase_prefix)//'residual-history.dat'
      ncol = 2 + residual_columns()
      if (obj_io%restart%found) then
        last = real(obj_io%restart%cycle, R8)
        if (mpi_is_root) call Drop_Rows_After(trim(resfile), ncol, 1, last, times=.false.)
        call Drop_Probe_Rows(last, times=.false.)
        if (obj_time_scheme%time_accurate) call Drop_Probe_Rows(IOfield%solutiontime * (1._R8 + 1.e-12_R8), times=.true.)
        return
      end if

      if (trim(obj_io%ini_fmt(1)) /= 'tecplot' .or. trim(obj_io%ini_fmt(2)) /= 'ascii') return
      if (obj_time_scheme%time_accurate) then
        write(printed, '(RU,E20.10)') IOfield%solutiontime
        read(printed, *) last
        if (mpi_is_root) call Drop_Rows_After(trim(resfile), ncol, 2, last, times=.true.)
        call Drop_Probe_Rows(IOfield%solutiontime * (1._R8 + 1.e-12_R8), times=.true.)
      else
        last = real(int(IOfield%solutiontime), R8)
        if (mpi_is_root) call Drop_Rows_After(trim(resfile), ncol, 1, last, times=.false.)
        call Drop_Probe_Rows(last, times=.false.)
      end if

    end subroutine Drop_History_Rows


    !> Cells in the whole domain, for the throughput figure in the timer
    !> summary. Ghost cells are excluded: they are work, but they are not part
    !> of the problem being solved.
    integer(int64) function count_cells(s) result(ntot)
      type(ICE_simulation_type), intent(in) :: s
      integer :: b
      ntot = 0_int64
      do b = 1, s%domain(1)%nb
        associate (d => s%domain(1)%blk(b)%dim)
          ntot = ntot + int(d(1), int64) * int(d(2), int64) * int(d(3), int64)
        end associate
      end do
    end function count_cells


    subroutine Print_Header()
      write(*,*)
      write(*,'(A)') ' ██  ███████  ███████'
      write(*,'(A)') ' ██  ██       ██     '
      write(*,'(A)') ' ██  ██       █████  '
      write(*,'(A)') ' ██  ██       ██     '
      write(*,'(A)') ' ██  ███████  ███████'
      write(*,*)
      write(*,'(A)') ' Integration of a Condensed phase via Eulerian methods'
      write(*,*)
    end subroutine Print_Header


    !> The set-up, the physical model and the numerical scheme, in the layout of MOSE and FUSS: sections between
    !> rules, one item per line, its value from column 35.
    subroutine print_simulation_info()
      use ICE_IO_BC, only: Print_BC_Summary
      integer :: m
      character(len=48) :: kl_text, mu_text
      character(len=160) :: text
      character(len=16) :: angle

      call section('Set-up')
      write(*,'(A)') ' Domain'
      call item('Blocks', itoa(sim%domain(1)%nb))
      write(text,'(I0)') count_cells(sim)
      call item('Cells', trim(text))
      !> The type check_mesh_type takes from the nodes of every block
      write(angle,'(F16.6)') delthe * 180._8 / pi
      select case (meshType)
      case (1)
        call item('Mesh type', '1-D')
      case (2)
        if (delthe == 0._8) then
          call item('Mesh type', '2-D, plane')
        else
          call item('Mesh type', '2-D, axisymmetric wedge of '//trim(adjustl(angle))//' degrees')
        end if
      case default
        call item('Mesh type', '3-D')
      end select
      !> The fine level's corners left out of the folding check (check_folded_cells)
      if (ncollapsed_corners > 0) call more('('//itoa(ncollapsed_corners)// &
        ' cell corners on a collapsed edge, as at an axis, not checked for folding)')
      write(*,*)
      call Print_BC_Summary()
      write(*,*)
      write(*,'(A)') ' Time and coupling'
      if (obj_time_scheme%time_accurate) then
        call item('Time step', 'global: time-accurate')
      else
        call item('Time step', 'local: steady')
      end if
      if (obj_sim_param%twcoupled) then
        call item('Gas', 'two-way coupled')
      elseif (obj_sim_param%owcoupled) then
        call item('Gas', 'one-way coupled')
      else
        call item('Gas', 'not coupled')
      end if
      call rule()

      call section('Physical model')
      write(*,'(A)') ' Families'
      if (npop(1)>0) call item('MK (monokinetic)', itoa(npop(1)))
      if (npop(2)>0) call item('IG (isotropic Gaussian)', itoa(npop(2)))
      if (npop(3)>0) call item('AG (anisotropic Gaussian)', itoa(npop(3)))
      if (coupled) then
        write(*,*)
        write(*,'(A)') ' Exchange with the gas'
        call item('Drag', trim(obj_time_scheme%drag))
        call item('Heat', trim(obj_time_scheme%heat)//' ('//heat_formula(obj_time_scheme%heatSelect)//')')
        if (any(obj_condensed(:)%evapSelect /= 0)) call item('Blowing', trim(obj_time_scheme%blowing))
      end if
      do m = 1, nmat
        write(*,*)
        write(*,'(A)') ' Material '//itoa(m)//' ('//trim(obj_condensed(m)%name)//')'
        if (coupled) then
          call item('Evaporation', trim(obj_condensed(m)%evapWord))
          if (obj_condensed(m)%evapSelect /= 0) then
            call item('Interface', trim(obj_condensed(m)%intfWord))
            if (obj_condensed(m)%liqSelect == 1) then
              if (obj_condensed(m)%use_kl) then
                kl_text = ' from the Conductivity column'
              else
                write(kl_text, '(ES12.5,A)') obj_condensed(m)%kLiq, ' W/(m K)'
              endif
              if (obj_condensed(m)%use_mul) then
                mu_text = ' from the Viscosity column'
              else
                write(mu_text, '(ES12.5,A)') obj_condensed(m)%muLiq, ' Pa s'
              endif
              call item('Liquid', 'P2T (k-liq'//trim(kl_text)//', mu-liq'//trim(mu_text)//')')
            else
              call item('Liquid', trim(obj_condensed(m)%liqWord))
            endif
            call item('Boiling', trim(obj_condensed(m)%boilWord))
          endif
          if (obj_condensed(m)%combSelect == COMB_DIRECT) then
            write(text,'(A,ES12.5,A,ES12.5,A,F0.2,A)') 'direct, q-comb ', obj_condensed(m)%qComb, &
              ' J/kg, d-stop ', obj_condensed(m)%dRes, ' m, at ', obj_condensed(m)%Tboil, ' K'
            call item('Combustion', trim(text))
          elseif (obj_condensed(m)%combSelect == COMB_BECKSTEAD) then
            write(text,'(A,ES12.5,A,ES12.5,A,F0.2,A)') 'Beckstead, q-comb ', obj_condensed(m)%qComb, &
              ' J/kg, d-stop ', obj_condensed(m)%dRes, ' m, from ', obj_condensed(m)%Tign, ' K'
            call item('Combustion', trim(text))
          else
            call item('Combustion', 'none')
          endif
        end if
        if (obj_condensed(m)%solid) then
          write(text,'(A,F0.2,A,F0.2,A,ES12.5,A,F0.2,A)') 'T-melt ', obj_condensed(m)%Tmelt, ' K, T-nuc ', &
            obj_condensed(m)%Tnuc, ' K, h-fus ', obj_condensed(m)%hFus, ' J/kg, cp-solid ', obj_condensed(m)%cpSol, &
            ' J/(kg K)'
          call item('Solidification', trim(text))
        else
          call item('Solidification', 'off')
        end if
      enddo
      ! the steady burn-out's band (Mod_BC_Fluxes.f90), where a steady family burns out
      if (.not. obj_time_scheme%time_accurate .and. &
          any(obj_condensed(1:nmat)%combSelect > 0 .and. .not. obj_condensed(1:nmat)%dRes > 0._R8)) then
        write(text,'(A,2F7.3,A)') 'steady, band', burnout_band, ' x the removal size'
        write(*,*)
        call item('Burn-out', trim(text))
        call more('(d-burnout, else the drop of m_burnout)')
      end if
      call rule()

      call section('Numerical scheme')
      write(*,'(A)') ' Space'
      if (trim(obj_space_scheme%space_reconstruction) /= 'MUSCL') then
        call item('Reconstruction', 'first order')
      else
        call item('Reconstruction', 'MUSCL')
        call item('Flux limiter', trim(obj_space_scheme%flux_limiter))
      end if
      if (obj_space_scheme%SD) call item('Shock detector', trim(obj_space_scheme%shock_detector))
      write(*,*)
      write(*,'(A)') ' Time'
      if (trim(obj_time_scheme%solver_type) == 'euler') then
        call item('Scheme', 'explicit Euler')
      else
        call item('Scheme', 'explicit '//trim(obj_time_scheme%solver_type))
      end if
      call rule()

    end subroutine print_simulation_info


    subroutine section(title)
      character(len=*), intent(in) :: title
      write(*,*)
      call rule()
      write(*,'(A)') ' '//title
      call rule()
    end subroutine section

    subroutine rule()
      write(*,'(A)') ' '//repeat('=', 89)
    end subroutine rule

    subroutine item(label, value)
      character(len=*), intent(in) :: label, value
      write(*,'(A,T35,A)') '   '//label, value
    end subroutine item

    subroutine more(value)
      character(len=*), intent(in) :: value
      write(*,'(T35,A)') value
    end subroutine more

    function itoa(i) result(t)
      integer, intent(in) :: i
      character(len=:), allocatable :: t
      character(len=16) :: a
      write(a,'(I0)') i
      t = trim(a)
    end function itoa


  end subroutine ICE_setup


end module ICE_Wrap_Setup
