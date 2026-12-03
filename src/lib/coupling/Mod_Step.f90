!> The time step ICE shares with the solvers coupled to it, in a time-accurate run: a coupler asks each solver for the
!> step it would take (next_step), and gives all of them the smallest (give_step).
module ICE_Mod_Step
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  public :: next_step, give_step

contains

  !> The largest step [s] that ICE and a gas can take together, each with the other's state held, from the state of the
  !> domain and the gas set last (set_gas in every cell): the step the next iteration of a time-accurate run would take,
  !> no further than the gas can relax to the drops (gas_relaxation_step). The state does not change. Outside parallel
  !> regions.
  real(R8) function next_step(domain) result(dt)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_sim_param, obj_time_scheme
    use ICE_Mod_Explicit,     only: Compute_Step
    use ICE_Mod_MPI,          only: mpi_allreduce_min_r8
    use ICE_Mod_Sources,      only: gas_relaxation_step
    type(ICE_domain_type), intent(inout) :: domain
    real(R8) :: relax

    ! an iteration counts itself before it computes its step (the CFL ramp, the first step of a run)
    domain%iter                  = domain%iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    call Compute_Step(domain)
    dt = domain%dtglobal
    domain%iter                  = domain%iter - 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call - 1

    if (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) then
      call mpi_allreduce_min_r8(gas_relaxation_step(domain, obj_time_scheme%tau_factor), relax)
      dt = min(dt, relax)
    end if
    domain%dt_limit = dt

  end function next_step


  !> The next iteration of a time-accurate run takes the step dt [s]: next_step's, or a smaller one. It holds for that
  !> iteration only, and needs next_step asked since the last step: a longer step would pass ICE's limits. why is empty
  !> when the step is taken, else it says why it is not.
  subroutine give_step(domain, dt, why)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_time_scheme
    type(ICE_domain_type),         intent(inout) :: domain
    real(R8),                      intent(in)    :: dt
    character(len=:), allocatable, intent(out)   :: why

    why = ''
    if (.not. obj_time_scheme%time_accurate) then
      why = 'each cell of a steady run has its own step'
    elseif (.not. (dt > 0._R8 .and. ieee_is_finite(dt))) then
      why = 'the step is not a positive finite number'
    elseif (domain%dt_limit <= 0._R8) then
      why = 'next_step has not given the step ICE can take'
    elseif (dt > domain%dt_limit) then
      why = 'the step is longer than ICE can take (next_step)'
    else
      domain%dt_given = dt
    end if

  end subroutine give_step

end module ICE_Mod_Step
