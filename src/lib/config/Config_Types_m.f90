module ICE_Config_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ICE_Parameters_m
  use ICE_Lib_Evaporation, only: nep

  implicit none
  private

  !> The burning models of a material (condensed_phase_t%combSelect; 0 = none), numbered as IGLOO numbers them
  integer, parameter, public :: COMB_BECKSTEAD = 1, COMB_DIRECT = 2

  !! ------------------------------------------------------
  !! Simulation Parameters --------------------------------
  !! ------------------------------------------------------
  type :: simulation_parameters_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: phase ! ATLAS name of the condensed phase this solver reads ('' = keep prefix)
    character(len=llen) :: gas_phase ! ATLAS name of the gas phase ('' = INPUT/phase.txt), read by combustion = direct
    logical   :: newrun          ! Restart flag (true = new run)
    real(R8)  :: res_threshold   ! Min residual to stop execution
    real(R8)  :: time_threshold  ! Max physical time to stop execution
    integer   :: iter_threshold  ! Max iterations to stop execution
    ! Computed at runtime (not registered)
    logical   :: owcoupled = .false.
    logical   :: twcoupled = .false.
    ! Useful variables
    integer   :: iter_general   = 0
    integer   :: iter_from_call = 0
    real(R8)  :: time_from_call = 0._R8
    integer   :: nthreads
    real(R8)  :: cputime(2)
    integer   :: TODO
    logical   :: HYDRA_time_accurate = .false.
    logical   :: HYDRA_postprocess   = .false.
    logical   :: HYDRA_MG            = .false.
    ! Global residual (L2 norm, updated each iteration)
    real(R8)  :: residuotot(5) = 0._R8
    ! The same norms of each family alone, (5, ngroups): residual-history.dat writes them after the global
    ! ones when there are several families
    real(R8), allocatable :: residuofam(:,:)
    ! The unit of res-threshold: the first non-zero density residual of the run on the finest level (0 = not yet)
    real(R8)  :: res_reference = 0._R8
  end type simulation_parameters_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Input-Output -----------------------------------------
  !! ------------------------------------------------------
  !> The counters stored with every solution (data set auxiliary data of the
  !> Tecplot files, field data of the vtk files) and read back by a restart, so
  !> that the restarted run goes on as the uninterrupted one would: CFL ramp,
  !> output cadence and numbering, residual and probe rows, grid level and the
  !> unit of res-threshold (IO_Solution, restart_counter_names)
  type :: restart_counters_t
    logical  :: found = .false.            ! The restart solution holds them all
    integer  :: cycle = 0                  ! Global iteration count, over every grid level (CYCLE)
    integer  :: iteration = 0              ! Iteration count of the finest level
    integer  :: output_number = 0          ! Number of the last numbered solution
    integer  :: grid_level = 1             ! Grid level being solved
    real(R8) :: last_output_time = 0._R8   ! Time of the last time-based solution
    real(R8) :: res_reference = 0._R8      ! The unit of res-threshold (0 = not yet)
  end type restart_counters_t

  type :: io_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    integer             :: sol_diter, shell_diter, ini_diter, res_diter
    character(len=llen) :: ini_error         ! input.ini read again with an error: warn (not taken) or stop
    real(R8)            :: sol_dtime
    logical             :: sol_overwrite
    logical             :: timers            ! Per-iteration wall/cycle instrumentation
    character(len=llen) :: ini_format        ! Initial condition format, e.g. 'tecplot ascii'
    character(len=clen) :: ini_fmt(2)        ! Parsed: (reader, mode), set by Assign_Setup
    character(len=llen) :: sol_format        ! e.g. 'tecplot ascii'
    character(len=clen) :: sol_fmt(2)        ! Parsed: (writer, mode), set by Assign_Setup
    character(8)        :: extension  ! '.tec', '.vtm' or '.szplt' -- 4 truncated the last
    character(len=hlen) :: gaspath           ! Gas-phase solution path (restart/coupling)
    character(len=llen) :: atomic_output = 'true' ! How an output replaces the previous file: true, nosync or false
    integer             :: init              ! Initialisation flag
    ! Useful variables
    character(len=hlen) :: Ovarnames
    integer             :: Onvar
    real(R8)            :: IOtime
    ! Residuals file
    integer             :: unitRES
    character(len=llen) :: unitRES_format
    integer             :: output_number = 0   ! Number of the last numbered solution (sol-overwrite = false)
    type(restart_counters_t) :: restart        ! The counters of the solution a restart reads
  end type io_t

  type :: io_probes_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8)            :: dtime
    integer             :: diter
    character(len=clen) :: file
    character(len=hlen) :: varnames
    integer             :: iloc(4)
    real(R8)            :: loc(3)
  end type io_probes_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!! NUMERICAL SCHEME !!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Time Scheme ------------------------------------------
  !! ------------------------------------------------------
  type :: time_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS (global)
    real(R8) :: cfl            ! CFL stability parameter
    real(R8) :: dt_max         ! Ceiling on the time step, after the CFL factor
    real(R8) :: tau_factor     ! Time-step ceiling as a multiple of the particle relaxation time [-]; 0 = off
    integer  :: cfl_rampa_iter ! Iteration at which CFL ramp starts
    logical  :: time_accurate  ! Time-accurate integration flag
    character(len=llen) :: solver_type   ! Time integrator: '1'=Euler, '2'=RK2, '3'=RK3
    character(len=llen) :: drag          ! Drag model (global, same for all families)
    integer  :: dragSelect     ! Drag model as the selector Lib_Drag dispatches on
    character(len=llen) :: heat          ! Heat transfer model (global, same for all families)
    character(len=llen) :: riemann       ! Riemann solver; empty = chosen from the closure
    integer  :: heatSelect     ! Heat model as the selector Lib_Heat dispatches on
    ! The models given one word per material, or one for all of them (Setup_Materials reads the words)
    character(len=llen) :: evaporation   ! Evaporation model
    character(len=llen) :: interface_model ! Vapour-liquid interface: 'VLE' or 'LK'
    character(len=llen) :: blowing       ! Stefan-blowing correction of the Nusselt heat
    integer  :: blowSelect = 0 ! Blowing correction as the Lib_Evaporation selector
    character(len=llen) :: liquid_conduction ! Conduction inside the drop: 'ITC' or 'P2T'
    character(len=llen) :: boiling       ! Surface above the boiling temperature: 'clamp' or 'ZGR'
    character(len=llen) :: combustion    ! Combustion model: 'none', 'direct' or 'Beckstead'
    character(len=llen) :: solidification ! 'on' or 'off'
    ! Per-family (only model type differs across families)
    character(len=llen), allocatable :: model(:)
  end type time_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Implicit Residual Smoothing --------------------------
  !! ------------------------------------------------------
  type :: irs_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8) :: beta    = 0.5_R8   ! Jacobi smoothing coefficient
    ! Useful variables
    logical  :: enabled = .false.
  end type irs_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Space Scheme -----------------------------------------
  !! ------------------------------------------------------
  type :: space_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: space_reconstruction  ! 'MUSCL' or 'first-order'
    character(len=llen) :: flux_limiter          ! 'vanleer', 'minmod', ...
    character(len=llen) :: shock_detector        ! 'Jameson' or 'none'
    ! Useful variables
    logical :: SD = .false.
  end type space_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Multigrid --------------------------------------------
  !! ------------------------------------------------------
  type :: multigrid_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    integer              :: MGL = 1             ! Number of multigrid levels
    integer, allocatable :: iter_threshold(:)   ! Iterations for each level
    ! Useful variables
    integer :: MG_level  = 1      ! Current level being solved
    logical :: change_MG = .false.
  end type multigrid_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! BC ---------------------------------------------------
  !! ------------------------------------------------------
  type :: io_bc_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! Useful variables
    logical, allocatable :: viscous_flag(:,:)
    logical, allocatable :: coupling_flag(:,:)
  end type io_bc_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!! PHYSICS !!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Condensed Phase (ICE-specific) -----------------------
  !! ------------------------------------------------------
  type, public :: condensed_phase_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    character(len=64)   :: name = 'A'   ! Material name, from the phase file
    ! Models of this material, from [ICE-Physics]
    character(len=16)   :: evapWord = 'none', intfWord = 'VLE', liqWord = 'ITC', boilWord = 'clamp'
    integer             :: evapSelect = 0, intfSelect = 0, liqSelect = 0, boilSelect = 0
    integer             :: combSelect = 0      ! COMB_BECKSTEAD, COMB_DIRECT or 0
    logical             :: solid = .false.     ! solidification = on
    ! Constants, from input.ini or the phase file (ICE_Material_Constants). 0 = not given, unless a value stands for
    ! it; Setup_Materials refuses a constant that a model of the material needs and that is not given.
    ! [ICE-Phase]
    real(R8) :: rho_al = 0._R8       ! Density                     [kg/m^3]
    real(R8) :: cs_al  = 0._R8       ! Specific heat               [J/(kg K)]
    real(R8) :: emiss  = 0._R8       ! Surface emissivity          [-]
    real(R8) :: lv_al  = 0._R8       ! Latent heat of vaporisation [J/kg]
    real(R8) :: kLiq   = 0._R8       ! Liquid conductivity         [W/(m K)]
    real(R8) :: muLiq  = 0._R8       ! Liquid viscosity            [Pa s]
    ! [ICE-Evaporation]
    real(R8) :: Mv     = 0._R8       ! Vapour molar mass           [kg/kmol]
    real(R8) :: cpv    = 0._R8       ! Vapour specific heat        [J/(kg K)]; 0 = use the gas cp
    real(R8) :: Tboil  = 0._R8       ! Boiling temperature at boiling-pressure [K]; T-burn of a direct-burning material
    real(R8) :: pBoil  = 101325._R8  ! Pressure at which Tboil is given [Pa]
    real(R8) :: Le     = 0._R8       ! Lewis number                [-]
    real(R8) :: alphaE = 0._R8       ! Evaporation (accommodation) coefficient [-]
    ! [ICE-Combustion]
    real(R8) :: qComb = 0._R8        ! The model's heat of reaction per unit burnt mass [J/kg]: direct's Q, Beckstead's base of beta-part
    real(R8) :: Tburn = 0._R8        ! direct's burning temperature [K]
    real(R8) :: Kburn = 0._R8        ! Burn-rate coefficient in pure oxidiser, X = 1 [m^n-burn/s]
    real(R8) :: nBurn = 0._R8        ! Diameter exponent [-]
    real(R8) :: betaPart = 0._R8     ! Share of the heat of reaction kept by the drop [-]
    real(R8) :: Tign  = 0._R8        ! Ignition temperature [K]
    real(R8) :: dRes  = 0._R8        ! d-stop: diameter of the inert residue, where the burning stops [m]; 0 = the drop burns out
    real(R8) :: dBurn = 0._R8        ! d-burnout: a burning drop this small is removed, handed whole to the gas [m]; 0 = built-in
    real(R8) :: dGen  = 0._R8        ! d-gen: the diameter each generated drop is born with [m]
    ! [ICE-Solidification]
    real(R8) :: Tmelt = 0._R8        ! Melting temperature         [K]
    real(R8) :: hFus  = 0._R8        ! Heat of fusion              [J/kg]
    real(R8) :: cpSol = 0._R8        ! Solid specific heat         [J/(kg K)]
    real(R8) :: Tnuc  = 0._R8        ! Nucleation temperature      [K]; 0 = 0.8 T-melt
    ! The mass a burning material generates, which a coupler declares (set_generation): the family it is born in
    ! (0 = none) and the kg generated per kg burnt
    integer  :: genFam = 0
    real(R8) :: nuGen  = 0._R8       ! [-]
    ! Packed form of the above, built by Setup_Materials and handed to Lib_Evaporation
    real(R8) :: ep(nep) = 0._R8
    ! Table-based properties rho(T) and cs(T) (optional, loaded by Load_Table)
    logical                   :: use_table = .false.
    integer                   :: T_min = 0, T_max = 0
    real(R8), allocatable     :: rho_tab(:)   ! indexed T_min:T_max
    real(R8), allocatable     :: cs_tab(:)    ! indexed T_min:T_max
    real(R8), allocatable     :: h_tab(:)     ! indexed T_min:T_max
    real(R8), allocatable     :: e_tab(:)     ! h_tab - h_off, indexed T_min:T_max
    real(R8), allocatable     :: psat_tab(:)  ! saturation pressure [Pa], indexed T_min:T_max
    logical                   :: use_psat = .false.  ! the evaporation models take psat_tab
    real(R8), allocatable     :: lv_tab(:)    ! latent heat [J/kg], indexed T_min:T_max
    real(R8), allocatable     :: cpv_tab(:)   ! vapour specific heat [J/(kg K)], indexed T_min:T_max
    logical                   :: use_lv = .false., use_cpv = .false.  ! the latent sink and the evaporation models take them
    logical                   :: use_mv = .false.  ! the vapour molar mass came from the Mv column
    real(R8), allocatable     :: emiss_tab(:) ! emissivity [-], indexed T_min:T_max
    logical                   :: use_emiss = .false.  ! the radiative exchange takes emiss_tab
    real(R8), allocatable     :: kl_tab(:)    ! liquid conductivity [W/(m K)], indexed T_min:T_max
    real(R8), allocatable     :: mul_tab(:)   ! liquid viscosity [Pa s], indexed T_min:T_max
    logical                   :: use_kl = .false., use_mul = .false.  ! P2T takes kl_tab, mul_tab
    logical                   :: rho_varies = .false., cs_varies = .false.
    character(len=8)          :: h_datum = 'none'  ! 'relative' (Enthalpy) or 'absolute' (Enthalpy_abs)
    real(R8)                  :: h_off = 0._R8     ! h at 0 K along the first table segment [J/kg]
  end type condensed_phase_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!! MODULE-LEVEL INSTANCES !!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  type(simulation_parameters_t),  public :: obj_sim_param
  type(io_t),                      public :: obj_io
  type(io_probes_t), allocatable,  public :: obj_io_probes(:)
  type(io_bc_t),                   public :: obj_io_bc
  type(time_scheme_t),             public :: obj_time_scheme
  type(irs_t),                     public :: obj_irs
  type(space_scheme_t),            public :: obj_space_scheme
  type(multigrid_t),               public :: obj_multigrid
  type(condensed_phase_t), allocatable, public :: obj_condensed(:)  ! one per material

  !> The value of [ICE-IO] atomic-output when input.ini does not give it: a program that runs ICE sets its own before
  !> ICE's set-up
  character(len=8), public :: ICE_atomic_default = 'true'

end module ICE_Config_Types_m
