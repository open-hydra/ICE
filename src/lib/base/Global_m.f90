module ICE_Global_m
  use ICE_Parameters_m
  implicit none

  character(len=clen) :: ICE_phase_prefix = ''   ! '<phase>-' of the condensed phase's files, '' without a name
  logical :: ICE_gas_by_coupler = .false.   ! a coupler owns the gas phase and the species a burnt mass becomes

  integer :: ndir     ! Number of spatial dimensions (set by setup_metrics)
  integer :: gc=2     ! Ghost cells per face
  integer :: nres=5   ! Number of tracked residuals (rho, u, v, w, T)
  real(R8), parameter :: rho_empty = 1e-6_R8   ! Bulk density below which a cell counts as empty
  real(R8), parameter :: theta_cap = 1._R8     ! Largest dispersion P/rho [m2/s2] of a cell at or below rho_empty (IG, AG)
  real(R8), parameter :: m_burnout = 1.e-20_R8 ! Drop mass [kg] at which a burning drop without residue is removed (IGLOO's mBurnAbs)
  !> Steady runs: a burning cell's step at most this fraction of its mass over its burn
  real(R8), parameter :: burn_dt_factor = 0.5_R8
  integer :: tiles_per_thread = 4   ! Flux tiles per thread (ICE_TILES_PER_THREAD): the dynamic schedule of the tile loops balances unequal planes with them

  ! Condensed-phase topology (set by Assign_Setup after reading input.ini)
  integer                                          :: ngroups
  integer                                          :: nrk
  integer,              dimension(:), allocatable  :: npop
  integer,              dimension(:), allocatable  :: ncond
  integer,              dimension(:), allocatable  :: nbase      ! slots of the closure alone
  logical,              dimension(:), allocatable  :: solid_of   ! family p's material solidifies
  integer, parameter                               :: ncond_max = 14   ! widest family: AG plus two slots

  ! Condensed materials (set by Setup_Materials): family p uses material mat_of(p)
  integer                                          :: nmat = 1
  integer,              dimension(:), allocatable  :: mat_of

end module ICE_Global_m
