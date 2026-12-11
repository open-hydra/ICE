!> Unit test of the step ICE shares with a coupler (ICE_Mod_Step): one block of 4 x 1 x 1 cells of 1 mm, family 1 (MK,
!> 6 slots), the fastest drops at 100 m/s, cfl 0.4, time-accurate.
!>   T1 next_step: cfl dx/100 (to 4 ulp)
!>   T2 next_step in a CFL ramp of 10 iterations: the step of the next iteration, 1/10 and then 4/10 of it, never 0
!>   T3 next_step, twice: the same step, bit for bit; the state and the counters untouched
!>   T4 next_step in a CFL ceiling (dt-max): the ceiling
!>   T5 give_step: next_step's step, or a shorter one, is kept for the next iteration; one that is longer, given before
!>      next_step, zero, negative, infinite or NaN is refused and keeps nothing; so is any step of a steady run
!>   T6 gas_relaxation_step: two families in a cell, the gas at another speed and temperature (drag and heat = Stokes,
!>      one family radiates), against the closed form of each rate: the slip's, 1/tau of the faster family plus the sum
!>      of rho_p/(rho_g tau); the temperatures', h n/(rho_p c_p) of the faster plus the sum of h n/(rho_g c_v), with
!>      h = 2 pi d k + 4 pi d^2 eps sigma T^3. Drag alone, heat alone, both (the smaller step); proportional to
!>      tau_factor; huge with tau_factor = 0, without drag and heat, and where a cell holds no drops
!>   T7 gas_relaxation_step on a mesh with cut-overlap boundaries: a group (holder and member) and a retired cell,
!>      each of the two with a step at least 100 times shorter than the holder's, by the size of its drops (the
!>      retired cell's stale state) or by its gas (the member's, 1e-3 of the holder's): the holder's step, as
!>      compute_source takes the holder's exchange for the group and none for a retired cell; the same cells without
!>      the cut: the shortest step of the three
!> Prints every assertion and exits non-zero if any failed.
program test_step
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use ICE_Global_m,         only: ngroups, ncond, nbase, ndir, mat_of, solid_of
  use ICE_Advanced_Types_m, only: ICE_domain_type
  use ICE_Config_Types_m,   only: obj_time_scheme, obj_sim_param, obj_condensed
  use ICE_Mod_Step
  use ICE_Mod_Sources,      only: gas_relaxation_step
  use ICE_Lib_Drag,         only: assign_drag
  use ICE_Lib_Heat,         only: assign_heat
  implicit none
  type(ICE_domain_type) :: grid
  real(R8), parameter   :: dx = 1.e-3_R8, cfl = 0.4_R8, umax = 100._R8
  character(len=:), allocatable :: why
  real(R8) :: full, dt, dt2, bad(4), p0(6,4,1,1)
  integer  :: nfail = 0, i

  ngroups = 1
  ndir    = 1
  allocate(ncond(1), nbase(1), mat_of(1), solid_of(1), obj_condensed(1))
  ncond = 6; nbase = 6; mat_of = 1; solid_of = .false.
  allocate(obj_time_scheme%model(1))
  obj_time_scheme%model(1)       = 'MK'
  obj_time_scheme%time_accurate  = .true.
  obj_time_scheme%cfl            = cfl
  obj_time_scheme%cfl_rampa_iter = 0
  obj_time_scheme%dt_max         = 1._R8
  obj_time_scheme%tau_factor     = 1._R8
  grid%nb = 1
  allocate(grid%blk(1))
  grid%blk(1)%dim = [4, 1, 1]
  allocate(grid%blk(1)%M(4,1,1))
  allocate(grid%blk(1)%cond_phase(1))
  allocate(grid%blk(1)%cond_phase(1)%prim(6,4,1,1), grid%blk(1)%cond_phase(1)%dt(4,1,1))
  do i = 1, 4
    grid%blk(1)%M(i,1,1)%c      = 0._R8
    grid%blk(1)%M(i,1,1)%c(1,1) = 1._R8/dx
    grid%blk(1)%cond_phase(1)%prim(:,i,1,1) = [0.1_R8, 25._R8*i, 0._R8, 0._R8, 500._R8, 1.e12_R8]
  enddo
  grid%blk(1)%cond_phase(1)%dt = 0._R8
  p0   = grid%blk(1)%cond_phase(1)%prim
  full = cfl*dx/umax

  ! T1
  grid%iter = 20
  obj_sim_param%iter_from_call = 20
  dt = next_step(grid)
  call check(abs(dt - full) <= 4._R8*epsilon(1._R8)*full, 'T1 next_step: the step of the fastest drops')

  ! T2
  obj_time_scheme%cfl_rampa_iter = 10
  grid%iter = 0
  dt = next_step(grid)
  grid%iter = 3
  dt2 = next_step(grid)
  call check(abs(dt - full/10) <= 4._R8*epsilon(1._R8)*full .and. abs(dt2 - 4*full/10) <= 4._R8*epsilon(1._R8)*full, &
             'T2 next_step: the CFL ramp of the next iteration')

  ! T3
  dt = next_step(grid)
  call check(dt == dt2 .and. grid%iter == 3 .and. obj_sim_param%iter_from_call == 20 .and. &
             grid%time == 0._R8 .and. all(grid%blk(1)%cond_phase(1)%prim == p0), &
             'T3 next_step: again the same step, the state and the counters untouched')

  ! T4
  obj_time_scheme%cfl_rampa_iter = 0
  obj_time_scheme%dt_max = 1.e-9_R8
  call check(next_step(grid) == 1.e-9_R8, 'T4 next_step: dt-max')

  ! T5
  grid%dt_limit = 0._R8
  call give_step(grid, 1.e-10_R8, why)
  call check(index(why, 'has not given') > 0 .and. grid%dt_given == 0._R8, &
             'T5 give_step: a step before next_step is refused')
  dt = next_step(grid)
  call give_step(grid, 2._R8*dt, why)
  call check(index(why, 'longer than ICE') > 0 .and. grid%dt_given == 0._R8, &
             'T5 give_step: a step longer than next_step''s is refused')
  call give_step(grid, dt, why)
  call check(len(why) == 0 .and. grid%dt_given == dt, 'T5 give_step: next_step''s step is kept')
  call give_step(grid, dt/2, why)
  call check(len(why) == 0 .and. grid%dt_given == dt/2, 'T5 give_step: a shorter step is kept')
  grid%dt_given = 0._R8
  bad = [0._R8, -1.e-7_R8, ieee_value(1._R8, ieee_positive_inf), ieee_value(1._R8, ieee_quiet_nan)]
  do i = 1, 4
    call give_step(grid, bad(i), why)
    call check(index(why, 'not a positive finite number') > 0 .and. grid%dt_given == 0._R8, &
               'T5 give_step: a step that is not a positive finite number is refused')
  enddo
  obj_time_scheme%time_accurate = .false.
  call give_step(grid, dt/2, why)
  call check(index(why, 'steady run') > 0 .and. grid%dt_given == 0._R8, 'T5 give_step: a steady run refuses it')

  call relaxation()
  call cut_cells()

  if (nfail > 0) error stop 1
  write(*,'(A)') ' test_step: all passed'

contains

  !> T6: the cell holds 0.5 kg/m^3 of 10 um drops and 2 kg/m^3 of 40 um drops, in 1 kg/m^3 of gas.
  subroutine relaxation()
    real(R8), parameter :: PI = acos(-1._R8), SB = 5.670374419e-8_R8
    real(R8), parameter :: RHO = 1000._R8, CP(2) = [4000._R8, 1200._R8], EPS(2) = [0._R8, 0.8_R8]
    real(R8), parameter :: D(2) = [1.e-5_R8, 4.e-5_R8], RP(2) = [0.5_R8, 2._R8], TP(2) = [350._R8, 900._R8]
    real(R8), parameter :: RG = 1._R8, TG = 1500._R8, RGAS = 300._R8, GAM = 1.4_R8, MU = 5.e-5_R8, K = 0.08_R8
    type(ICE_domain_type) :: g
    real(R8) :: n(2), tau(2), h(2), dtV, dtT, dt
    integer  :: f

    deallocate(ncond, nbase, mat_of, solid_of, obj_condensed)
    ngroups = 2
    allocate(ncond(2), nbase(2), mat_of(2), solid_of(2), obj_condensed(2))
    ncond = 6; nbase = 6; mat_of = [1, 2]; solid_of = .false.
    g%nb = 1
    allocate(g%blk(1))
    g%blk(1)%dim = [2, 1, 1]
    allocate(g%blk(1)%gas_phase, g%blk(1)%cond_phase(2))
    allocate(g%blk(1)%gas_phase%prim(5,2,1,1), g%blk(1)%gas_phase%R(2,1,1), g%blk(1)%gas_phase%gam(2,1,1), &
             g%blk(1)%gas_phase%mu(2,1,1), g%blk(1)%gas_phase%k(2,1,1))
    g%blk(1)%gas_phase%prim(:,1,1,1) = [RG, 10._R8, 0._R8, 0._R8, TG]
    g%blk(1)%gas_phase%prim(:,2,1,1) = [RG, 10._R8, 0._R8, 0._R8, TG]
    g%blk(1)%gas_phase%R = RGAS; g%blk(1)%gas_phase%gam = GAM
    g%blk(1)%gas_phase%mu = MU;  g%blk(1)%gas_phase%k = K
    allocate(g%blk(1)%gas_phase%x(2,2,1,1))
    g%blk(1)%gas_phase%x = 0._R8                                          ! no vapour of either material
    do f = 1, 2
      obj_condensed(f)%rho_al = RHO
      obj_condensed(f)%cs_al  = CP(f)
      obj_condensed(f)%emiss  = EPS(f)
      n(f) = RP(f)/(RHO*PI/6._R8*D(f)**3)
      allocate(g%blk(1)%cond_phase(f)%prim(6,2,1,1))
      g%blk(1)%cond_phase(f)%prim(:,1,1,1) = [RP(f), 2._R8, 0._R8, 0._R8, TP(f), n(f)]
      g%blk(1)%cond_phase(f)%prim(:,2,1,1) = 0._R8                       ! no drops
    enddo

    tau = RHO*D**2/(18._R8*MU)
    h   = 2._R8*PI*D*K + 4._R8*PI*D**2*EPS*SB*TG**3
    dtV = 1._R8/(maxval(1._R8/tau) + sum(RP/(RG*tau)))
    dtT = 1._R8/(maxval(h*n/(RP*CP)) + sum(h*n/(RG*RGAS/(GAM - 1._R8))))

    call assign_drag('Stokes', obj_time_scheme%dragSelect)
    call assign_heat('NoHeat', obj_time_scheme%heatSelect)
    obj_condensed(2)%emiss = 0._R8
    dt = gas_relaxation_step(g, 1._R8)
    call check(near(dt, dtV), 'T6 the slip of two families')
    call check(near(gas_relaxation_step(g, 2._R8), 2._R8*dtV), 'T6 proportional to tau_factor')
    call check(gas_relaxation_step(g, 0._R8) == huge(dt), 'T6 no limit with tau_factor = 0')

    call assign_drag('NoDrag', obj_time_scheme%dragSelect)
    call check(gas_relaxation_step(g, 1._R8) == huge(dt), 'T6 no limit without drag and heat')

    call assign_heat('Stokes', obj_time_scheme%heatSelect)
    obj_condensed(2)%emiss = EPS(2)
    call check(near(gas_relaxation_step(g, 1._R8), dtT), 'T6 the temperatures of two families, one radiating')

    call assign_drag('Stokes', obj_time_scheme%dragSelect)
    call check(near(gas_relaxation_step(g, 1._R8), min(dtV, dtT)) .and. abs(dtV/dtT - 1._R8) > 0.1_R8, &
               'T6 drag and heat: the smaller step')

    g%blk(1)%cond_phase(1)%prim(:,1,1,1) = 0._R8
    g%blk(1)%cond_phase(2)%prim(:,1,1,1) = 0._R8
    call check(gas_relaxation_step(g, 1._R8) == huge(dt), 'T6 no limit without drops')
  end subroutine relaxation


  !> T7: cell 1 holds the group of cells 1 and 2 (1 kg/m^3 of 10 um drops in 1 kg/m^3 of gas); cell 2, its member,
  !> holds the same drops in 1e-3 kg/m^3 of gas; cell 3, retired, 1 kg/m^3 of 0.5 um drops. Drag Stokes, no heat.
  subroutine cut_cells()
    real(R8), parameter :: PI = acos(-1._R8), RHO = 1000._R8, D = 1.e-5_R8, RP = 1._R8, RG = 1._R8, MU = 5.e-5_R8
    type(ICE_domain_type) :: g
    real(R8) :: tau, dtV, dt2, dt3, dt, gas(3), dia(3)
    integer  :: i
    character(len=160) :: msg

    ! one family, on T6's arrays of two (a second reallocation of them stops ifx 2023.1 -O2 with an internal error)
    ngroups = 1
    ncond = 6; nbase = 6; mat_of = 1; solid_of = .false.
    obj_condensed(1)%rho_al = RHO
    obj_condensed(1)%cs_al  = 1000._R8
    obj_condensed(1)%emiss  = 0._R8
    call assign_drag('Stokes', obj_time_scheme%dragSelect)
    call assign_heat('NoHeat', obj_time_scheme%heatSelect)
    g%nb = 1
    allocate(g%blk(1))
    g%blk(1)%dim = [3, 1, 1]
    allocate(g%blk(1)%gas_phase, g%blk(1)%cond_phase(1))
    allocate(g%blk(1)%gas_phase%prim(5,3,1,1), g%blk(1)%gas_phase%R(3,1,1), g%blk(1)%gas_phase%gam(3,1,1), &
             g%blk(1)%gas_phase%mu(3,1,1), g%blk(1)%gas_phase%k(3,1,1), g%blk(1)%gas_phase%x(1,3,1,1))
    allocate(g%blk(1)%cond_phase(1)%prim(6,3,1,1))
    gas = [RG, 1.e-3_R8*RG, RG]
    dia = [D, D, 0.05_R8*D]
    do i = 1, 3
      g%blk(1)%gas_phase%prim(:,i,1,1) = [gas(i), 10._R8, 0._R8, 0._R8, 300._R8]
      g%blk(1)%cond_phase(1)%prim(:,i,1,1) = [RP, 2._R8, 0._R8, 0._R8, 300._R8, RP/(RHO*PI/6._R8*dia(i)**3)]
    enddo
    g%blk(1)%gas_phase%R = 300._R8 ; g%blk(1)%gas_phase%gam = 1.4_R8
    g%blk(1)%gas_phase%mu = MU     ; g%blk(1)%gas_phase%k = 0.03_R8
    g%blk(1)%gas_phase%x = 0._R8
    tau = RHO*D**2/(18._R8*MU)
    dtV = 1._R8/(1._R8/tau + RP/(RG*tau))
    dt2 = 1._R8/(1._R8/tau + RP/(1.e-3_R8*RG*tau))
    dt3 = 1._R8/(400._R8/tau + 400._R8*RP/(RG*tau))
    dt = gas_relaxation_step(g, 1._R8)
    write(msg, '(A,ES9.2,A)') 'T7 without the cut: the shortest step of the three (', dt/dtV, ' of the holder''s)'
    call check(near(dt, min(dt2, dt3)) .and. dt2 < 0.01_R8*dtV .and. dt3 < 0.01_R8*dtV, trim(msg))
    allocate(g%blk(1)%cut_cls(3,1,1), g%blk(1)%cut_hold(3,3,1,1), g%blk(1)%cut_mate(3,3,1,1))
    g%blk(1)%cut_cls = reshape([1, 1, 2], [3, 1, 1])
    g%blk(1)%cut_hold(:,1,1,1) = [1, 1, 1] ; g%blk(1)%cut_mate(:,1,1,1) = [2, 1, 1]
    g%blk(1)%cut_hold(:,2,1,1) = [1, 1, 1] ; g%blk(1)%cut_mate(:,2,1,1) = [1, 1, 1]
    g%blk(1)%cut_hold(:,3,1,1) = 0         ; g%blk(1)%cut_mate(:,3,1,1) = 0
    dt = gas_relaxation_step(g, 1._R8)
    write(msg, '(A,ES9.2,A)') 'T7 a group and a retired cell: the holder''s step (', dt/dtV, ' of it)'
    call check(near(dt, dtV), trim(msg))
    g%blk(1)%cond_phase(1)%prim(:,2,1,1) = 0._R8
    dt = gas_relaxation_step(g, 1._R8)
    write(msg, '(A,ES9.2,A)') 'T7 a retired cell faster than the active ones: left out (', dt/dtV, ' of the holder''s)'
    call check(near(dt, dtV), trim(msg))
    g%blk(1)%cond_phase(1)%prim(:,2,1,1) = g%blk(1)%cond_phase(1)%prim(:,1,1,1)
    g%blk(1)%cond_phase(1)%prim(:,3,1,1) = 0._R8
    dt = gas_relaxation_step(g, 1._R8)
    write(msg, '(A,ES9.2,A)') 'T7 a member in a lighter gas than its holder: left out (', dt/dtV, ' of the holder''s)'
    call check(near(dt, dtV), trim(msg))
  end subroutine cut_cells


  logical function near(a, b)
    real(R8), intent(in) :: a, b
    near = abs(a - b) <= 1.e-6_R8*abs(b)
  end function near


  subroutine check(ok, what)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) then
      write(*,'(A)') '   OK   '//what
    else
      write(*,'(A)') '   FAIL '//what
      nfail = nfail + 1
    endif
  end subroutine check

end program test_step
