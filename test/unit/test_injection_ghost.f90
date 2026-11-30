!> Unit test of the injected state of an inlet with an acceleration length (ICE_Lib_Ghost's compute_ghost, speed_ratio):
!> one block of 1 x 1 x 1 cells, one MK family at rest, the inlet on face 1 (inward normal +x), a gas of 4 kg/m^3 at
!> 3300 K moving into the domain, drag = Clift-Gauvin, 100 um drops of 2700 kg/m^3. A 411 / 413 record is set as
!> Setup_BC stores it: type 401 / 403, delta > 0, a NaN in the slot of kV.
!>   I1 401 with kV = 1 against 411 (delta 2.3e-2 m): the 411 normal speed is injection_ratio(...) times the gas normal
!>      speed, bit for bit, below it; the mass flux rho u.n the same to 1e-13
!>   I2 the same with G > 0: both carry k (rho_g u_g.n + G), to 1e-13
!>   I3 the same along explicit angles (alpha 0.3 rad): the mass flux the same to 1e-13
!>   I4 403 with kV = 0.9 against 413: the mass flux gp for both, to 1e-13; the 413 speed the ratio times |u_g|
!>   I5 411 with the gas leaving through the face: the state of a 401 with kV = 1, bit for bit, no NaN
!> Prints every assertion and exits non-zero if any failed.
program test_injection_ghost
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use ICE_Global_m,         only: ngroups, ncond, nbase, mat_of, solid_of
  use ICE_Advanced_Types_m, only: ICE_domain_type
  use ICE_Config_Types_m,   only: obj_time_scheme, obj_condensed
  use ICE_Lib_Drag,         only: assign_drag
  use ICE_Lib_Injection,    only: injection_ratio
  use ICE_Lib_Ghost,        only: compute_ghost
  implicit none
  type(ICE_domain_type) :: grid
  integer  :: nfail = 0
  real(R8), parameter :: RG = 4._R8, TG = 3300._R8, RGAS = 300._R8, GG = 1.2_R8, MUG = 9.e-5_R8, RHOD = 2700._R8
  real(R8), parameter :: UG = 12._R8, RP = 50.e-6_R8, DELTA = 2.3e-2_R8, K1 = 0.1_R8
  real(R8) :: q0(6), q1(6), f0, f1, K, nan, n(3)

  nan = ieee_value(1._R8, ieee_quiet_nan)
  ngroups = 1
  allocate(ncond(1), nbase(1), mat_of(1), solid_of(1))
  ncond = 6 ; nbase = 6 ; mat_of = 1 ; solid_of = .false.
  allocate(obj_time_scheme%model(1))
  obj_time_scheme%model(1) = 'MK'
  call assign_drag('Clift-Gauvin', obj_time_scheme%dragSelect)
  allocate(obj_condensed(1))
  obj_condensed(1)%use_table = .false.
  obj_condensed(1)%rho_al    = RHOD

  grid%nb = 1
  allocate(grid%blk(1))
  grid%blk(1)%dim = [1, 1, 1]
  allocate(grid%blk(1)%dir(1)%f(0:1,1:1,1:1))
  grid%blk(1)%dir(1)%f(:,1,1)%A = 1._R8
  grid%blk(1)%dir(1)%f(0,1,1)%N = [1._R8, 0._R8, 0._R8]
  grid%blk(1)%dir(1)%f(1,1,1)%N = [1._R8, 0._R8, 0._R8]
  allocate(grid%blk(1)%cond_phase(1))
  allocate(grid%blk(1)%cond_phase(1)%prim(6,-1:3,-1:3,-1:3), grid%blk(1)%cond_phase(1)%inj(-1:3,-1:3,-1:3))
  allocate(grid%blk(1)%gas_phase)
  allocate(grid%blk(1)%gas_phase%prim(5,1,1,1), grid%blk(1)%gas_phase%R(1,1,1), grid%blk(1)%gas_phase%gam(1,1,1), &
           grid%blk(1)%gas_phase%mu(1,1,1))
  grid%blk(1)%gas_phase%R   = RGAS
  grid%blk(1)%gas_phase%gam = GG
  grid%blk(1)%gas_phase%mu  = MUG
  allocate(grid%bc(1))
  grid%n_local_bc = 1
  grid%local_bc_grp = [1]
  grid%grp_first    = [1, 2]
  n = [1._R8, 0._R8, 0._R8]

  ! I1: 401 kV = 1 against 411
  call gas([UG, 0._R8, 0._R8])
  q0 = inject(401, 1._R8, 0._R8, 0._R8, .true.)
  q1 = inject(401, nan, DELTA, 0._R8, .true.)
  K  = injection_ratio(UG, DELTA, RP, RHOD, RG, MUG, (GG*RGAS*TG)**0.5_R8, GG, 1._R8, obj_time_scheme%dragSelect)
  write(*,'(A,F12.9,A,2ES24.16)') '  I1 ratio ', K, ', mass flux 401 / 411: ', q0(1)*q0(2), q1(1)*q1(2)
  call check(q1(2) == K*UG .and. K < 1._R8 .and. K > 0._R8, 'I1 411: the normal speed is the ratio times the gas''s, bit for bit')
  call check(abs(q1(1)*q1(2) - q0(1)*q0(2)) <= 1.e-13_R8*q0(1)*q0(2) .and. q1(1) > q0(1), &
             'I1 411: the mass flux of the 401 with kV = 1, to 1e-13')
  call check(q0(1)*q0(2) == q0(1)*UG .and. abs(q0(1) - K1*RG) <= 1.e-15_R8, 'I1 401 kV = 1: density k rho_g')

  ! I2: G > 0
  q0 = inject(401, 1._R8, 0._R8, 7._R8, .true.)
  q1 = inject(401, nan, DELTA, 7._R8, .true.)
  f0 = q0(1)*q0(2) ; f1 = q1(1)*q1(2)
  call check(abs(f1 - f0) <= 1.e-13_R8*f0 .and. abs(f0 - K1*(RG*UG + 7._R8)) <= 1.e-13_R8*f0, &
             'I2 G > 0: both carry k (rho_g u_g.n + G), to 1e-13')

  ! I3: explicit angles
  q0 = inject(401, 1._R8, 0._R8, 0._R8, .false.)
  q1 = inject(401, nan, DELTA, 0._R8, .false.)
  f0 = q0(1)*dot_product(q0(2:4), n) ; f1 = q1(1)*dot_product(q1(2:4), n)
  call check(abs(f1 - f0) <= 1.e-13_R8*f0 .and. f0 > 0._R8, 'I3 angles: the mass flux the same, to 1e-13')

  ! I4: 403 against 413, the gas at an angle to the face
  call gas([UG, 5._R8, 0._R8])
  q0 = inject(403, 0.9_R8, 0._R8, 0._R8, .true.)
  q1 = inject(403, nan, DELTA, 0._R8, .true.)
  K  = injection_ratio(norm2([UG, 5._R8, 0._R8]), DELTA, RP, RHOD, RG, MUG, (GG*RGAS*TG)**0.5_R8, GG, 3000._R8/TG, &
                       obj_time_scheme%dragSelect)
  call check(abs(q0(1)*q0(2) - 2._R8) <= 1.e-13_R8*2._R8 .and. abs(q1(1)*q1(2) - 2._R8) <= 1.e-13_R8*2._R8, &
             'I4 403 and 413: the mass flux gp, to 1e-13')
  call check(q1(2) == K*norm2([UG, 5._R8, 0._R8]), 'I4 413: the speed is the ratio times the gas speed, bit for bit')

  ! I5: the gas leaving through the inlet face
  call gas([-UG, 0._R8, 0._R8])
  q0 = inject(401, 1._R8, 0._R8, 0._R8, .true.)
  q1 = inject(401, nan, DELTA, 0._R8, .true.)
  call check(all(q1 == q0) .and. all(ieee_is_finite(q1)), 'I5 411, gas leaving: the state of a 401 with kV = 1, bit for bit')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_injection_ghost: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_injection_ghost: PASS'

contains

  !> The gas of the cell: 4 kg/m^3, velocity u, 3300 K
  subroutine gas(u)
    real(R8), intent(in) :: u(3)
    grid%blk(1)%gas_phase%prim(:,1,1,1) = [RG, u(1), u(2), u(3), TG]
  end subroutine gas

  !> The first ghost of face 1 for an inlet record of the given code (401: k = 0.1, kT = 1, G g; 403: gp = 2 kg/(s m^2),
  !> Tp = 3000 K), slot of kV kv, delta dl, along the normal or at alpha = 0.3 rad
  function inject(code, kv, dl, g, along_normal) result(q)
    integer,  intent(in) :: code
    real(R8), intent(in) :: kv, dl, g
    logical,  intent(in) :: along_normal
    real(R8) :: q(6)
    grid%blk(1)%cond_phase(1)%prim = 0._R8
    grid%blk(1)%cond_phase(1)%prim(:,1,1,1) = [1.e-6_R8, 0._R8, 0._R8, 0._R8, 3000._R8, 1._R8]
    grid%blk(1)%cond_phase(1)%inj = .false.
    grid%bc(1)%b = 1 ; grid%bc(1)%i = 1 ; grid%bc(1)%j = 1 ; grid%bc(1)%k = 1 ; grid%bc(1)%f = 1 ; grid%bc(1)%p = 1
    grid%bc(1)%type        = code
    grid%bc(1)%velocity    = kv
    grid%bc(1)%delta       = dl
    grid%bc(1)%gfixed      = g
    grid%bc(1)%radius      = RP
    grid%bc(1)%normal_dir  = along_normal
    grid%bc(1)%alpha       = 0.3_R8
    grid%bc(1)%beta        = 0._R8
    if (code == 401) then
      grid%bc(1)%massflux    = K1
      grid%bc(1)%temperature = 1._R8
    else
      grid%bc(1)%massflux    = 2._R8
      grid%bc(1)%temperature = 3000._R8
    endif
    call compute_ghost(grid, 1)
    q = grid%blk(1)%cond_phase(1)%prim(:,0,1,1)
    if (.not. grid%blk(1)%cond_phase(1)%inj(0,1,1)) q = -1._R8
  end function inject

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

end program test_injection_ghost
