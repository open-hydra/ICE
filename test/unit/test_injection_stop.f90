!> Unit test of the stop of a 413 face whose march is not finite (ICE_Lib_Ghost's speed_ratio): one block of 1 x 1 x 1
!> cells, one MK family, a 413 record (stored as a 403 with delta 2.3e-2 m and a NaN in the slot of kV) on face 1, a gas
!> entering at 12 m/s, finite in every variable but its viscosity, which is NaN. The march returns -1 and the fill must
!> stop the run with the message naming the face and the family (the test passes on that message, which CTest matches;
!> the program prints a line after the fill, which must not appear). Without the stop the face would inject the clean
!> state of a ratio 1.
program test_injection_stop
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use ICE_Global_m,         only: ngroups, ncond, nbase, mat_of, solid_of
  use ICE_Advanced_Types_m, only: ICE_domain_type
  use ICE_Config_Types_m,   only: obj_time_scheme, obj_condensed
  use ICE_Lib_Drag,         only: assign_drag
  use ICE_Lib_Ghost,        only: compute_ghost
  implicit none
  type(ICE_domain_type) :: grid

  ngroups = 1
  allocate(ncond(1), nbase(1), mat_of(1), solid_of(1))
  ncond = 6 ; nbase = 6 ; mat_of = 1 ; solid_of = .false.
  allocate(obj_time_scheme%model(1))
  obj_time_scheme%model(1) = 'MK'
  call assign_drag('Clift-Gauvin', obj_time_scheme%dragSelect)
  allocate(obj_condensed(1))
  obj_condensed(1)%use_table = .false.
  obj_condensed(1)%rho_al    = 2700._R8

  grid%nb = 1
  allocate(grid%blk(1))
  grid%blk(1)%dim = [1, 1, 1]
  allocate(grid%blk(1)%dir(1)%f(0:1,1:1,1:1))
  grid%blk(1)%dir(1)%f(:,1,1)%A = 1._R8
  grid%blk(1)%dir(1)%f(0,1,1)%N = [1._R8, 0._R8, 0._R8]
  grid%blk(1)%dir(1)%f(1,1,1)%N = [1._R8, 0._R8, 0._R8]
  allocate(grid%blk(1)%cond_phase(1))
  allocate(grid%blk(1)%cond_phase(1)%prim(6,-1:3,-1:3,-1:3), grid%blk(1)%cond_phase(1)%inj(-1:3,-1:3,-1:3))
  grid%blk(1)%cond_phase(1)%prim = 0._R8
  grid%blk(1)%cond_phase(1)%prim(:,1,1,1) = [1.e-6_R8, 0._R8, 0._R8, 0._R8, 3000._R8, 1._R8]
  allocate(grid%blk(1)%gas_phase)
  allocate(grid%blk(1)%gas_phase%prim(5,1,1,1), grid%blk(1)%gas_phase%R(1,1,1), grid%blk(1)%gas_phase%gam(1,1,1), &
           grid%blk(1)%gas_phase%mu(1,1,1))
  grid%blk(1)%gas_phase%prim(:,1,1,1) = [4._R8, 12._R8, 0._R8, 0._R8, 3300._R8]
  grid%blk(1)%gas_phase%R   = 300._R8
  grid%blk(1)%gas_phase%gam = 1.2_R8
  grid%blk(1)%gas_phase%mu  = ieee_value(1._R8, ieee_quiet_nan)
  allocate(grid%bc(1))
  grid%n_local_bc   = 1
  grid%local_bc_grp = [1]
  grid%grp_first    = [1, 2]
  grid%bc(1)%b = 1 ; grid%bc(1)%i = 1 ; grid%bc(1)%j = 1 ; grid%bc(1)%k = 1 ; grid%bc(1)%f = 1 ; grid%bc(1)%p = 1
  grid%bc(1)%type        = 403
  grid%bc(1)%massflux    = 2._R8
  grid%bc(1)%velocity    = ieee_value(1._R8, ieee_quiet_nan)
  grid%bc(1)%delta       = 2.3e-2_R8
  grid%bc(1)%temperature = 3000._R8
  grid%bc(1)%radius      = 50.e-6_R8
  grid%bc(1)%normal_dir  = .true.
  grid%bc(1)%alpha       = 0._R8
  grid%bc(1)%beta        = 0._R8
  grid%bc(1)%gfixed      = 0._R8

  call compute_ghost(grid, 1)

  write(*,'(A,6ES12.4)') 'test_injection_stop: FAIL, the fill returned with the injected state ', &
    grid%blk(1)%cond_phase(1)%prim(:,0,1,1)

end program test_injection_stop
