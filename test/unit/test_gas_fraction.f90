!> Unit test of what a material finds in the gas around its drops (set_gas_fraction's x) in the cell source
!> (ICE_Mod_Sources' compute_source_). One MK cell, drops of 50 um at rest in a gas at rest at one atmosphere (Re 0,
!> Sh 2), drag and heat-transfer Stokes, emissivity 0.
!> Evaporation: water (Mv 18.015, Lv 2.4e6 J/kg, boiling at 373.15 K, Le 1, CEM) at 320 K in air (Ma 28.96) at 350 K
!> that holds the vapour mass fraction Y; the gas constant is the mixture's, R = Ru (Y/Mv + (1 - Y)/Ma).
!>   GF1 Y = 0.05: the CEM rate typed here, n pi d rho D Sh ln(1 + B_M), B_M = (Ys - Y)/(1 - Ys), with Ys from
!>       Xs = psat/p on the molar mass of the gas without its vapour, which is Ma again; to 1e-13
!>   GF2 Y at the saturation of the surface (Ys measured against the dry air): no evaporation one part in 1e12 above
!>       it, evaporation 1e-6 below
!>   GF3 Y = 1, a gas of vapour alone: no evaporation
!> Beckstead: aluminium (rho 2700, K-burn 1e-6 m^1.8/s, n 1.8, T-ign 2000 K, beta-part 0.3, q-comb 3.1e7 J/kg) at
!> 2500 K in a gas whose effective oxidiser mole fraction is x.
!>   GF4 x = 1: n rho pi K/(2 n) d^(3-n), typed here, to 1e-13
!>   GF5 x = 0.3: what the burning adds to every slot of the inert source, and the heat to the gas, 0.3 of GF4's
!>   GF6 x = 0: the source of the material that does not burn, bit for bit, and no heat to the gas
!> Prints every assertion and exits non-zero if any failed.
program test_gas_fraction
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  real(R8), parameter :: PI = acos(-1._R8), RU = 8314.46_R8, PATM = 101325._R8
  real(R8), parameter :: MV = 18.015_R8, MA = 28.96_R8, LV = 2.4e6_R8, TB = 373.15_R8, CP_L = 4180._R8
  real(R8), parameter :: TG = 350._R8, TP = 320._R8, D = 50.e-6_R8, RHO_P = 1.e-3_R8, RHO_L = 1000._R8
  real(R8), parameter :: GAM = 1.4_R8, MUG = 2.e-5_R8, KG = 0.03_R8
  logical :: ok

  ok = .true.
  call setup_model()
  call evaporation_legs(ok)
  call beckstead_legs(ok)
  if (.not. ok) then
    write(*,'(A)') 'test_gas_fraction: FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_gas_fraction: PASS'

contains

  subroutine check(cond, what, ok)
    logical,          intent(in)    :: cond
    character(len=*), intent(in)    :: what
    logical,          intent(inout) :: ok
    if (cond) then
      write(*,'(A)') '   OK   '//what
    else
      write(*,'(A)') '   FAIL '//what
      ok = .false.
    endif
  end subroutine check


  !> Family 1 is MK, drag and heat-transfer Stokes, no blowing correction.
  subroutine setup_model()
    use ICE_Config_Types_m, only: obj_time_scheme
    use ICE_Global_m,       only: solid_of
    use ICE_Lib_Model,      only: assign_all
    use ICE_Lib_Drag,       only: assign_drag
    use ICE_Lib_Heat,       only: assign_heat
    allocate(obj_time_scheme%model(1))
    obj_time_scheme%model(1) = 'MK'
    allocate(solid_of(1))
    solid_of = .false.
    call assign_all(1)
    call assign_drag('Stokes', obj_time_scheme%dragSelect)
    call assign_heat('Stokes', obj_time_scheme%heatSelect)
    obj_time_scheme%blowSelect = 0
  end subroutine setup_model


  !> The MK state of drops of diameter D at temperature T and material density rho, at rest.
  pure function drops(T, rho) result(c)
    real(R8), intent(in) :: T, rho
    real(R8) :: c(6)
    c = [RHO_P, 0._R8, 0._R8, 0._R8, T, RHO_P/(rho*PI/6._R8*D**3)]
  end function drops


  !> The gas at rest at TG and one atmosphere holding the vapour mass fraction y, and its gas constant.
  subroutine humid_gas(y, gas, R)
    real(R8), intent(in)  :: y
    real(R8), intent(out) :: gas(5), R
    R   = RU*(y/MV + (1._R8 - y)/MA)
    gas = [PATM/(R*TG), 0._R8, 0._R8, 0._R8, TG]
  end subroutine humid_gas


  !> The mass fraction of the vapour at the surface at TP, against the dry air.
  pure function ys_surface() result(ys)
    real(R8) :: ys, xs
    xs = PATM*exp(-(LV*MV/RU)*(1._R8/TP - 1._R8/TB))/PATM
    ys = xs*MV/(xs*MV + (1._R8 - xs)*MA)
  end function ys_surface


  !> The mass slot of the water drops in the gas of vapour mass fraction y.
  function water_rate(y) result(s1)
    use ICE_Config_Types_m,  only: condensed_phase_t
    use ICE_Mod_Sources,     only: compute_source_
    use ICE_Lib_Evaporation, only: assign_evaporation, iMv, iLv, icpv, iLe, iLvMvOverRu, iinvTboil, ialphaE
    real(R8), intent(in) :: y
    type(condensed_phase_t) :: mat
    real(R8) :: s1, gas(5), R, s(6), tau, heat
    call assign_evaporation('CEM', mat%evapSelect)
    mat%intfSelect = 0
    mat%rho_al = RHO_L; mat%cs_al = CP_L; mat%emiss = 0._R8; mat%lv_al = LV; mat%Mv = MV; mat%Tboil = TB
    mat%Le = 1._R8; mat%alphaE = 1._R8
    mat%ep = 0._R8
    mat%ep(iMv) = MV; mat%ep(iLv) = LV; mat%ep(icpv) = 0._R8; mat%ep(iLe) = 1._R8
    mat%ep(iLvMvOverRu) = LV*MV/RU; mat%ep(iinvTboil) = 1._R8/TB; mat%ep(ialphaE) = 1._R8
    call humid_gas(y, gas, R)
    tau = 0._R8; s = 0._R8
    call compute_source_(drops(TP, RHO_L), tau, gas, R, GAM, KG, MUG, y, s, mat, 6, heat)
    s1 = s(1)
  end function water_rate


  subroutine evaporation_legs(ok)
    logical, intent(inout) :: ok
    real(R8), parameter :: Y = 0.05_R8
    real(R8) :: gas(5), R, cpg, c(6), ys, bm, ref, s1, ysat, above, below
    call humid_gas(Y, gas, R)
    cpg = GAM*R/(GAM - 1._R8)
    c   = drops(TP, RHO_L)
    ys  = ys_surface()
    bm  = (ys - Y)/(1._R8 - ys)
    ref = -c(6)*PI*D*gas(1)*(KG/(gas(1)*cpg))*2._R8*log(1._R8 + bm)
    s1  = water_rate(Y)
    write(*,'(A,ES24.16,A,ES10.3)') '   GF1: S1 ', s1, ', relative to the typed rate ', (s1 - ref)/ref
    call check(abs(s1 - ref) <= 1.e-13_R8*abs(ref), 'GF1 CEM in humid air: Ys on the dry air''s molar mass, to 1e-13', ok)

    ysat  = ys
    above = water_rate(ysat*(1._R8 + 1.e-12_R8))
    below = water_rate(ysat*(1._R8 - 1.e-6_R8))
    write(*,'(A,ES12.5,A,2ES12.4)') '   GF2: Y_sat ', ysat, ', S1 above and below ', above, below
    call check(above == 0._R8 .and. below < 0._R8, 'GF2 no evaporation into a saturated gas, some below it', ok)
    call check(water_rate(1._R8) == 0._R8, 'GF3 no evaporation into a gas of vapour alone', ok)
  end subroutine evaporation_legs


  !> The source of aluminium drops at 2500 K in a gas of effective oxidiser mole fraction x (comb 0: not burning).
  subroutine al_source(comb, x, s, heat)
    use ICE_Config_Types_m, only: condensed_phase_t
    use ICE_Mod_Sources,    only: compute_source_
    integer,  intent(in)  :: comb
    real(R8), intent(in)  :: x
    real(R8), intent(out) :: s(6), heat
    type(condensed_phase_t) :: mat
    real(R8) :: gas(5), R, tau
    mat%rho_al = 2700._R8; mat%cs_al = 1177._R8; mat%emiss = 0._R8
    mat%combSelect = comb; mat%Kburn = 1.e-6_R8; mat%nBurn = 1.8_R8; mat%Tign = 2000._R8; mat%betaPart = 0.3_R8
    mat%qComb = 3.1e7_R8
    call humid_gas(0._R8, gas, R)
    gas(5) = 3000._R8; gas(1) = PATM/(R*3000._R8)
    tau = 0._R8; s = 0._R8
    call compute_source_(drops(2500._R8, 2700._R8), tau, gas, R, GAM, KG, MUG, x, s, mat, 6, heat)
  end subroutine al_source


  subroutine beckstead_legs(ok)
    use ICE_Config_Types_m, only: COMB_BECKSTEAD
    logical, intent(inout) :: ok
    real(R8) :: s1(6), s3(6), s0(6), si(6), h1, h3, h0, hi, c(6), ref
    call al_source(COMB_BECKSTEAD, 1._R8, s1, h1)
    c   = drops(2500._R8, 2700._R8)
    ref = c(6)*2700._R8*PI*1.e-6_R8/(2._R8*1.8_R8)*D**(3._R8 - 1.8_R8)
    write(*,'(A,ES24.16,A,ES10.3)') '   GF4: -S1 ', -s1(1), ', relative to the typed rate ', (-s1(1) - ref)/ref
    call check(abs(-s1(1) - ref) <= 1.e-13_R8*ref, 'GF4 Beckstead in pure oxidiser: K-burn''s rate, to 1e-13', ok)
    call al_source(0, 0._R8, si, hi)
    call al_source(COMB_BECKSTEAD, 0.3_R8, s3, h3)
    call check(all(abs((s3 - si) - 0.3_R8*(s1 - si)) <= 1.e-14_R8*abs(s1 - si)) .and. &
               abs(h3 - 0.3_R8*h1) <= 1.e-15_R8*abs(h1), &
               'GF5 x = 0.3: the burning''s part of every slot and the heat 0.3 of the pure oxidiser''s, to 1e-14', ok)
    call al_source(COMB_BECKSTEAD, 0._R8, s0, h0)
    call check(all(s0 == si) .and. h0 == 0._R8 .and. hi == 0._R8, &
               'GF6 x = 0: the source of the material that does not burn, no heat to the gas', ok)
  end subroutine beckstead_legs

end program test_gas_fraction
