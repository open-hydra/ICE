!> Unit test of the injection speed ratio over an acceleration length (ICE_Lib_Injection's injection_ratio), through the
!> run's drag correlations (ICE_Lib_Drag, selected by their [ICE-Physics] names):
!>   J1 drag = Stokes: against the closed form -ln(1 - K) - K = delta/(U tau), tau = rho_p d^2/(18 mu), on the
!>      oracle's grid (d 1 to 750 um, delta 1e-6 to 2.3e-2 m), to 1e-8
!>   J2 Schiller-Naumann and Clift-Gauvin where Re and Ma stay below 1e-3 over the whole march (checked): the same closed
!>      form to 1e-3
!>   J3 a 1 um drop over 1 mm in a rocket-motor gas: K > 0.999
!>   J4 K decreases with the diameter at a fixed delta (1 um to 750 um; equal only where both are 1)
!>   J5 delta -> 0: K -> 0
!>   J6 Clift-Gauvin and Henderson against an independent integration of dv/dt = (U - v)/tau(U - v), dx/dt = v in time
!>      (RK4, the crossing of delta found by bisection of the last step), to 1e-6
!>   J7 delta <= 0, U <= 0, U infinite or NaN: -1 (nothing computed)
!>   J9 a march that meets a step that is not a finite number >= 0 ends with -1: a_g, rho_p, mu_g or rho_g NaN, drag =
!>      NoDrag (Cd = 0, tau infinite) -- with U > 0 and delta > 0 (Lib_Ghost's speed_ratio then stops the run)
!>   J8 Henderson in a motor gas where Re, Ma and the temperature ratio all count (U 3.87 m/s, rho_g 3.06, mu 1e-4,
!>      Tg 3388 K, gamma 1.2, R 410.4, Tr 1, rho_p 2700; d 1-750 um; delta 5e-3 and 2.3e-2 m): the values of an
!>      independent Python port of the correlation and of the march (henderson_reference.py), to 1e-9 relative
!> and prints the cost of one call (not asserted). Exits non-zero if any assertion failed.
module injection_ratio_in_time
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Lib_Injection, only: relaxation_time
  implicit none
  private
  public :: in_time

contains

  !> v/U where x reaches delta, dv/dt = (U - v)/tau(U - v), dx/dt = v, from rest: RK4 in time with a step of a
  !> 400th of the relaxation time at the slip U, then the last step bisected to the crossing
  function in_time(U, delta, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr, sel) result(K)
    real(R8), intent(in) :: U, delta, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr
    integer,  intent(in) :: sel
    real(R8) :: K, x, v, dt, xn, vn, lo, hi, s
    integer  :: n
    dt = relaxation_time(U, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr, sel)/400._R8
    x = 0._R8 ; v = 0._R8
    do
      call rk4(x, v, dt, xn, vn)
      if (xn >= delta) exit
      x = xn ; v = vn
    enddo
    lo = 0._R8 ; hi = dt
    do n = 1, 80
      s = 0.5_R8*(lo + hi)
      call rk4(x, v, s, xn, vn)
      if (xn < delta) then
        lo = s
      else
        hi = s
      endif
    enddo
    call rk4(x, v, 0.5_R8*(lo + hi), xn, vn)
    K = vn/U
  contains
    subroutine rk4(x0, v0, h, x1, v1)
      real(R8), intent(in)  :: x0, v0, h
      real(R8), intent(out) :: x1, v1
      real(R8) :: k1, k2, k3, k4
      k1 = acc(v0) ; k2 = acc(v0 + 0.5_R8*h*k1) ; k3 = acc(v0 + 0.5_R8*h*k2) ; k4 = acc(v0 + h*k3)
      v1 = v0 + h/6._R8*(k1 + 2._R8*k2 + 2._R8*k3 + k4)
      x1 = x0 + h/6._R8*(v0 + 2._R8*(v0 + 0.5_R8*h*k1) + 2._R8*(v0 + 0.5_R8*h*k2) + (v0 + h*k3))
    end subroutine rk4
    function acc(vv) result(dv)
      real(R8), intent(in) :: vv
      real(R8) :: dv
      dv = (U - vv)/relaxation_time(U - vv, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr, sel)
    end function acc
  end function in_time

end module injection_ratio_in_time


program test_injection_ratio
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use ICE_Lib_Drag,      only: assign_drag
  use ICE_Lib_Injection, only: injection_ratio
  use injection_ratio_in_time, only: in_time
  implicit none
  integer  :: nfail = 0
  integer  :: stokes, sn, cg, hend, nodrag, i, j, m, laws(3)
  real(R8) :: qnan
  real(R8) :: frac(4), lens(2), dbig(3)
  ! J8: d [um], then the reference ratios at delta 5e-3 m and 2.3e-2 m (henderson_reference.txt)
  real(R8), parameter :: HD(6)   = [1._R8, 10._R8, 30._R8, 100._R8, 300._R8, 750._R8]
  real(R8), parameter :: HK05(6) = [1.000000000000_R8, 0.999934001054_R8, 0.857640302351_R8, 0.443917585515_R8, &
                                    0.207810804361_R8, 0.108020823941_R8]
  real(R8), parameter :: HK23(6) = [1.000000000000_R8, 1.000000000000_R8, 0.996272999836_R8, 0.732150117241_R8, &
                                    0.395486979788_R8, 0.217422067197_R8]
  real(R8) :: worst, K, Kc, U, mu, rhop, rhog, a, gam, Rp, delta, tau, Remax, Mamax, prev, Kt
  real(R8), parameter :: dum(7)    = [1._R8, 3._R8, 10._R8, 30._R8, 100._R8, 300._R8, 750._R8]
  real(R8), parameter :: deltas(5) = [1.e-6_R8, 1.e-4_R8, 5.e-4_R8, 2.e-3_R8, 2.3e-2_R8]
  ! a rocket-motor gas: 4 kg/m^3, 10 m/s, 3300 K, R 300, gamma 1.2, mu 9e-5; drops of 2700 kg/m^3
  real(R8), parameter :: RG = 4._R8, UG = 10._R8, TG = 3300._R8, RGAS = 300._R8, GG = 1.2_R8, MUG = 9.e-5_R8
  real(R8), parameter :: RHOD = 2700._R8

  call assign_drag('Stokes', stokes)
  call assign_drag('Schiller-Naumann', sn)
  call assign_drag('Clift-Gauvin', cg)
  call assign_drag('Henderson', hend)
  call assign_drag('NoDrag', nodrag)
  qnan = ieee_value(1._R8, ieee_quiet_nan)

  ! J1: the oracle's grid, drag = Stokes
  U = 3.87_R8 ; mu = 1.e-4_R8 ; rhop = 2700._R8 ; rhog = 1.2_R8 ; a = 347._R8 ; gam = 1.4_R8
  worst = 0._R8
  do i = 1, size(dum)
    do j = 1, size(deltas)
      Rp  = 0.5e-6_R8*dum(i)
      tau = rhop*(2._R8*Rp)**2/(18._R8*mu)
      K   = injection_ratio(U, deltas(j), Rp, rhop, rhog, mu, a, gam, 1._R8, stokes)
      Kc  = stokes_closed(deltas(j)/(U*tau))
      worst = max(worst, abs(K - Kc))
    enddo
  enddo
  write(*,'(A,ES10.3)') '  J1 drag = Stokes, worst |K - closed form| over 35 (d, delta): ', worst
  call check(worst <= 1.e-8_R8, 'J1 drag = Stokes against the closed form, to 1e-8')

  ! J2: Schiller-Naumann and Clift-Gauvin in the Stokes regime: Re = rho_g U d/mu and Ma = U/a at most at the start
  U = 1.e-2_R8 ; mu = 1.e-4_R8 ; rhog = 0.1_R8 ; a = 347._R8
  worst = 0._R8 ; Remax = 0._R8 ; Mamax = U/a
  frac = [0.03_R8, 0.3_R8, 1._R8, 3._R8]
  do i = 1, 3
    Rp  = 0.5e-6_R8*dum(i+1)
    tau = rhop*(2._R8*Rp)**2/(18._R8*mu)
    Remax = max(Remax, rhog*U*2._R8*Rp/mu)
    do j = 1, 4
      delta = U*tau*frac(j)
      Kc = stokes_closed(delta/(U*tau))
      worst = max(worst, abs(injection_ratio(U, delta, Rp, rhop, rhog, mu, a, gam, 1._R8, sn) - Kc), &
                         abs(injection_ratio(U, delta, Rp, rhop, rhog, mu, a, gam, 1._R8, cg) - Kc))
    enddo
  enddo
  write(*,'(A,2ES10.3,A,ES10.3)') '  J2 largest Re, Ma over the march: ', Remax, Mamax, &
    '; worst |K - closed form|: ', worst
  call check(Remax < 1.e-3_R8 .and. Mamax < 1.e-3_R8, 'J2 the march stays in the Stokes regime (Re, Ma < 1e-3)')
  call check(worst <= 1.e-3_R8, 'J2 Schiller-Naumann and Clift-Gauvin against the Stokes closed form, to 1e-3')

  ! J3: a 1 um drop over 1 mm in the motor gas
  a = sqrt(GG*RGAS*TG)
  laws = [sn, cg, hend]
  lens = [1.e-4_R8, 2.3e-2_R8]
  do m = 2, 3
    K = injection_ratio(UG, 1.e-3_R8, 0.5e-6_R8, RHOD, RG, MUG, a, GG, 1._R8, laws(m))
    write(*,'(A,I0,A,F12.9)') '  J3 drag ', laws(m), ', 1 um over 1 mm: K = ', K
    call check(K > 0.999_R8, 'J3 a 1 um drop over 1 mm: K > 0.999')
  enddo

  ! J4: K against the diameter at delta 1e-4 and 2.3e-2 m
  do m = 1, 3
    do j = 1, 2
      prev = 2._R8
      do i = 1, size(dum)
        K = injection_ratio(UG, lens(j), 0.5e-6_R8*dum(i), RHOD, RG, MUG, a, GG, 1._R8, laws(m))
        if (.not. (K < prev .or. (K == 1._R8 .and. prev == 1._R8))) then
          write(*,'(A,I0,A,F8.1,A,2F14.10)') '  J4 drag ', laws(m), ', d ', dum(i), ' um: K, previous ', K, prev
          call check(.false., 'J4 K decreases with the diameter')
        endif
        prev = K
      enddo
    enddo
  enddo
  call check(.true., 'J4 K decreases with the diameter (3 laws, 2 lengths, 7 diameters)')

  ! J5: delta -> 0, a 100 um drop
  prev = 2._R8
  do j = 1, 6
    delta = 10._R8**(-2*j)
    K = injection_ratio(UG, delta, 50.e-6_R8, RHOD, RG, MUG, a, GG, 1._R8, hend)
    if (.not. (K < prev)) call check(.false., 'J5 K decreases with delta')
    prev = K
  enddo
  write(*,'(A,ES10.3)') '  J5 100 um, delta 1e-12 m: K = ', prev
  call check(prev < 1.e-4_R8, 'J5 delta -> 0: K -> 0 (below 1e-4 at 1e-12 m)')

  ! J6: against an integration in time
  worst = 0._R8
  dbig = [10._R8, 100._R8, 400._R8]
  do m = 2, 3
    do i = 1, 3
      do j = 1, 2
        Rp    = 0.5e-6_R8*dbig(i)
        delta = 1.e-3_R8
        if (j == 2) delta = 2.3e-2_R8
        K  = injection_ratio(UG, delta, Rp, RHOD, RG, MUG, a, GG, 1._R8, laws(m))
        Kt = in_time(UG, delta, Rp, RHOD, RG, MUG, a, GG, 1._R8, laws(m))
        worst = max(worst, abs(K - Kt))
      enddo
    enddo
  enddo
  write(*,'(A,ES10.3)') '  J6 worst |K - integration in time| (Clift-Gauvin, Henderson; 10-400 um; 1, 23 mm): ', worst
  call check(worst <= 1.e-6_R8, 'J6 against an integration in time, to 1e-6')

  ! J7: nothing computed
  call check(injection_ratio(UG, 0._R8, 1.e-5_R8, RHOD, RG, MUG, a, GG, 1._R8, cg) == -1._R8 .and. &
             injection_ratio(UG, -1.e-3_R8, 1.e-5_R8, RHOD, RG, MUG, a, GG, 1._R8, cg) == -1._R8 .and. &
             injection_ratio(0._R8, 1.e-3_R8, 1.e-5_R8, RHOD, RG, MUG, a, GG, 1._R8, cg) == -1._R8 .and. &
             injection_ratio(-UG, 1.e-3_R8, 1.e-5_R8, RHOD, RG, MUG, a, GG, 1._R8, cg) == -1._R8 .and. &
             injection_ratio(ieee_value(UG, ieee_positive_inf), 1.e-3_R8, 1.e-5_R8, RHOD, RG, MUG, a, GG, 1._R8, cg) &
               == -1._R8 .and. &
             injection_ratio(ieee_value(UG, ieee_quiet_nan), 1.e-3_R8, 1.e-5_R8, RHOD, RG, MUG, a, GG, 1._R8, cg) &
               == -1._R8, 'J7 delta <= 0, U <= 0, U infinite or NaN: -1')

  ! J8: Henderson against the independent reference
  worst = 0._R8
  a = (1.2_R8*410.4_R8*3388._R8)**0.5_R8
  do i = 1, 6
    K  = injection_ratio(3.87_R8, 5.e-3_R8, 0.5e-6_R8*HD(i), 2700._R8, 3.06_R8, 1.e-4_R8, a, 1.2_R8, 1._R8, hend)
    worst = max(worst, abs(K - HK05(i))/HK05(i))
    K  = injection_ratio(3.87_R8, 2.3e-2_R8, 0.5e-6_R8*HD(i), 2700._R8, 3.06_R8, 1.e-4_R8, a, 1.2_R8, 1._R8, hend)
    worst = max(worst, abs(K - HK23(i))/HK23(i))
  enddo
  write(*,'(A,ES10.3)') '  J8 Henderson, worst relative difference to the reference (12 values): ', worst
  call check(worst <= 1.e-9_R8, 'J8 Henderson against the independent reference, to 1e-9 relative')
  a = sqrt(GG*RGAS*TG)

  ! J9: a march that is not finite
  call check(injection_ratio(UG, 1.e-3_R8, 5.e-6_R8, RHOD, RG, MUG, qnan, GG, 1._R8, hend) == -1._R8, &
             'J9 a_g NaN: -1')
  call check(injection_ratio(UG, 1.e-3_R8, 5.e-6_R8, qnan, RG, MUG, a, GG, 1._R8, hend) == -1._R8, &
             'J9 rho_p NaN: -1')
  call check(injection_ratio(UG, 1.e-3_R8, 5.e-6_R8, RHOD, RG, qnan, a, GG, 1._R8, cg) == -1._R8, &
             'J9 mu_g NaN: -1')
  call check(injection_ratio(UG, 1.e-3_R8, 5.e-6_R8, RHOD, qnan, MUG, a, GG, 1._R8, cg) == -1._R8, &
             'J9 rho_g NaN: -1')
  call check(injection_ratio(UG, 1.e-3_R8, 5.e-6_R8, RHOD, RG, MUG, a, GG, 1._R8, nodrag) == -1._R8, &
             'J9 drag = NoDrag (tau infinite): -1')
  call check(injection_ratio(UG, 1.e-3_R8, 5.e-6_R8, RHOD, RG, MUG, a, GG, 1._R8, hend) > 0._R8, &
             'J9 the same inputs, finite: a ratio')

  ! the cost of one call
  call cost(200._R8, 2.3e-2_R8, hend, 'Henderson, 400 um, delta 2.3e-2 m')
  call cost(200._R8, 1.e-4_R8,  hend, 'Henderson, 400 um, delta 1e-4 m  ')
  call cost(0.5_R8,  2.3e-2_R8, hend, 'Henderson, 1 um, delta 2.3e-2 m  ')
  call cost(200._R8, 2.3e-2_R8, cg,   'Clift-Gauvin, 400 um, 2.3e-2 m   ')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_injection_ratio: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_injection_ratio: PASS'

contains

  !> The K of -ln(1 - K) - K = q, by bisection (the oracle's)
  pure function stokes_closed(q) result(K)
    real(R8), intent(in) :: q
    real(R8) :: K, lo, hi
    integer  :: n
    lo = 0._R8 ; hi = 1._R8 - 1.e-16_R8
    do n = 1, 200
      K = 0.5_R8*(lo + hi)
      if (-log(1._R8 - K) - K < q) then
        lo = K
      else
        hi = K
      endif
    enddo
    K = 0.5_R8*(lo + hi)
  end function stokes_closed


  !> Microseconds per call, over 2000 calls
  subroutine cost(r_um, dl, sel, what)
    real(R8),         intent(in) :: r_um, dl
    integer,          intent(in) :: sel
    character(len=*), intent(in) :: what
    integer(I8) :: t0, t1, rate
    integer     :: n
    real(R8)    :: s
    s = 0._R8
    call system_clock(t0, rate)
    do n = 1, 2000
      s = s + injection_ratio(UG*(1._R8 + 1.e-9_R8*n), dl, r_um*1.e-6_R8, RHOD, RG, MUG, a, GG, 1._R8, sel)
    enddo
    call system_clock(t1)
    write(*,'(A,F9.2,A,F10.6,A)') '  cost: '//what//': ', 1.e6_R8*real(t1 - t0, R8)/real(rate, R8)/2000._R8, &
      ' us per call (mean K ', s/2000._R8, ')'
  end subroutine cost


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

end program test_injection_ratio
