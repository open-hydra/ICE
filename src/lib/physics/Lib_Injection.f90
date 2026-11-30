!>@brief The speed of the particles an inlet injects over an acceleration length (the delta of ATLAS's 401 and 403
!> records): the ratio to the gas speed U that a particle released at rest at the face reaches over the distance delta,
!> accelerated by the drag law of the run alone in a gas at the constant speed U,
!>
!>     dv/dt = (U - v) / tau(w),   w = U - v,
!>
!> tau(w) the relaxation time of the cell source (ICE_Mod_Sources) at the slip w: Re = 2 rho_g Rp w / mu_g,
!> Ma = w / a_g, Cd = drag(Re, Ma, gamma, Tr) of the run's correlation, tau = 8 rho_p Rp / (3 rho_g Cd w); with
!> Cd = 24/Re, the Stokes time rho_p d^2 / (18 mu_g). With v = U (1 - exp(-W)) the distance travelled is
!>
!>     dx/dW = g(W) = U (1 - exp(-W)) tau(U exp(-W)),   x(0) = 0,
!>
!> integrated by composite Simpson on panels of width H = 0.05 in W. In the panel where x first reaches delta, 60
!> bisection steps on its end Ws, each comparing x + a three-point Simpson from the panel's start to Ws with delta, give
!> W*, and the ratio 1 - exp(-W*). Past W = 40 without reaching delta, the ratio is 1. A step of the march (a panel, or a
!> part of the panel of the crossing) that is not a finite number >= 0 ends it with -1: a gas or particle state that is
!> not finite, or a correlation without drag (Cd = 0: tau infinite, 0 times infinity at W = 0), as IGLOO's march does.
!> IGLOO computes it with the same algorithm, per parcel. Pure: no state, no I/O, safe in any thread.
module ICE_Lib_Injection
  use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic,  only : ieee_value, ieee_positive_inf
  use ICE_Lib_Drag, only : drag
  implicit none
  private

  public :: injection_ratio, relaxation_time

  !> Panel width in W, the end of the march, the bisection steps in the panel of the crossing
  real(R8),    parameter :: H = 0.05_R8, WMAX = 40._R8
  integer(I4), parameter :: NBISECT = 60

contains

  !> The speed ratio reached over delta [m] by a particle of radius Rp [m] and density rho_p, released at rest in a gas of
  !> speed U [m/s], density rho_g, viscosity mu_g, sound speed a_g and heat-capacity ratio gam, at the temperature ratio
  !> Tr = Tp/Tg, under the drag correlation dragSelect (ICE_Lib_Drag). -1 when delta or U is not positive, or U is not
  !> finite: nothing is computed (the caller, Lib_Ghost's speed_ratio, tests U first and takes the ratio 1 there). -1
  !> also when a step of the march is not a finite number >= 0 (the caller, having tested U, stops the run on it).
  pure function injection_ratio(U, delta, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr, dragSelect) result(ratio)
    implicit none
    real(R8),    intent(in) :: U, delta, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr
    integer(I4), intent(in) :: dragSelect
    real(R8) :: ratio
    real(R8) :: x, W, fa, fm, fb, dx, lo, hi, Ws, part
    integer(I4) :: k

    ratio = -1._R8
    if (.not. (delta > 0._R8)) return
    if (.not. (U > 0._R8 .and. U <= huge(U))) return

    x  = 0._R8
    W  = 0._R8
    fa = g(0._R8)
    do while (W < WMAX)
      fm = g(W + 0.5_R8*H)
      fb = g(W + H)
      dx = H/6._R8*(fa + 4._R8*fm + fb)
      if (.not. (dx >= 0._R8 .and. dx <= huge(dx))) return
      if (x + dx >= delta) then
        lo = W
        hi = W + H
        do k = 1, NBISECT
          Ws   = 0.5_R8*(lo + hi)
          part = (Ws - W)/6._R8*(fa + 4._R8*g(0.5_R8*(W + Ws)) + g(Ws))
          if (.not. (part >= 0._R8 .and. part <= huge(part))) return
          if (x + part < delta) then
            lo = Ws
          else
            hi = Ws
          endif
        enddo
        ratio = 1._R8 - exp(-0.5_R8*(lo + hi))
        return
      endif
      x  = x + dx
      W  = W + H
      fa = fb
    enddo
    ratio = 1._R8

  contains

    !> dx/dW at W
    pure function g(Wv) result(gv)
      real(R8), intent(in) :: Wv
      real(R8) :: gv
      gv = U*(1._R8 - exp(-Wv))*relaxation_time(U*exp(-Wv), Rp, rho_p, rho_g, mu_g, a_g, gam, Tr, dragSelect)
    end function g

  end function injection_ratio


  !> The relaxation time [s] of a particle of radius Rp and density rho_p at the slip speed w, as the cell source
  !> computes it (ICE_Mod_Sources, compute_source_ and cell_surface): infinite where the correlation gives no drag.
  pure function relaxation_time(w, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr, dragSelect) result(tau)
    implicit none
    real(R8),    intent(in) :: w, Rp, rho_p, rho_g, mu_g, a_g, gam, Tr
    integer(I4), intent(in) :: dragSelect
    real(R8) :: tau
    real(R8) :: Re, Ma, Cd

    Re = 2._R8*rho_g*Rp*w/mu_g
    Ma = w / a_g
    Cd = drag(Re, Ma, gam, Tr, dragSelect)
    if (Cd == 0._R8) then
      tau = ieee_value(1._R8, ieee_positive_inf)
    else
      tau = 8._R8*rho_p*Rp / (3._R8*rho_g*Cd*w + 1e-20)
    endif

  end function relaxation_time

end module ICE_Lib_Injection
