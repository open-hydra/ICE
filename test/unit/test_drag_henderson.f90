!> Unit test of drag = Henderson (ICE_Lib_Drag's drag) against the correlation as Henderson published it, typed from
!> its printings (Palmer et al., NASA GBK drag assessment 2022, eqs. 8 and 10; Palmer and Sahai, NTRS 20220018430,
!> eqs. 9, 11, 12; Singh et al., arXiv 2012.04813, eq. B1; Capecelatro, arXiv 2109.02523, App. A.2),
!> S = Ma sqrt(gamma/2), r = 1.86 sqrt(Ma/Re):
!>   supersonic, Ma >= 1.75: Cd = [0.9 + 0.34/Ma^2 + r (2 + 2/S^2 + 1.058 sqrt(Tr)/S - 1/S^4)] / (1 + r)
!>   bridge, 1 < Ma < 1.75:  Cd = Cd(1) + 4/3 (Ma - 1) (Cd(1.75) - Cd(1))
!>   H1 continuum limit, Re 1e24: Cd = 0.9 + 0.34/Ma^2, Ma 1.75 to 10, gamma 1.4 and 1.2, Tr 0.5, 1, 3, to 1e-9
!>   H2 free-molecule limit, Re 1e-20: Cd = 2 + 2/S^2 + 1.058 sqrt(Tr)/S - 1/S^4 (the bracket), same grid, to 1e-9
!>   H3 the supersonic fit over Ma 1.75-10 x Ma/Re 1e-4-1e2 x gamma 1.4, 1.2 x Tr 0.5, 1, 3, to 1e-12 relative
!>   H4 the bridge at Ma 1.1, 1.25, 1.5, 1.7 x Re 10-1e4, same gammas and Tr, to 1e-12 relative
!>   H5 the subsonic fit at four points (Re 1, 100; Ma 0.26, 0.8), to 1e-12 relative
!>   H6 the form with -1/S^4 outside the bracket (Shimada 2006, eq. 20) differs from the published one by more than
!>      1e3 times the H3/H4 tolerance at every point of H3 and H4: those legs cannot pass on it
!> Prints every assertion and exits non-zero if any failed.
program test_drag_henderson
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Lib_Drag, only: assign_drag, drag
  implicit none
  real(R8), parameter :: TOL_LIM = 1.e-9_R8, TOL = 1.e-12_R8
  real(R8), parameter :: GAMS(2) = [1.4_R8, 1.2_R8], TRS(3) = [0.5_R8, 1._R8, 3._R8]
  real(R8), parameter :: MAL(5)  = [1.75_R8, 2._R8, 3._R8, 6._R8, 10._R8]
  real(R8), parameter :: MAT(7)  = [1.75_R8, 2._R8, 2.5_R8, 3._R8, 4._R8, 6._R8, 10._R8]
  real(R8), parameter :: MRE(7)  = [1.e-4_R8, 1.e-3_R8, 1.e-2_R8, 0.1_R8, 1._R8, 10._R8, 100._R8]
  real(R8), parameter :: MAB(4)  = [1.1_R8, 1.25_R8, 1.5_R8, 1.7_R8]
  real(R8), parameter :: REB(4)  = [10._R8, 100._R8, 1.e3_R8, 1.e4_R8]
  integer  :: nfail = 0
  integer  :: hend, i, j, k, l, n
  real(R8) :: Re, Ma, g, Tr, s, cd, ref, rel, worst, dmin, wpt(4)

  call assign_drag('Henderson', hend)

  ! H1: continuum limit
  write(*,'(A)') '  H1 continuum limit (Re 1e24), Cd against 0.9 + 0.34/Ma^2 (Tr 1):'
  worst = 0._R8
  do i = 1, size(MAL)
    do j = 1, size(GAMS)
      do k = 1, size(TRS)
        Ma = MAL(i) ; g = GAMS(j) ; Tr = TRS(k)
        cd  = drag(1.e24_R8, Ma, g, Tr, hend)
        ref = 0.9_R8 + 0.34_R8/Ma**2
        rel = cd/ref - 1._R8
        if (k == 2) write(*,'(A,F6.2,A,F4.1,A,F12.8,A,F12.8,A,ES11.3)') '     Ma ', Ma, ' gamma ', g, '  Cd ', cd, &
          '  limit ', ref, '  relative ', rel
        if (abs(rel) > worst) then
          worst = abs(rel) ; wpt = [Ma, g, Tr, rel]
        endif
      enddo
    enddo
  enddo
  write(*,'(A,ES11.3,A,F6.2,A,F4.1,A,F4.1)') '  H1 worst relative ', wpt(4), ' at Ma ', wpt(1), ' gamma ', wpt(2), &
    ' Tr ', wpt(3)
  call check(worst <= TOL_LIM, 'H1 the continuum limit 0.9 + 0.34/Ma^2, to 1e-9')

  ! H2: free-molecule limit
  write(*,'(A)') '  H2 free-molecule limit (Re 1e-20), Cd against 2 + 2/S^2 + 1.058 sqrt(Tr)/S - 1/S^4 (Tr 1):'
  worst = 0._R8
  do i = 1, size(MAL)
    do j = 1, size(GAMS)
      do k = 1, size(TRS)
        Ma = MAL(i) ; g = GAMS(j) ; Tr = TRS(k)
        s   = Ma*sqrt(g/2._R8)
        cd  = drag(1.e-20_R8, Ma, g, Tr, hend)
        ref = 2._R8 + 2._R8/s**2 + 1.058_R8*sqrt(Tr)/s - 1._R8/s**4
        rel = cd/ref - 1._R8
        if (k == 2) write(*,'(A,F6.2,A,F4.1,A,F12.8,A,F12.8,A,ES11.3)') '     Ma ', Ma, ' gamma ', g, '  Cd ', cd, &
          '  limit ', ref, '  relative ', rel
        if (abs(rel) > worst) then
          worst = abs(rel) ; wpt = [Ma, g, Tr, rel]
        endif
      enddo
    enddo
  enddo
  write(*,'(A,ES11.3,A,F6.2,A,F4.1,A,F4.1)') '  H2 worst relative ', wpt(4), ' at Ma ', wpt(1), ' gamma ', wpt(2), &
    ' Tr ', wpt(3)
  call check(worst <= TOL_LIM, 'H2 the free-molecule limit, the bracket, to 1e-9')

  ! H3: the supersonic fit; H6 on the same points
  worst = 0._R8 ; dmin = huge(1._R8) ; n = 0
  do i = 1, size(MAT)
    do l = 1, size(MRE)
      do j = 1, size(GAMS)
        do k = 1, size(TRS)
          Ma = MAT(i) ; Re = Ma/MRE(l) ; g = GAMS(j) ; Tr = TRS(k)
          ref = sup_pub(Re, Ma, g, Tr)
          rel = drag(Re, Ma, g, Tr, hend)/ref - 1._R8
          if (abs(rel) > worst) then
            worst = abs(rel) ; wpt = [Ma, MRE(l), g, rel]
          endif
          dmin = min(dmin, abs(sup_outside(Re, Ma, g, Tr)/ref - 1._R8))
          n = n + 1
        enddo
      enddo
    enddo
  enddo
  write(*,'(A,I0,A,ES11.3,A,F6.2,A,ES8.1,A,F4.1)') '  H3 ', n, ' points, worst relative ', wpt(4), ' at Ma ', wpt(1), &
    ' Ma/Re ', wpt(2), ' gamma ', wpt(3)
  call check(worst <= TOL, 'H3 the supersonic fit against the published form, to 1e-12 relative')
  write(*,'(A,ES11.3)') '  H6 smallest |outside/published - 1| over the H3 points ', dmin
  call check(dmin >= 1.e3_R8*TOL, 'H6 -1/S^4 outside the bracket fails H3 at every point')

  ! H4: the bridge; H6 on the same points
  worst = 0._R8 ; dmin = huge(1._R8) ; n = 0
  do i = 1, size(MAB)
    do l = 1, size(REB)
      do j = 1, size(GAMS)
        do k = 1, size(TRS)
          Ma = MAB(i) ; Re = REB(l) ; g = GAMS(j) ; Tr = TRS(k)
          ref = bridge(Re, Ma, g, Tr, sup_pub(Re, 1.75_R8, g, Tr))
          rel = drag(Re, Ma, g, Tr, hend)/ref - 1._R8
          if (k == 2 .and. j == 1) write(*,'(A,F5.2,A,ES8.1,A,F12.8,A,F12.8,A,ES11.3)') '     Ma ', Ma, ' Re ', Re, &
            '  Cd ', drag(Re, Ma, g, Tr, hend), '  published ', ref, '  relative ', rel
          if (abs(rel) > worst) then
            worst = abs(rel) ; wpt = [Ma, Re, g, rel]
          endif
          dmin = min(dmin, abs(bridge(Re, Ma, g, Tr, sup_outside(Re, 1.75_R8, g, Tr))/ref - 1._R8))
          n = n + 1
        enddo
      enddo
    enddo
  enddo
  write(*,'(A,I0,A,ES11.3,A,F5.2,A,ES8.1,A,F4.1)') '  H4 ', n, ' points, worst relative ', wpt(4), ' at Ma ', wpt(1), &
    ' Re ', wpt(2), ' gamma ', wpt(3)
  call check(worst <= TOL, 'H4 the bridge against the published form, to 1e-12 relative')
  write(*,'(A,ES11.3)') '  H6 smallest |outside/published - 1| over the H4 points ', dmin
  call check(dmin >= 1.e3_R8*TOL, 'H6 -1/S^4 outside the bracket fails H4 at every point')

  ! H5: the subsonic fit
  worst = 0._R8
  do i = 1, 2
    do l = 1, 2
      Re = merge(1._R8, 100._R8, i == 1) ; Ma = merge(0.26_R8, 0.8_R8, l == 1)
      rel = drag(Re, Ma, 1.4_R8, 1._R8, hend)/sub_pub(Re, Ma, 1.4_R8, 1._R8) - 1._R8
      worst = max(worst, abs(rel))
    enddo
  enddo
  write(*,'(A,ES11.3)') '  H5 worst relative ', worst
  call check(worst <= TOL, 'H5 the subsonic fit against the published form, to 1e-12 relative')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_drag_henderson: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_drag_henderson: PASS'

contains

  !> Supersonic fit, Palmer eq. 10 and Singh eq. B1: -1/S^4 inside the bracket
  pure function sup_pub(Re, Ma, g, Tr) result(cd)
    real(R8), intent(in) :: Re, Ma, g, Tr
    real(R8) :: cd, s, r
    s  = Ma*sqrt(g/2._R8)
    r  = 1.86_R8*sqrt(Ma/Re)
    cd = (0.9_R8 + 0.34_R8/Ma**2 + r*(2._R8 + 2._R8/s**2 + 1.058_R8/s*sqrt(Tr) - 1._R8/s**4))/(1._R8 + r)
  end function sup_pub


  !> Supersonic fit as Shimada 2006 eq. 20 prints it: -1/S^4 outside the bracket
  pure function sup_outside(Re, Ma, g, Tr) result(cd)
    real(R8), intent(in) :: Re, Ma, g, Tr
    real(R8) :: cd, s, r
    s  = Ma*sqrt(g/2._R8)
    r  = 1.86_R8*sqrt(Ma/Re)
    cd = (0.9_R8 + 0.34_R8/Ma**2 + r*(2._R8 + 2._R8/s**2 + 1.058_R8/s*sqrt(Tr)) - 1._R8/s**4)/(1._R8 + r)
  end function sup_outside


  !> Subsonic fit, Palmer eq. 8 and Singh eq. B1
  pure function sub_pub(Re, Ma, g, Tr) result(cd)
    real(R8), intent(in) :: Re, Ma, g, Tr
    real(R8) :: cd, s, q
    s  = Ma*sqrt(g/2._R8)
    q  = 0.03_R8*Re + 0.48_R8*sqrt(Re)
    cd = 24._R8/(Re + s*(4.33_R8 + (3.65_R8 - 1.53_R8*Tr)/(1._R8 + 0.353_R8*Tr)*exp(-0.247_R8*Re/s))) &
         + exp(-0.5_R8*Ma/sqrt(Re))*((4.5_R8 + 0.38_R8*q)/(1._R8 + q) + 0.1_R8*Ma**2 + 0.2_R8*Ma**8) &
         + 0.6_R8*s*(1._R8 - exp(-Ma/Re))
  end function sub_pub


  !> Linear bridge, Palmer and Sahai eq. 12 and Singh eq. B1, given the supersonic fit at Ma 1.75
  pure function bridge(Re, Ma, g, Tr, cd175) result(cd)
    real(R8), intent(in) :: Re, Ma, g, Tr, cd175
    real(R8) :: cd, cd1
    cd1 = sub_pub(Re, 1._R8, g, Tr)
    cd  = cd1 + 4._R8/3._R8*(Ma - 1._R8)*(cd175 - cd1)
  end function bridge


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

end program test_drag_henderson
