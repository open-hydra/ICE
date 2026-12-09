module ICE_Lib_Ghost
  use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64, I8 => int64, output_unit
  use ICE_Global_m
  use ICE_Advanced_Types_m
  use ICE_Config_Types_m, only: obj_time_scheme, obj_condensed, condensed_phase_t
  use ICE_Lib_Properties, only : mat_rho
  use ICE_Mod_Metrics, only : delthe
  use ICE_Lib_AG, only : mirror_tensor_AG
  use ICE_Mod_Sector, only : turn_state
  use ICE_Lib_Model, only : model_prim_2_cons, model_cons_2_prim
  use ICE_Mod_MPI, only : is_local_block
  use ICE_Mod_GhostExchange, only : exchange_ghost_prim
  use ICE_Mod_Timers,        only : timer_comm_begin, timer_comm_end
  use ICE_Lib_Solidification, only : solidPhaseAtInjection
  use ICE_Mod_ThreadGroups, only : n_tgroups, thread_group, split_range
  use ICE_Lib_Injection, only : injection_ratio
  !$ use omp_lib, only : omp_get_thread_num

  implicit none
  private
  public :: compute_ghost, fill_second_ghost, wedge_side, turn_state, ghost_rule, mirror_state
  !> the rule of a record's ghosts, also for the band's boundary faces of a cut-overlap mesh
  public :: GHOST_MIRROR, GHOST_COPY

  !> How the ghosts of a symmetry, wall or inlet record are filled (ghost_rule)
  integer, parameter :: GHOST_COPY = 0, GHOST_MIRROR = 1, GHOST_INJECT = 2

  !> Records with an acceleration length that found the gas not entering the domain in a fill, and took the speed
  !> ratio 1 (speed_ratio); reported once per rank, by the fill where it first happens (report_no_entry)
  integer(kind=I4) :: n_no_entry = 0
  logical          :: no_entry_reported = .false.

contains

  !> The first ghost layer of family p (the stage of one family), or of every
  !> family when p is absent (set-up). Records of one family only depend on that
  !> family's cells, so the fills of the families are independent.
  subroutine compute_ghost (grid, p)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in), optional :: p
    integer(kind=I4) :: i, ii, lo, hi
    integer(kind=I4) :: tid, g, m, s, pp, p1, p2, a, z, jj

    !> Remote cells read below (connection sources, chimera donors) from their owners
    call timer_comm_begin()
    call exchange_ghost_prim(grid, p)
    call timer_comm_end()

    call family_range(grid, p, lo, hi)

    !> Thread groups: each thread its static share of its own group's records
    if (n_tgroups > 1) then
      p1 = 1 ; p2 = ngroups
      if (present(p)) then
        p1 = p ; p2 = p
      end if
      !$OMP PARALLEL DEFAULT(NONE) SHARED(grid, p1, p2) PRIVATE(tid, g, m, s, pp, a, z, jj)
      tid = 0
      !$ tid = omp_get_thread_num()
      call thread_group(tid, g, m, s)
      do pp = p1, p2
        call split_range(grid%tg_bc_first(g,pp), grid%tg_bc_first(g+1,pp) - 1, m, s, a, z)
        do jj = a, z
          call ghost_record(grid, grid%local_bc_grp(grid%tg_bc(jj)))
        end do
      end do
      !$OMP END PARALLEL
    else
      !$OMP PARALLEL DEFAULT(NONE) SHARED(grid, lo, hi) PRIVATE(ii, i)
      !$OMP DO SCHEDULE (dynamic, 64)
      do ii = lo, hi
        i = grid%local_bc_grp(ii)
        call ghost_record(grid, i)
      enddo
      !$OMP END DO
      !$OMP END PARALLEL
    end if

    !> A mesh with cut-overlap boundaries: what reads the first ghost layer the record loop completed
    if (allocated(grid%cut)) call cut_ghost(grid, p)
    call report_no_entry()

  end subroutine compute_ghost


  !> After the record loop of a mesh with cut-overlap boundaries (105, 106), family p or every family: the first
  !> ghost of each 106 record, whose donors may lie in the owner's first ghost layer; then every retired cell, a
  !> conservative blend of its donors in the owner block (cut file, RETIRED); then again the first ghost of each
  !> record on a retired cell (a wall, inlet or outflow face of one), which the loop filled before it (an inlet whose
  !> gas does not enter, which the record loop counted, is not counted again).
  subroutine cut_ghost(grid, p)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in), optional :: p
    integer(kind=I4) :: q, n, r, pm, p1, p2, nkeep

    p1 = 1 ; p2 = ngroups
    if (present(p)) then
      p1 = p ; p2 = p
    end if
    nkeep = n_no_entry
    !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(q, n, r, pm)
    !$OMP DO SCHEDULE (dynamic, 16)
    do q = 1, size(grid%cut%post106)
      n = grid%cut%post106(q)
      if (grid%bc(n)%p < p1 .or. grid%bc(n)%p > p2) cycle
      call ghost_chimera(grid%blk, grid%bc(n), 1, obj_condensed(mat_of(grid%bc(n)%p)))
    enddo
    !$OMP END DO
    !$OMP DO SCHEDULE (dynamic, 16)
    do r = 1, grid%cut%nret
      do pm = p1, p2
        call fill_retired(grid, r, pm)
      enddo
    enddo
    !$OMP END DO
    !$OMP DO SCHEDULE (dynamic, 16)
    do q = 1, size(grid%cut%refill)
      n = grid%cut%refill(q)
      if (grid%bc(n)%p < p1 .or. grid%bc(n)%p > p2) cycle
      call ghost_record(grid, n)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    n_no_entry = nkeep

  end subroutine cut_ghost


  !> Retired cell r of family pm: cons = sum_c w_c cons(donor_c), its donors in the owner block, as ghost_chimera
  subroutine fill_retired(grid, r, pm)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: r, pm
    integer(kind=I4) :: c, nv, db, di, dj, dk, t(4)
    real(kind=R8)    :: consg(ncond_max)

    nv = ncond(pm)
    consg = 0._R8
    do c = grid%cut%ret_first(r), grid%cut%ret_first(r+1) - 1
      db = grid%cut%ret_d(1,c) ; di = grid%cut%ret_d(2,c) ; dj = grid%cut%ret_d(3,c) ; dk = grid%cut%ret_d(4,c)
      consg(1:nv) = consg(1:nv) + grid%cut%ret_w(c) * &
                    model_prim_2_cons(pm, grid%blk(db)%cond_phase(pm)%prim(1:nv,di,dj,dk), &
                                      obj_condensed(mat_of(pm)))
    enddo
    t = grid%cut%ret(:, r)
    grid%blk(t(1))%cond_phase(pm)%prim(1:nv,t(2),t(3),t(4)) = model_cons_2_prim(pm, consg(1:nv), obj_condensed(mat_of(pm)))

  end subroutine fill_retired


  !> The records with an acceleration length that took the speed ratio 1 in this fill, the gas not entering the domain
  !> at their face (speed_ratio): one line, at the first fill where it happens on this rank. Serial code.
  subroutine report_no_entry()
    implicit none

    if (n_no_entry == 0) return
    if (.not. no_entry_reported) then
      write(*,'(A,I0,A)') '  [ICE::Lib_Ghost] ', n_no_entry, ' inlet record(s) with an acceleration length: the gas '// &
        'does not enter the domain at their face (U <= 0 or not finite), speed ratio 1 there (reported once)'
      flush(output_unit)
      no_entry_reported = .true.
    endif
    n_no_entry = 0

  end subroutine report_no_entry


  !> The first ghost cell of record i (one face cell of one family): the body of compute_ghost's loop.
  subroutine ghost_record(grid, i)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in) :: i
    integer(kind=I4) :: bm, pm, im, jm, km, fm
    integer(kind=I4) :: ig, jg, kg
    integer(kind=I4) :: bs, is, js, ks, fs
    integer(kind=I4) :: ic, jc, kc, ph, rule
    real(kind=R8)    :: area, normal(1:3), velocity(1:3), veln, inward(1:3), kv


      !> Preliminary assignments
      bm = grid%bc(i)%b
      im = grid%bc(i)%i
      jm = grid%bc(i)%j
      km = grid%bc(i)%k
      pm = grid%bc(i)%p
      fm = grid%bc(i)%f

      !> Ghost cell coordinates
      ig = im - guide(fm,1)
      jg = jm - guide(fm,2)
      kg = km - guide(fm,3)

      select case ( grid%bc(i)%type )

        case (101, 201) !> connection / periodic; at the end of a sector (setup_sectors) the cell at its other
                        !>  end, turned about the x axis by the sector's angle
          bs = grid%bc(i)%bs
          is = grid%bc(i)%is
          js = grid%bc(i)%js
          ks = grid%bc(i)%ks

          grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) = grid%blk(bs)%cond_phase(pm)%prim(1:ncond(pm),is,js,ks)
          if (grid%bc(i)%turn /= 0._R8) call turn_state(grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg), &
                                                        grid%bc(i)%turn, nbase(pm))


        case (200, 300, 301) !> symmetry (300), the dispersed-phase wall ATLAS tags 301 and the wedge side
                             !>  face (200): on the k faces of an axisymmetric wedge, 200 is the cell turned into
                             !>  the place of the neighbouring wedge (wedge_side); elsewhere 200 and 300 always
                             !>  mirror; a 301 face extrapolates particles moving towards it and mirrors the
                             !>  others, and on face 3 always mirrors
          if (fm <= 2) then
            ic = im - mod(fm,2)
            normal = grid%blk(bm)%dir(1)%f(ic,jm,km)%N
          elseif (fm <= 4) then
            jc = jm - mod(fm,2)
            normal = grid%blk(bm)%dir(2)%f(im,jc,km)%N
          else
            kc = km - mod(fm,2)
            normal = grid%blk(bm)%dir(3)%f(im,jm,kc)%N
          endif

          grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km)

          !> The neighbouring wedge: the cell turned about the x axis by -delthe (face 5) or +delthe (face 6)
          if (wedge_side(grid%bc(i))) then
            call turn_state(grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg), &
                            real(2*fm-11, R8)*delthe, nbase(pm))
            return
          endif

          velocity = grid%blk(bm)%cond_phase(pm)%prim(2:4,im,jm,km)
          veln     = dot_product(velocity,normal)
          if (ghost_rule(grid%bc(i), veln) == GHOST_MIRROR) then
            velocity = velocity - 2._R8*veln*normal
            if (nbase(pm) == 12) grid%blk(bm)%cond_phase(pm)%prim(5:10,ig,jg,kg) = &
              mirror_tensor_AG(grid%blk(bm)%cond_phase(pm)%prim(5:10,im,jm,km), normal)
          endif

          grid%blk(bm)%cond_phase(pm)%prim(2:4,ig,jg,kg) = velocity(1:3)


        case (0) !> planar 2-D face: copy of the interior cell
          grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km)


        case (401:403) !> inflow
          if (fm <= 2) then
            ic = im - mod(fm,2)
            normal = grid%blk(bm)%dir(1)%f(ic,jm,km)%N
            area   = grid%blk(bm)%dir(1)%f(ic,jm,km)%A
          elseif (fm <= 4) then
            jc = jm - mod(fm,2)
            normal = grid%blk(bm)%dir(2)%f(im,jc,km)%N
            area   = grid%blk(bm)%dir(2)%f(im,jc,km)%A
          else
            kc = km - mod(fm,2)
            normal = grid%blk(bm)%dir(3)%f(im,jm,kc)%N
            area   = grid%blk(bm)%dir(3)%f(im,jm,kc)%A
          endif

          velocity = grid%blk(bm)%cond_phase(pm)%prim(2:4,im,jm,km)
          veln     = dot_product(velocity,normal)
          rule     = ghost_rule(grid%bc(i), veln)

          !> The reconstructions place an injected state at the face (face_flux, bound_cell); the flag is
          !>  written at every fill, so a record that stops injecting clears it
          grid%blk(bm)%cond_phase(pm)%inj(ig,jg,kg) = (rule == GHOST_INJECT)

          !> Switch to extrapolation boundary condition
          if (rule == GHOST_COPY) then
            grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km)
            return
          endif

          !> Switch to symmetry boundary condtion
          if (rule == GHOST_MIRROR) then
            grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km)
            velocity = velocity - 2._R8*veln*normal
            grid%blk(bm)%cond_phase(pm)%prim(2:4,ig,jg,kg) = velocity(1:3)
            if (nbase(pm) == 12) grid%blk(bm)%cond_phase(pm)%prim(5:10,ig,jg,kg) = &
              mirror_tensor_AG(grid%blk(bm)%cond_phase(pm)%prim(5:10,im,jm,km), normal)


          !> Injection boundary condition
          else

            associate ( prim => grid%blk(bm)%cond_phase(pm)%prim )

            prim(1:ncond(pm),ig,jg,kg) = 0._R8

            !> The face normal into the domain: N points to growing i, j or k, out of faces 2, 4 and 6
            inward = real(2*mod(fm,2)-1, R8) * normal

            !> Assigned gaseous carrier phase: the speed is a ratio of the gas velocity into the domain
            if (grid%bc(i)%type == 401) then
              veln = dot_product(grid%blk(bm)%gas_phase%prim(2:4,im,jm,km),inward)
              !> The speed ratio: kV, or over an acceleration length the drag law's (speed_ratio)
              kv = speed_ratio(grid, i, veln, grid%bc(i)%temperature * grid%blk(bm)%gas_phase%prim(5,im,jm,km))
              !> Velocity
              prim(2:4,ig,jg,kg) = injected_velocity(kv * veln, grid%bc(i), inward)
              !> Density: field 1 is krho/(1 - krho_tot) over every dispersed phase of the cell (ATLAS's mixture rule):
              !  that fraction of the gas density over the speed ratio, and of G, the fixed mass flux of the cell, over the
              !  normal speed of the injection (as 403 divides its mass flux), with G > 0 only (G = 0: the former
              !  density to the bit). At a zero normal speed (a gas at rest at the face) nothing enters and no density
              !  carries G: its term is left out, not G/0. The ratio divides the density as it multiplies the speed:
              !  the mass flux does not depend on it
              prim(1,ig,jg,kg) = grid%bc(i)%massflux * grid%blk(bm)%gas_phase%prim(1,im,jm,km) / kv
              veln = abs(dot_product(prim(2:4,ig,jg,kg),normal))
              if (grid%bc(i)%gfixed > 0._R8 .and. veln > 0._R8) prim(1,ig,jg,kg) = prim(1,ig,jg,kg) + &
                grid%bc(i)%massflux * grid%bc(i)%gfixed / veln
              !> Temperature
              prim(nbase(pm)-1,ig,jg,kg) = grid%bc(i)%temperature * grid%blk(bm)%gas_phase%prim(5,im,jm,km)

            !> Direct assignement of massflux, velocity, and temperature.
            elseif (grid%bc(i)%type == 402) then
              !> Velocity
              prim(2:4,ig,jg,kg) = injected_velocity(grid%bc(i)%velocity, grid%bc(i), inward)
              !> Density
              veln = dot_product(prim(2:4,ig,jg,kg),normal)
              prim(1,ig,jg,kg) = grid%bc(i)%massflux / abs(veln)
              !> Temperature
              prim(nbase(pm)-1,ig,jg,kg) = grid%bc(i)%temperature

            !> Direct assignement of massflux and temperature. Velocity is computed from the gas phase
            elseif (grid%bc(i)%type == 403) then
              !> Velocity: the speed ratio (speed_ratio) times the gas speed
              veln = norm2(grid%blk(bm)%gas_phase%prim(2:4,im,jm,km))
              kv   = speed_ratio(grid, i, veln, grid%bc(i)%temperature)
              prim(2:4,ig,jg,kg) = injected_velocity(kv * veln, grid%bc(i), inward)
              !> Density
              veln = dot_product(prim(2:4,ig,jg,kg),normal)
              prim(1,ig,jg,kg) = grid%bc(i)%massflux / abs(veln)
              !> Temperature
              prim(nbase(pm)-1,ig,jg,kg) = grid%bc(i)%temperature

            endif

            !> N particles, with the condensed density at the inlet temperature
            prim(nbase(pm),ig,jg,kg) =  prim(1,ig,jg,kg) / mat_rho(obj_condensed(mat_of(pm)), prim(nbase(pm)-1,ig,jg,kg)) / &
                                        (4._R8/3._R8*pi*grid%bc(i)%radius**3._I4)

            !> Frozen fraction at injection by IGLOO's rule; injected solid is nucleated
            if (solid_of(pm)) then
              call solidPhaseAtInjection(prim(nbase(pm)-1,ig,jg,kg), obj_condensed(mat_of(pm))%Tmelt, &
                                         obj_condensed(mat_of(pm))%Tnuc, ph, prim(nbase(pm)+1,ig,jg,kg))
              prim(ncond(pm),ig,jg,kg) = prim(nbase(pm)+1,ig,jg,kg)
            endif

            !> Pseudo pressure
            select case (trim(obj_time_scheme%model(pm)))
            case ('IG')
              prim(5,ig,jg,kg) = 1d-6
            case ('AG')
              prim(5,ig,jg,kg) = 1d-6
              prim(8,ig,jg,kg) = 1d-6
              prim(10,ig,jg,kg) = 1d-6
            end select

          endassociate

          endif


        case (400) !> extrapolation
          grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km)


        case (102) !> chimera: first ghost layer from its donors
          call ghost_chimera(grid%blk, grid%bc(i), 1, obj_condensed(mat_of(pm)))


        case (105) !> owner face of a cut overlap: first ghost layer from the cut block's active cells and groups
          call ghost_chimera(grid%blk, grid%bc(i), 1, obj_condensed(mat_of(pm)))


      end select


  end subroutine ghost_record


  subroutine fill_second_ghost(grid, p)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in), optional :: p
    integer(kind=I4) :: i, ii, lo, hi
    integer(kind=I4) :: tid, g, m, s, pp, p1, p2, a, z, jj

    call family_range(grid, p, lo, hi)

    !> Thread groups: each thread its static share of its own group's records
    if (n_tgroups > 1) then
      p1 = 1 ; p2 = ngroups
      if (present(p)) then
        p1 = p ; p2 = p
      end if
      !$OMP PARALLEL DEFAULT(NONE) SHARED(grid, p1, p2) PRIVATE(tid, g, m, s, pp, a, z, jj)
      tid = 0
      !$ tid = omp_get_thread_num()
      call thread_group(tid, g, m, s)
      do pp = p1, p2
        call split_range(grid%tg_bc_first(g,pp), grid%tg_bc_first(g+1,pp) - 1, m, s, a, z)
        do jj = a, z
          call second_ghost_record(grid, grid%local_bc_grp(grid%tg_bc(jj)))
        end do
      end do
      !$OMP END PARALLEL
      return
    end if

    !$OMP PARALLEL DEFAULT(NONE) SHARED(grid, lo, hi) PRIVATE(ii, i)
    !$OMP DO SCHEDULE(dynamic, 64)
    do ii = lo, hi
      i = grid%local_bc_grp(ii)
      call second_ghost_record(grid, i)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

  end subroutine fill_second_ghost


  !> The second ghost cell of record i: the body of fill_second_ghost's loop.
  subroutine second_ghost_record(grid, i)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in) :: i
    integer(kind=I4) :: bm, pm, im, jm, km, fm
    integer(kind=I4) :: ig, jg, kg
    integer(kind=I4) :: ig2, jg2, kg2
    integer(kind=I4) :: ip, jp, kp
    integer(kind=I4) :: bs, is, js, ks, fs
    integer(kind=I4) :: ic, jc, kc, rule
    real(kind=R8)    :: normal(1:3), velocity(1:3), veln


      if (grid%bc(i)%type == 0) return
      bm = grid%bc(i)%b
      im = grid%bc(i)%i ; jm = grid%bc(i)%j ; km = grid%bc(i)%k
      pm = grid%bc(i)%p ; fm = grid%bc(i)%f

      ig  = im -   guide(fm,1) ; jg  = jm -   guide(fm,2) ; kg  = km -   guide(fm,3)
      ig2 = im - 2*guide(fm,1) ; jg2 = jm - 2*guide(fm,2) ; kg2 = km - 2*guide(fm,3)

      select case (grid%bc(i)%type)

        case (101, 201) !> connection: copy second interior cell of source block
          bs = grid%bc(i)%bs ; fs = grid%bc(i)%fs
          is = grid%bc(i)%is + guide(fs,1)
          js = grid%bc(i)%js + guide(fs,2)
          ks = grid%bc(i)%ks + guide(fs,3)
          grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2) = &
            grid%blk(bs)%cond_phase(pm)%prim(1:ncond(pm),is,js,ks)
          if (grid%bc(i)%turn /= 0._R8) call turn_state(grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2), &
                                                        grid%bc(i)%turn, nbase(pm))

        case (102, 105, 106) !> chimera, cut overlap: second ghost layer from its own donors
          call ghost_chimera(grid%blk, grid%bc(i), 2, obj_condensed(mat_of(pm)))

        case (200, 300, 301, 401:403) !> symmetry, wall and inlet faces: the second ghost follows the rule of the
                                      !>  first, on the same cell (ghost_rule): the second interior cell, mirrored
                                      !>  where the first ghost mirrors the first, or the injected state again;
                                      !>  on a wedge side face the cell turned by -/+ 2 delthe, the wedge after
                                      !>  the neighbouring one (the wedge is one cell in k)
          if (wedge_side(grid%bc(i))) then
            grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km)
            call turn_state(grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2), &
                            real(2*(2*fm-11), R8)*delthe, nbase(pm))
            return
          endif
          ip = im + guide(fm,1) ; jp = jm + guide(fm,2) ; kp = km + guide(fm,3)
          if (fm <= 2) then
            ic = im - mod(fm,2)
            normal = grid%blk(bm)%dir(1)%f(ic,jm,km)%N
          elseif (fm <= 4) then
            jc = jm - mod(fm,2)
            normal = grid%blk(bm)%dir(2)%f(im,jc,km)%N
          else
            kc = km - mod(fm,2)
            normal = grid%blk(bm)%dir(3)%f(im,jm,kc)%N
          endif
          velocity = grid%blk(bm)%cond_phase(pm)%prim(2:4,im,jm,km)
          veln     = dot_product(velocity,normal)
          rule     = ghost_rule(grid%bc(i), veln)
          if (rule == GHOST_INJECT) then
            grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg)
          else
            !> A copy where the particles leave: what the extrapolation below gives from a first ghost that copies
            !>  the first interior cell, and the face states do not depend on it there (zero slope between them)
            grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2) = grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ip,jp,kp)
            if (rule == GHOST_MIRROR) then
              velocity = grid%blk(bm)%cond_phase(pm)%prim(2:4,ip,jp,kp)
              grid%blk(bm)%cond_phase(pm)%prim(2:4,ig2,jg2,kg2) = velocity - 2._R8*dot_product(velocity,normal)*normal
              if (nbase(pm) == 12) grid%blk(bm)%cond_phase(pm)%prim(5:10,ig2,jg2,kg2) = &
                mirror_tensor_AG(grid%blk(bm)%cond_phase(pm)%prim(5:10,ip,jp,kp), normal)
            endif
          endif

        case default !> 2nd-order extrapolation: P(g2) = 3*P(g1) - 3*P(m) + P(m+1)
          ip = im + guide(fm,1) ; jp = jm + guide(fm,2) ; kp = km + guide(fm,3)
          grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig2,jg2,kg2) = &
            3d0 * grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ig,jg,kg) - &
            3d0 * grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),im,jm,km) + &
                  grid%blk(bm)%cond_phase(pm)%prim(1:ncond(pm),ip,jp,kp)

      end select


  end subroutine second_ghost_record


  !> A wedge side face: a 200 record on face 5 or 6 of an axisymmetric wedge (delthe /= 0: a 2-D mesh, one cell in k,
  !> every block the k = 0 plane turned about the x axis by delthe into the k = 1 plane, check_mesh_type). Its ghosts
  !> are the neighbouring wedges, the cell itself turned about the x axis by -/+ delthe (first layer) and -/+ 2 delthe
  !> (second), the turn that takes the plane k = 0 to k = 1 being +delthe: exact with or without swirl, where a mirror
  !> flips the azimuthal velocity and the shear P13, P23 (the swirl, which the wedge integrates for MK and IG; AG keeps
  !> it at zero, setup_freeze). For w = P13 = P23 = 0 on the wedge's mid-plane the two are the same ghost. A 200
  !> record on another face (the axis, face 3) or of another mesh mirrors (ghost_rule). The flux of a wedge side
  !> face is not built from these ghosts (wedge_flux).
  pure logical function wedge_side(bc)
    implicit none
    type(ICE_bc_type), intent(in) :: bc

    wedge_side = bc%type == 200 .and. bc%f >= 5 .and. delthe /= 0._R8

  end function wedge_side


  !> The state q mirrored about the plane of unit normal n, as a mirroring ghost is filled: the scalars kept, the
  !> velocity (slots 2:4) reflected, v - 2 (v.n) n, and the AG tensor (slots 5:10 when nb = 12) as M P M, M = I - 2 n n^T.
  pure subroutine mirror_state(q, n, nb)
    implicit none
    real(kind=R8),    intent(inout) :: q(:)
    real(kind=R8),    intent(in)    :: n(3)
    integer(kind=I4), intent(in)    :: nb
    real(kind=R8) :: veln

    veln   = dot_product(q(2:4), n)
    q(2:4) = q(2:4) - 2._R8*veln*n
    if (nb == 12) q(5:10) = mirror_tensor_AG(q(5:10), n)

  end subroutine mirror_state


  !> The rule of the ghosts of a symmetry, wall or inlet record, from the normal velocity veln of its cell:
  !> a 200 face off a wedge's k faces (those are turned, wedge_side) and a symmetry face (300) mirror; a
  !> dispersed-phase wall (301) mirrors unless the particles move out through it, and on face 3 always mirrors; an
  !> inlet copies the cell when they move out through it, mirrors it with a zero mass flux and injects otherwise.
  !> Both ghost layers take their rule from here, and nothing writes the cell between the two fills, so the two
  !> layers always follow the same rule.
  pure integer function ghost_rule(bc, veln)
    implicit none
    type(ICE_bc_type), intent(in) :: bc
    real(kind=R8),     intent(in) :: veln

    ghost_rule = GHOST_COPY
    select case (bc%type)
      case (200, 300)
        ghost_rule = GHOST_MIRROR
      case (301)
        if (veln*real(1-2*mod(bc%f,2))<=0._R8 .or. bc%f==3) ghost_rule = GHOST_MIRROR
      case (401:403)
        if (.not. (veln*real(1-2*mod(bc%f,2))>0._R8)) then
          ghost_rule = GHOST_INJECT
          if (bc%massflux == 0._R8) ghost_rule = GHOST_MIRROR
        endif
    end select

  end function ghost_rule


  !> The speed ratio of inlet record i (401, 403), U the gas speed it multiplies (401: the gas velocity along the inward
  !> normal, 403: the gas speed) and Tp the injection temperature: the one reader of the slot of kV for these codes. A
  !> record with an acceleration length (a 411 or 413, delta > 0, a NaN in that slot) takes the ratio a particle released
  !> at rest reaches over delta under the run's drag law in the gas of its cell (ICE_Lib_Injection), with its radius
  !> and the material density at Tp; where the gas does not enter (U <= 0 or not finite) it takes 1, counted. With U > 0
  !> and finite, a ratio that is not a positive finite number stops the run, naming the face and the family: -1 from
  !> injection_ratio, whose march met a step that is not a finite number >= 0 (a gas or particle state of the cell that
  !> is not finite, a correlation without drag).
  !> The record keeps its last ratio with the bits of every input (memo_key): while the gas of the cell keeps its bits
  !> (a coupler's gas is frozen over ICE's iterations of a cycle) the ratio is reused, bit for bit what the march would
  !> give again. Each record is filled by one thread per fill (compute_ghost), so the record's memo is its own.
  function speed_ratio(grid, i, U, Tp) result(kv)
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: i
    real(kind=R8),         intent(in)    :: U, Tp
    real(kind=R8)    :: kv, Tg, rho_p
    integer(kind=I4) :: b, ic, jc, kc
    integer(kind=I8) :: key(11)

    if (.not. (grid%bc(i)%delta > 0._R8)) then
      kv = grid%bc(i)%velocity
      return
    endif
    if (.not. (U > 0._R8 .and. ieee_is_finite(U))) then
      kv = 1._R8
      !$OMP ATOMIC UPDATE
      n_no_entry = n_no_entry + 1
      return
    endif

    b = grid%bc(i)%b ; ic = grid%bc(i)%i ; jc = grid%bc(i)%j ; kc = grid%bc(i)%k
    associate (gas => grid%blk(b)%gas_phase, bc => grid%bc(i))
      Tg    = gas%prim(5,ic,jc,kc)
      rho_p = mat_rho(obj_condensed(mat_of(bc%p)), Tp)
      key   = [transfer(U, 0_I8), transfer(gas%prim(1,ic,jc,kc), 0_I8), transfer(gas%mu(ic,jc,kc), 0_I8), &
               transfer(Tg, 0_I8), transfer(gas%gam(ic,jc,kc), 0_I8), transfer(gas%R(ic,jc,kc), 0_I8), &
               transfer(Tp, 0_I8), transfer(rho_p, 0_I8), transfer(bc%radius, 0_I8), transfer(bc%delta, 0_I8), &
               int(obj_time_scheme%dragSelect, I8)]
      if (bc%memo_set) then
        if (all(key == bc%memo_key)) then
          kv = bc%memo_ratio
          return
        endif
      endif
      kv = injection_ratio(U, bc%delta, bc%radius, rho_p, gas%prim(1,ic,jc,kc), &
                           gas%mu(ic,jc,kc), (gas%gam(ic,jc,kc)*gas%R(ic,jc,kc)*Tg)**0.5_R8, gas%gam(ic,jc,kc), Tp/Tg, &
                           obj_time_scheme%dragSelect)
      if (.not. (kv > 0._R8 .and. ieee_is_finite(kv))) then
        write(*,'(A,4(1X,I0),A,I0,A,I0,A,ES12.5,A,ES12.5,A,ES12.5,A,ES12.5)') '  [ICE::Lib_Ghost] the speed ratio over '// &
          'the acceleration length is not a positive finite number at block, cell', b, ic, jc, kc, ', face ', bc%f, &
          ', family ', bc%p, ': ', kv, ' (diameter ', 2._R8*bc%radius, ' m, delta ', bc%delta, ' m, U ', U
        flush(output_unit)
        error stop 1
      endif
      bc%memo_key   = key
      bc%memo_ratio = kv
      bc%memo_set   = .true.
    end associate

  end function speed_ratio


  !> The velocity of particles injected at `speed`: along the inward face normal for a direction given as
  !> `normal`, else along the angles, alpha in the x-y plane from x and beta out of it.
  pure function injected_velocity(speed, bc, inward) result(v)
    implicit none
    real(kind=R8),     intent(in) :: speed, inward(1:3)
    type(ICE_bc_type), intent(in) :: bc
    real(kind=R8) :: v(1:3)

    if (bc%normal_dir) then
      v = speed * inward
    else
      v(1) = speed * cos(bc%beta) * cos(bc%alpha)
      v(2) = speed * cos(bc%beta) * sin(bc%alpha)
      v(3) = speed * sin(bc%beta)
    endif

  end function injected_velocity


  !> Chimera ghost cell of layer g: conservative blend of the donor cells found by
  !> ATLAS BCB, cons(ghost) = sum_c w_c * cons(donor_c), as MOSE's Ghost_Chimera does.
  !> In the record loop the donors are interior cells, so this only reads interior data and is safe inside
  !> the OMP loops over bc entries; the donors of a 106 record may be ghosts of the owner's first layer, filled
  !> after that loop (cut_ghost).
  subroutine ghost_chimera(blk, bc, g, mat)
    implicit none
    type(ICE_block_type), intent(inout) :: blk(:)
    type(ICE_bc_type),    intent(in)    :: bc
    integer(kind=I4),     intent(in)    :: g
    type(condensed_phase_t), intent(in) :: mat
    integer(kind=I4) :: c, c1, c2, pm, nv, bs, is, js, ks, ig, jg, kg
    real(kind=R8)    :: consg(ncond_max)

    pm = bc%p
    nv = ncond(pm)
    if (g == 1) then
      c1 = 1          ; c2 = bc%ni(1)
    else
      c1 = bc%ni(1)+1 ; c2 = sum(bc%ni)
    endif

    consg = 0._R8
    do c = c1, c2
      bs = bc%donorID(c,1) ; is = bc%donorID(c,2) ; js = bc%donorID(c,3) ; ks = bc%donorID(c,4)
      consg(1:nv) = consg(1:nv) + bc%volume_fraction(c) * &
                    model_prim_2_cons(pm, blk(bs)%cond_phase(pm)%prim(1:nv,is,js,ks), mat)
    enddo

    ig = bc%i - g*guide(bc%f,1) ; jg = bc%j - g*guide(bc%f,2) ; kg = bc%k - g*guide(bc%f,3)
    blk(bc%b)%cond_phase(pm)%prim(1:nv,ig,jg,kg) = model_cons_2_prim(pm, consg(1:nv), mat)

  end subroutine ghost_chimera


  !> The range of local_bc_grp holding family p's records, or every record.
  subroutine family_range(grid, p, lo, hi)
    implicit none
    type(ICE_domain_type), intent(in) :: grid
    integer(kind=I4), intent(in), optional :: p
    integer(kind=I4), intent(out) :: lo, hi
    if (present(p)) then
      lo = grid%grp_first(p) ; hi = grid%grp_first(p+1) - 1
    else
      lo = 1 ; hi = grid%n_local_bc
    end if
  end subroutine family_range

end module ICE_Lib_Ghost
