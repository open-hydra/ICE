!> ICE's exchange with the solvers coupled to it: the only module a coupler needs.
!>
!> What crosses ICE's boundary goes by one of four routes, cell by cell:
!>
!>   gas state   gas -> ICE     set_gas            the gas that the drops of a cell see
!>                              set_gas_fraction   what a material finds in it: its vapour, or the oxidiser
!>   exchange    ICE -> gas     exchange_rate      what a family gives the gas, per unit time, over its last step
!>   removals    ICE -> gas     take_removed       what the burn-out removed from a cell at once: an amount
!>   births      any -> ICE     add_birth          a mass born at once in a family, for instance another solver's
!>                              add_birth_rate     a rate of births: new drops, of one diameter
!>   absorption  any -> ICE     add_absorption_rate  a rate of mass the drops of a cell take in: no new drops
!>   removal     ICE -> any     add_removal_rate     a rate of mass taken out of a cell: whole drops, at their state
!>
!> The three rates stay in force over every step of the family until clear_import_rates.
!>
!> Two calls at set-up, after ICE's own set-up and before its first step, declare where mass is born:
!>
!>   set_generation   a burning material generates a condensed mass, born as drops of another family
!>   birth_family     the family in which another solver's mass of a given material is born
!>
!> ICE's own generated mass takes the births route too (ICE_Mod_Sources), so a mass is born in the same way whoever
!> generates it.
!>
!> Units. Amounts are per unit volume (kg/m^3, kg/(m^2 s), J/m^3) and rates per unit volume and time. Energies are
!> ICE's: the energy e(T) of the material on ICE's datum, plus the kinetic energy, as the conservative state holds
!> them. A coupler whose gas measures energy from another datum adds its own offsets.
!>
!> A birth is described by a packet of six numbers: [mass, momentum (3), energy, number of drops] (birth_packet), an
!> absorbed mass by the first five (absorption_packet).
!>
!> A mesh with cut-overlap boundaries (codes 105, 106). The cells of the cut block inside the owner block are retired
!> (cut_class 2): they hold the owner's values and exchange nothing. Two face neighbours may step as one group: the
!> holder (holder_of gives itself) carries the group, the other member (holder_of gives the holder) holds the same
!> state. After a step exchange_rate and take_removed give, at the holder, the group's exchange per unit volume of the
!> group (cell_volume), and 0 at the other member and at a retired cell; what a coupler adds at the holder, per unit
!> volume of the group, goes to the group. Adding at a retired cell or at a group's other member stops ICE. On a mesh
!> without a cut every cell is its own holder, of class 0 and of its own volume.
module ICE_Mod_Exchange
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private

  public :: exchange_t
  public :: set_gas, set_gas_fraction, default_gas_fraction, exchange_rate, take_removed
  public :: set_generation, birth_family
  public :: birth_packet, add_birth, add_birth_rate
  public :: absorption_packet, add_absorption_rate, add_removal_rate, clear_import_rates
  public :: cut_class, holder_of, cell_volume, fold_groups

  !> What one family gives out of one cell: per unit volume and time for exchange_rate, per unit volume for
  !> take_removed. The drops lose mass by evaporating or burning. Part of it can be born again as drops of another
  !> family, the generated mass (the oxide of a burning metal, for instance); the gas receives the rest.
  type :: exchange_t
    real(R8) :: mass        = 0._R8   ! the mass the gas receives
    real(R8) :: momentum(3) = 0._R8   ! the momentum the gas receives: the drag, and the momentum of that mass
    real(R8) :: energy      = 0._R8   ! the energy the gas receives: the heat exchanged, and the energy of that mass
    real(R8) :: generated   = 0._R8   ! the mass born as drops of the generation family instead of reaching the gas
    real(R8) :: heat        = 0._R8   ! the heat of reaction of the mass that burns (see below)
  end type exchange_t
  ! heat: a gas made of one species adds it to its energy. A gas whose species carry their formation enthalpies
  ! already gains it from the change of species, and leaves it out.

contains

  ! ---------------------------------------------------------------------------------------------------------------
  ! Gas and ICE
  ! ---------------------------------------------------------------------------------------------------------------

  !> Sets the gas that the drops of cell (i,j,k) of block blk see: density rho [kg/m^3], velocity u [m/s], temperature
  !> T [K], gas constant R [J/(kg K)], ratio of specific heats gam, viscosity mu [Pa s] and thermal conductivity kappa
  !> [W/(m K)]. A coupler that owns the gas sets every cell before each ICE step. Writes only that cell.
  subroutine set_gas(blk, i, j, k, rho, u, T, R, gam, mu, kappa)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(inout) :: blk
    integer(I4),          intent(in)    :: i, j, k
    real(R8),             intent(in)    :: rho, u(3), T, R, gam, mu, kappa

    blk%gas_phase%prim(1,i,j,k)   = rho
    blk%gas_phase%prim(2:4,i,j,k) = u
    blk%gas_phase%prim(5,i,j,k)   = T
    blk%gas_phase%R(i,j,k)        = R
    blk%gas_phase%gam(i,j,k)      = gam
    blk%gas_phase%mu(i,j,k)       = mu
    blk%gas_phase%k(i,j,k)        = kappa

  end subroutine set_gas


  !> Sets what material m finds in the gas of cell (i,j,k) of block blk, x in [0, 1]:
  !>   an evaporating material   the mass fraction of its vapour; the surface evaporates while its own is above it
  !>   combustion = Beckstead    the effective oxidiser mole fraction, sum_s w_s X_s of the oxidisers s and their
  !>                             weights w_s (the coupling file's oxidiser lines); the drops burn at K-burn x
  !> Without this call the gas is dry (0) and pure oxidiser (1): ICE alone. A coupler whose gas holds the species sets
  !> every cell before each ICE step, for each such material; for any other material x is not read. Writes only that
  !> cell.
  subroutine set_gas_fraction(blk, m, i, j, k, x)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(inout) :: blk
    integer(I4),          intent(in)    :: m, i, j, k
    real(R8),             intent(in)    :: x

    if (.not. (x >= 0._R8 .and. x <= 1._R8)) &
      error stop '[ERROR ICE] set_gas_fraction: a fraction outside [0, 1] (or not a number)'
    blk%gas_phase%x(m,i,j,k) = x

  end subroutine set_gas_fraction


  !> What material m finds in the gas without set_gas_fraction: 1 for combustion = Beckstead, else 0.
  pure real(R8) function default_gas_fraction(m) result(x)
    use ICE_Config_Types_m, only: obj_condensed, COMB_BECKSTEAD
    integer(I4), intent(in) :: m
    x = merge(1._R8, 0._R8, obj_condensed(m)%combSelect == COMB_BECKSTEAD)
  end function default_gas_fraction


  !> What family p gives the gas from cell (i,j,k) of block blk, per unit volume and time, over its last step. With
  !> several stages the rates are weighted as the update weighs the stages, so over the step the gas receives exactly
  !> what the family lost. Read it after an ICE step, before the next one.
  pure function exchange_rate(blk, p, i, j, k) result(x)
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Global_m,         only: nbase
    type(ICE_block_type), intent(in) :: blk
    integer(I4),          intent(in) :: p, i, j, k
    type(exchange_t) :: x
    integer(I4) :: ie

    ! source is what the drops gain; gen_rate is the mass their burning generated, with its momentum and energy
    ie = nbase(p) - 1
    x%generated = blk%cond_phase(p)%gen_rate(1,i,j,k)
    x%mass      = - blk%cond_phase(p)%source(1,i,j,k)   - x%generated
    x%momentum  = - blk%cond_phase(p)%source(2:4,i,j,k) - blk%cond_phase(p)%gen_rate(2:4,i,j,k)
    x%energy    = - blk%cond_phase(p)%source(ie,i,j,k)  - blk%cond_phase(p)%gen_rate(5,i,j,k)
    x%heat      =   blk%cond_phase(p)%heat(i,j,k)

  end function exchange_rate


  !> What the burn-out removed from cell (i,j,k) of family p since the coupler last took it, per unit volume. It is an
  !> amount, not a rate: a time-accurate run removes the last drops of a cell at once, at the end of a step (see
  !> burnout_switch). The cell's record is emptied. Writes only that cell.
  subroutine take_removed(blk, p, i, j, k, x)
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Global_m,         only: mat_of
    use ICE_Config_Types_m,   only: obj_condensed
    type(ICE_block_type), intent(inout) :: blk
    integer(I4),          intent(in)    :: p, i, j, k
    type(exchange_t),     intent(out)   :: x

    x%mass      = blk%cond_phase(p)%removed(1,i,j,k)
    x%momentum  = blk%cond_phase(p)%removed(2:4,i,j,k)
    x%energy    = blk%cond_phase(p)%removed(5,i,j,k)
    x%generated = blk%cond_phase(p)%removed(6,i,j,k)
    ! all of the removed drops burn
    x%heat      = obj_condensed(mat_of(p))%qComb*(x%mass + x%generated)
    blk%cond_phase(p)%removed(:,i,j,k) = 0._R8

  end subroutine take_removed


  ! ---------------------------------------------------------------------------------------------------------------
  ! Births
  ! ---------------------------------------------------------------------------------------------------------------

  !> Declares that material m generates nu kilograms of the material named `generated` for each kilogram it burns.
  !> The generated mass is born as drops of that material's family (birth_family), with the velocity and temperature
  !> of the burning drops, each drop with m's diameter d-gen. ICE running alone generates
  !> nothing: a coupler that knows the reaction (from the products file ATLAS writes) declares it. why is empty when
  !> the declaration is taken, else it says why it is not, and nothing is set.
  subroutine set_generation(m, generated, nu, why)
    use ICE_Config_Types_m, only: obj_condensed
    integer(I4),                   intent(in)  :: m
    character(len=*),              intent(in)  :: generated
    real(R8),                      intent(in)  :: nu
    character(len=:), allocatable, intent(out) :: why
    integer(I4) :: p

    why = ''
    if (obj_condensed(m)%combSelect == 0) then
      why = trim(obj_condensed(m)%name)//' does not burn, so it generates nothing'
      return
    endif
    if (.not. nu > 0._R8) then
      why = 'the mass generated per kilogram burnt must be positive'
      return
    endif
    if (.not. obj_condensed(m)%dGen > 0._R8) then
      why = trim(obj_condensed(m)%name)//' has no d-gen, the diameter each generated drop is born with: give it in '// &
            '[ICE-Combustion] of input.ini, or in the phase file'
      return
    endif
    p = birth_family(generated, why)
    if (p == 0) return
    obj_condensed(m)%genFam = p
    obj_condensed(m)%nuGen  = nu

  end subroutine set_generation


  !> The family in which a mass of the material called `name` is born, or 0 when there is none. why is empty when
  !> there is one, else it says why not. A birth adds mass and a number of drops of one diameter, so the family must
  !> use the MK closure; its material must neither evaporate nor burn; and it must be the material's only family, or
  !> the birth would not know which one to go to.
  function birth_family(name, why) result(p)
    use ICE_Global_m,       only: ngroups, mat_of
    use ICE_Config_Types_m, only: obj_condensed, obj_time_scheme
    character(len=*),              intent(in)  :: name
    character(len=:), allocatable, intent(out) :: why
    integer(I4) :: p
    integer(I4) :: m, q, n

    p   = 0
    why = ''
    m = 0
    do q = 1, size(obj_condensed)
      if (trim(obj_condensed(q)%name) == trim(name)) m = q
    enddo
    if (m == 0) then
      why = trim(name)//' is not a material of ICE''s phase'
      return
    endif
    n = 0
    do q = 1, ngroups
      if (mat_of(q) /= m) cycle
      n = n + 1
      p = q
    enddo
    if (n /= 1) then
      p = 0
      why = trim(name)//' has no family in ICE'
      if (n > 1) why = trim(name)//' has several families in ICE, and a birth goes to one: give it one population'
      return
    endif
    if (trim(obj_time_scheme%model(p)) /= 'MK') then
      why = 'the family of '//trim(name)//' uses the '//trim(obj_time_scheme%model(p))//' closure: a birth adds '// &
            'drops of one diameter, which needs closure = MK'
      p = 0
    elseif (obj_condensed(m)%evapSelect > 0 .or. obj_condensed(m)%combSelect > 0) then
      why = trim(name)//' evaporates or burns, and a mass born in ICE does neither'
      p = 0
    endif

  end function birth_family


  !> The packet of a mass m born in family p with velocity u [m/s] at temperature T [K], every drop with diameter d [m]:
  !> [m, m u, m (e(T) + |u|^2/2), number of drops], with e and the density of the family's material. m is an amount
  !> [kg/m^3] or a rate [kg/(m^3 s)], and the packet is the same.
  pure function birth_packet(p, m, u, T, d) result(pk)
    use ICE_Parameters_m,   only: pi
    use ICE_Global_m,       only: mat_of
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Lib_Properties, only: mat_rho
    integer(I4), intent(in) :: p
    real(R8),    intent(in) :: m, u(3), T, d
    real(R8) :: pk(6)

    pk(1:5) = absorption_packet(p, m, u, T)
    pk(6)   = m/(pi/6._R8*mat_rho(obj_condensed(mat_of(p)), T)*d**3)

  end function birth_packet


  !> The packet of a mass m that family p absorbs, arriving with velocity u [m/s] at temperature T [K]:
  !> [m, m u, m (e(T) + |u|^2/2)], with e of the family's material on ICE's datum.
  pure function absorption_packet(p, m, u, T) result(pk)
    use ICE_Global_m,       only: mat_of
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Lib_Properties, only: mat_e, mat_cp_const
    integer(I4), intent(in) :: p
    real(R8),    intent(in) :: m, u(3), T
    real(R8) :: pk(5), e

    if (obj_condensed(mat_of(p))%cs_varies) then
      e = mat_e(obj_condensed(mat_of(p)), T)
    else
      e = mat_cp_const(obj_condensed(mat_of(p)))*T
    endif
    pk(1)   = m
    pk(2:4) = m*u
    pk(5)   = m*(e + 0.5_R8*dot_product(u, u))

  end function absorption_packet


  !> A mass born at once in cell (i,j,k) of family p: the packet pk, an amount per unit volume, added to the cell's
  !> conservative state. Writes only that cell.
  subroutine add_birth(blk, p, i, j, k, pk)
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Global_m,         only: ncond, nbase, mat_of
    use ICE_Config_Types_m,   only: obj_condensed
    use ICE_Lib_Model,        only: model_prim_2_cons, model_cons_2_prim
    type(ICE_block_type), intent(inout) :: blk
    integer(I4),          intent(in)    :: p, i, j, k
    real(R8),             intent(in)    :: pk(6)
    real(R8) :: c(ncond(p))
    integer(I4) :: m(3)

    call cut_refuse(blk, p, i, j, k, 'add_birth')
    c = model_prim_2_cons(p, blk%cond_phase(p)%prim(:,i,j,k), obj_condensed(mat_of(p)))
    c(1:4)        = c(1:4)        + pk(1:4)
    c(nbase(p)-1) = c(nbase(p)-1) + pk(5)
    c(nbase(p))   = c(nbase(p))   + pk(6)
    blk%cond_phase(p)%prim(:,i,j,k) = model_cons_2_prim(p, c, obj_condensed(mat_of(p)))
    if (mate(blk, i, j, k, m)) blk%cond_phase(p)%prim(:,m(1),m(2),m(3)) = blk%cond_phase(p)%prim(:,i,j,k)

  end subroutine add_birth


  !> Adds the packet pk (birth_packet), a rate per unit volume and time, to the births in force in cell (i,j,k) of
  !> family p. Call clear_import_rates once first. Writes only that cell.
  subroutine add_birth_rate(blk, p, i, j, k, pk)
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Global_m,         only: ncond, nbase
    type(ICE_block_type), intent(inout) :: blk
    integer(I4),          intent(in)    :: p, i, j, k
    real(R8),             intent(in)    :: pk(6)
    real(R8) :: r(ncond(p))
    integer(I4) :: m(3)

    call cut_refuse(blk, p, i, j, k, 'add_birth_rate')
    call need_imports(blk, p, 'add_birth_rate')
    r = 0._R8
    r(1:4)        = pk(1:4)
    r(nbase(p)-1) = pk(5)
    r(nbase(p))   = pk(6)
    blk%cond_phase(p)%imports(:,i,j,k) = blk%cond_phase(p)%imports(:,i,j,k) + r
    if (mate(blk, i, j, k, m)) blk%cond_phase(p)%imports(:,m(1),m(2),m(3)) = blk%cond_phase(p)%imports(:,i,j,k)

  end subroutine add_birth_rate


  !> Adds the packet pk (absorption_packet), a rate per unit volume and time, to the mass the drops of cell (i,j,k) of
  !> family p take in: their mass, momentum and energy grow, their number does not. The mass arrives with one velocity,
  !> so a closure with velocity moments (IG, AG) gains its m u u too. why is empty when it is taken, else it says why
  !> not, and nothing is added. Call clear_import_rates once first. Writes only that cell.
  subroutine add_absorption_rate(blk, p, i, j, k, pk, why)
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Global_m,         only: ncond, nbase, solid_of, rho_empty
    use ICE_Config_Types_m,   only: obj_time_scheme
    type(ICE_block_type),          intent(inout) :: blk
    integer(I4),                   intent(in)    :: p, i, j, k
    real(R8),                      intent(in)    :: pk(5)
    character(len=:), allocatable, intent(out)   :: why
    real(R8) :: u(3), r(ncond(p))
    integer(I4) :: m(3)

    call cut_refuse(blk, p, i, j, k, 'add_absorption_rate')
    why = ''
    if (.not. pk(1) > 0._R8) then
      why = 'the mass absorbed must be positive'
    elseif (solid_of(p)) then
      why = 'the family solidifies: an absorbed mass would change its solid fraction'
    elseif (.not. blk%cond_phase(p)%prim(1,i,j,k) > rho_empty) then
      why = 'the cell holds no drops to take the mass in'
    endif
    if (len(why) > 0) return
    call need_imports(blk, p, 'add_absorption_rate')
    u = pk(2:4)/pk(1)
    r = 0._R8
    r(1:4)        = pk(1:4)
    r(nbase(p)-1) = pk(5)
    select case (trim(obj_time_scheme%model(p)))
    case ('IG'); r(5)    = pk(1)*dot_product(u, u)
    case ('AG'); r(5:10) = pk(1)*[u(1)*u, u(2)*u(2:3), u(3)*u(3)]
    end select
    blk%cond_phase(p)%imports(:,i,j,k) = blk%cond_phase(p)%imports(:,i,j,k) + r
    if (mate(blk, i, j, k, m)) blk%cond_phase(p)%imports(:,m(1),m(2),m(3)) = blk%cond_phase(p)%imports(:,i,j,k)

  end subroutine add_absorption_rate


  !> Takes a mass m, a rate per unit volume and time, out of cell (i,j,k) of family p: whole drops at the cell's
  !> state, so every slot of the conservative state loses the same fraction and the drops left keep their diameter,
  !> velocity and temperature. taken is what leaves, as a birth packet [mass, momentum (3), energy, number], for the
  !> coupler to hand on. The rate is fixed over the steps it stays in force: ICE steps a cell no further than empties
  !> it, and the coupler keeps the rate times the time it stays in force below what the cell holds. why is empty when
  !> it is taken, else it says why not, and nothing is taken. Call clear_import_rates once first. Writes only that cell.
  subroutine add_removal_rate(blk, p, i, j, k, m, taken, why)
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Global_m,         only: ncond, nbase, mat_of, rho_empty
    use ICE_Config_Types_m,   only: obj_condensed
    use ICE_Lib_Model,        only: model_prim_2_cons
    type(ICE_block_type),          intent(inout) :: blk
    integer(I4),                   intent(in)    :: p, i, j, k
    real(R8),                      intent(in)    :: m
    real(R8),                      intent(out)   :: taken(6)
    character(len=:), allocatable, intent(out)   :: why
    real(R8) :: c(ncond(p))
    integer(I4) :: mm(3)

    call cut_refuse(blk, p, i, j, k, 'add_removal_rate')
    taken = 0._R8
    why   = ''
    if (.not. m > 0._R8) then
      why = 'the mass removed must be positive'
    elseif (.not. blk%cond_phase(p)%prim(1,i,j,k) > rho_empty) then
      why = 'the cell holds no drops to remove'
    endif
    if (len(why) > 0) return
    call need_imports(blk, p, 'add_removal_rate')
    c = model_prim_2_cons(p, blk%cond_phase(p)%prim(:,i,j,k), obj_condensed(mat_of(p)))*(m/blk%cond_phase(p)%prim(1,i,j,k))
    blk%cond_phase(p)%imports(:,i,j,k) = blk%cond_phase(p)%imports(:,i,j,k) - c
    if (mate(blk, i, j, k, mm)) blk%cond_phase(p)%imports(:,mm(1),mm(2),mm(3)) = blk%cond_phase(p)%imports(:,i,j,k)
    taken = [c(1:4), c(nbase(p)-1), c(nbase(p))]

  end subroutine add_removal_rate


  !> Clears the births, absorptions and removals in force in every cell of family p on this rank. Outside parallel
  !> regions.
  subroutine clear_import_rates(grid, p)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Global_m,         only: ncond
    use ICE_Mod_MPI,          only: is_local_block
    type(ICE_domain_type), intent(inout) :: grid
    integer(I4),           intent(in)    :: p
    integer(I4) :: b

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      if (.not. allocated(grid%blk(b)%cond_phase(p)%imports)) &
        allocate(grid%blk(b)%cond_phase(p)%imports(ncond(p), grid%blk(b)%dim(1), grid%blk(b)%dim(2), &
                                                   grid%blk(b)%dim(3)))
      grid%blk(b)%cond_phase(p)%imports = 0._R8
    enddo

  end subroutine clear_import_rates


  ! ---------------------------------------------------------------------------------------------------------------
  ! Cut-overlap meshes
  ! ---------------------------------------------------------------------------------------------------------------

  !> The class of cell (i,j,k) of block blk on a mesh with cut-overlap boundaries: 0 an active cell, 1 a cut cell, 2
  !> a retired cell; 0 on a mesh without a cut.
  pure integer(I4) function cut_class(blk, i, j, k)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(in) :: blk
    integer(I4),          intent(in) :: i, j, k
    cut_class = 0
    if (allocated(blk%cut_cls)) cut_class = blk%cut_cls(i,j,k)
  end function cut_class


  !> The cell (ih,jh,kh) of blk that holds the group of cell (i,j,k): the cell itself outside a group, and on a mesh
  !> without a cut; 0 0 0 for a retired cell.
  pure subroutine holder_of(blk, i, j, k, ih, jh, kh)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(in)  :: blk
    integer(I4),          intent(in)  :: i, j, k
    integer(I4),          intent(out) :: ih, jh, kh
    ih = i ; jh = j ; kh = k
    if (.not. allocated(blk%cut_cls)) return
    ih = blk%cut_hold(1,i,j,k) ; jh = blk%cut_hold(2,i,j,k) ; kh = blk%cut_hold(3,i,j,k)
  end subroutine holder_of


  !> The volume a coupler's per-unit-volume amounts at cell (i,j,k) of blk refer to: the group's at its holder, the
  !> cell's own elsewhere (the open part of a cut cell).
  pure real(R8) function cell_volume(blk, i, j, k)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(in) :: blk
    integer(I4),          intent(in) :: i, j, k
    cell_volume = blk%vol(i,j,k)
    if (.not. allocated(blk%cut_cls)) return
    if (blk%cut_mate(1,i,j,k) /= 0 .and. all(blk%cut_hold(:,i,j,k) == [i, j, k])) cell_volume = blk%cut_vgrp(i,j,k)
  end function cell_volume


  !> At the end of a step on a mesh with cut-overlap boundaries: each group's source, heat and generated mass go to its
  !> holder, per unit volume of the group, and its other member's are 0 (a retired cell's are 0 already; what the
  !> burn-out removed is folded where it is recorded, burnout_switch; gen_due is 0 after gen_birth). Written
  !> h + w (m - h), w the other member's share of the group's volume: the holder's value is kept bit for bit when the
  !> two members hold the same. Outside parallel regions.
  subroutine fold_groups(grid)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Global_m,         only: ngroups
    type(ICE_domain_type), intent(inout) :: grid
    integer(I4) :: p, g, hb, hi, hj, hk, mb, mi, mj, mk
    real(R8)    :: w

    if (.not. allocated(grid%cut)) return
    do p = 1, ngroups
      do g = 1, grid%cut%ngroup
        hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
        hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
        mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
        mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
        w = grid%blk(mb)%vol(mi,mj,mk)/grid%cut%grp_vol(g)
        call fold1(grid%blk(hb)%cond_phase(p)%source(:,hi,hj,hk), grid%blk(mb)%cond_phase(p)%source(:,mi,mj,mk))
        call fold0(grid%blk(hb)%cond_phase(p)%heat(hi,hj,hk), grid%blk(mb)%cond_phase(p)%heat(mi,mj,mk))
        if (allocated(grid%blk(hb)%cond_phase(p)%gen_rate)) &
          call fold1(grid%blk(hb)%cond_phase(p)%gen_rate(:,hi,hj,hk), &
                     grid%blk(mb)%cond_phase(p)%gen_rate(:,mi,mj,mk))
      enddo
    enddo

  contains

    subroutine fold1(a, b)
      real(R8), intent(inout) :: a(:), b(:)
      a = a + w*(b - a)
      b = 0._R8
    end subroutine fold1

    subroutine fold0(a, b)
      real(R8), intent(inout) :: a, b
      a = a + w*(b - a)
      b = 0._R8
    end subroutine fold0

  end subroutine fold_groups


  !> Stops a setter called on a retired cell or on the other member of a group
  subroutine cut_refuse(blk, p, i, j, k, who)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(in) :: blk
    integer(I4),          intent(in) :: p, i, j, k
    character(len=*),     intent(in) :: who
    character(len=:), allocatable :: reason
    character(len=64) :: hold

    if (.not. allocated(blk%cut_cls)) return
    if (blk%cut_cls(i,j,k) == 2) then
      reason = 'a retired cell of a cut overlap: it holds the owner block' // achar(39) // 's values'
    else if (any(blk%cut_hold(:,i,j,k) /= [i, j, k])) then
      write(hold, '(I0,3(1X,I0))') blk%ib, blk%cut_hold(:,i,j,k)
      reason = 'a member of the group held by cell (' // trim(hold) // '): write to the holder'
    else
      return
    end if
    write(*,'(A,I0,A,I0,A,3(1X,I0),A)') ' [ERROR] [ICE::' // who // '] family ', p, ', block ', blk%ib, ', cell', &
      i, j, k, ': ' // reason
    error stop 1

  end subroutine cut_refuse


  !> The other member (m) of the group that holder cell (i,j,k) of blk holds: false when the cell holds none
  logical function mate(blk, i, j, k, m)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(in)  :: blk
    integer(I4),          intent(in)  :: i, j, k
    integer(I4),          intent(out) :: m(3)
    m = 0
    mate = .false.
    if (.not. allocated(blk%cut_cls)) return
    m = blk%cut_mate(:,i,j,k)
    mate = m(1) /= 0
  end function mate


  !> Stops a setter called before clear_import_rates.
  subroutine need_imports(blk, p, who)
    use ICE_Advanced_Types_m, only: ICE_block_type
    type(ICE_block_type), intent(in) :: blk
    integer(I4),          intent(in) :: p
    character(len=*),     intent(in) :: who

    if (allocated(blk%cond_phase(p)%imports)) return
    write(*,'(A,I0,A)') ' [ERROR] [ICE::'//who//'] family ', p, ': call clear_import_rates first'
    error stop 1

  end subroutine need_imports

end module ICE_Mod_Exchange
