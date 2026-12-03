!>@brief The constants of the condensed materials: what they are, and where each value comes from.
!> A constant of a material comes from input.ini, in the section of its group ([ICE-Phase], [ICE-Evaporation],
!> [ICE-Combustion], [ICE-Solidification]), or from the material's line of INPUT/<prefix>phase.txt, as key=value.
!>   input.ini   one value per material; - leaves the material's value to ATLAS; 0 is a value.
!>   phase file  0 or absent is "not given".
!> input.ini wins; a constant that both give is reported by a warning. Whether a constant that neither gives is needed
!> depends on the material's models: Setup_Materials asks for it (require).
module ICE_Material_Constants
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  private
  public :: Register_Constants, Resolve_Constants, Print_Constants
  public :: constant_source, constant_key, constant_section, material_label, phase_file, removed_constant

  !> Where the value of a constant comes from
  integer, parameter, public :: FROM_NONE = 0, FROM_INI = 1, FROM_PHASE = 2

  !> The constants
  integer, parameter, public :: C_RHO = 1, C_CP = 2, C_EMISS = 3, C_LV = 4, C_KLIQ = 5, C_MULIQ = 6,               &
                                C_MV = 7, C_CPV = 8, C_TBOIL = 9, C_PBOIL = 10, C_LE = 11, C_ALPHAE = 12,          &
                                C_QCOMB = 13, C_TBURN = 14, C_KBURN = 15, C_NBURN = 16, C_BETA = 17,               &
                                C_TIGN = 18, C_DSTOP = 19, C_DBURN = 20, C_DGEN = 21,                              &
                                C_TMELT = 22, C_HFUS = 23, C_CPSOL = 24, C_TNUC = 25
  integer, parameter, public :: NCONST = 25

  type :: constant_t
    character(len=20) :: key   = ''
    character(len=16) :: group = ''         ! the section of input.ini, without the code's name
    character(len=12) :: rule  = ''         ! the values allowed, in the registry's terms
  end type constant_t

  type(constant_t)     :: table(NCONST)
  integer,  allocatable :: source(:,:)      ! (constant, material): FROM_NONE, FROM_INI or FROM_PHASE
  real(R8), allocatable :: values(:,:)      ! (constant, material): the value, where there is one

  !> The other name of boiling-temperature in input.ini, the one IGLOO also reads
  character(len=*), parameter :: tboil_alias = 'Tboil'

contains

  !> The constants into the registry, under the section of their group.
  subroutine Register_Constants()
    use ICE_Input_Registry, only: reg

    call define(C_RHO,    'Phase', 'density', '> 0', 'Density of the condensed material [kg/m^3]; required without a '// &
                'property table; with one it may be left out, and if given it must equal the table''s constant density')
    call define(C_CP,     'Phase', 'specific-heat', '> 0', 'Specific heat of the condensed material [J/(kg K)]; '// &
                'required without a property table; with one it may be left out, and if given it must equal the '// &
                'table''s constant cp')
    call define(C_EMISS,  'Phase', 'emissivity', '>= 0', 'Surface emissivity of the grey-body exchange with the local '// &
                'gas temperature; not given or 0: no radiation; above 1 it is cut to 1 with a warning; it replaces an '// &
                'Emissivity column')
    call define(C_LV,     'Phase', 'latent-heat', '> 0', 'Latent heat of vaporisation [J/kg]: the energy sink of the '// &
                'evaporation and, without a Psat column, the slope of the Clausius-Clapeyron curve; required by '// &
                'evaporation and by combustion = direct, unless the property table has an Lv column (refused beside it)')
    call define(C_KLIQ,   'Phase', 'k-liq', '> 0', 'Conductivity of the liquid [W/(m K)]; required by '// &
                'liquid-conduction = P2T unless the property table has a Conductivity column, which it replaces')
    call define(C_MULIQ,  'Phase', 'mu-liq', '> 0', 'Viscosity of the liquid [Pa s]; required by '// &
                'liquid-conduction = P2T unless the property table has a Viscosity column, which it replaces')

    call define(C_MV,     'Evaporation', 'vapour-molar-mass', '> 0', 'Molar mass of the vapour [kg/kmol]; required by '// &
                'evaporation unless the property table has an Mv column (refused beside it)')
    call define(C_CPV,    'Evaporation', 'vapour-specific-heat', '>= 0', 'Specific heat of the vapour [J/(kg K)], 0 for '// &
                'the gas cp; required by evaporation unless the property table has a Cpv column, which it replaces')
    call define(C_TBOIL,  'Evaporation', 'boiling-temperature', '> 0', 'Boiling temperature at boiling-pressure [K], '// &
                'the anchor of the Clausius-Clapeyron curve; with a Psat column it must lie in [Tmin, Tmax-1] of the '// &
                'table, where the column must give boiling-pressure within a factor 2; required by evaporation')
    call reg%add_material(constant_section(C_TBOIL), tboil_alias, 'Alias of boiling-temperature; give one or the other', '> 0')
    call define(C_PBOIL,  'Evaporation', 'boiling-pressure', '> 0', 'Pressure at which boiling-temperature is given '// &
                '[Pa]; not given: 101325')
    call define(C_LE,     'Evaporation', 'lewis-number', '> 0', 'Lewis number of the vapour in the gas, '// &
                'Le = k/(rho cp D); required by evaporation')
    call define(C_ALPHAE, 'Evaporation', 'alpha-e', '> 0', 'Evaporation (accommodation) coefficient; required by '// &
                'evaporation-interface = LK')

    call define(C_QCOMB,  'Combustion', 'q-comb', '>= 0', 'Heat of reaction per kg burnt [J/kg]; required by both models')
    call define(C_TBURN,  'Combustion', 'T-burn', '> 0', 'Burning temperature [K]; required by combustion = direct')
    call define(C_KBURN,  'Combustion', 'K-burn', '> 0', 'Burn-rate coefficient of the d^n law in pure oxidiser, X = 1 '// &
                '[m^n-burn/s]; required by combustion = Beckstead')
    call define(C_NBURN,  'Combustion', 'n-burn', 'in (0, 3)', 'Diameter exponent of the d^n law; required by '// &
                'combustion = Beckstead')
    call define(C_BETA,   'Combustion', 'beta-part', 'in [0, 1]', 'Share of q-comb kept by the drop; required by '// &
                'combustion = Beckstead')
    call define(C_TIGN,   'Combustion', 'T-ign', '> 0', 'Ignition temperature [K]; required by combustion = Beckstead')
    call define(C_DSTOP,  'Combustion', 'd-stop', '>= 0', 'Diameter of the inert residue, where the burning stops [m]; '// &
                'not given or 0: the drop burns out')
    call define(C_DBURN,  'Combustion', 'd-burnout', '>= 0', 'Diameter at which a burning drop without residue is '// &
                'removed [m]; not given or 0: a drop mass of 1e-20 kg')
    call define(C_DGEN,   'Combustion', 'd-gen', '> 0', 'Diameter of the drops a burning material generates [m]; '// &
                'required when a coupler declares the generated mass')

    call define(C_TMELT,  'Solidification', 'T-melt', '> 0', 'Melting temperature [K]; required by solidification = on')
    call define(C_HFUS,   'Solidification', 'h-fus', '> 0', 'Heat of fusion [J/kg]; required by solidification = on')
    call define(C_CPSOL,  'Solidification', 'cp-solid', '> 0', 'Specific heat of the solid [J/(kg K)]; required by '// &
                'solidification = on')
    call define(C_TNUC,   'Solidification', 'T-nuc', '>= 0', 'Nucleation temperature of the supercooled liquid [K], '// &
                'below T-melt; not given or 0: 0.8 T-melt')

  contains

    subroutine define(c, group, key, rule, desc)
      integer,          intent(in) :: c
      character(len=*), intent(in) :: group, key, rule, desc
      table(c) = constant_t(key=key, group=group, rule=rule)
      call reg%add_material(constant_section(c), key, desc//'; one value per material', rule)
    end subroutine define

  end subroutine Register_Constants


  !> Every constant of every material, from input.ini or from its line of the phase file (lines: the text after the
  !> name and the groups; none without a phase file), into obj_condensed.
  subroutine Resolve_Constants(lines)
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Mod_MPI,        only: mpi_is_root
    character(len=*), intent(in) :: lines(:)
    real(R8) :: ini(size(obj_condensed)), atlas(NCONST, size(obj_condensed))
    logical  :: given(size(obj_condensed))
    character(len=:), allocatable :: name
    integer :: c, m, nmat

    nmat = size(obj_condensed)
    if (allocated(source)) deallocate(source)
    if (allocated(values)) deallocate(values)
    allocate(source(NCONST, nmat), values(NCONST, nmat)); source = FROM_NONE; values = 0._R8

    atlas = 0._R8
    do m = 1, min(nmat, size(lines))
      call read_line(m, trim(lines(m)), atlas(:,m))
    enddo

    do c = 1, NCONST
      call read_ini(c, ini, given, name)
      do m = 1, nmat
        if (given(m)) then
          source(c,m) = FROM_INI
          values(c,m) = ini(m)
          if (atlas(c,m) /= 0._R8 .and. mpi_is_root) write(*,'(A)') ' [WARNING] [ICE::Material_Constants] '// &
            'material '//itoa(m)//' ('//trim(obj_condensed(m)%name)//'): '//name//' is given by input.ini, ['// &
            constant_section(c)//'] '//rtoa(ini(m))//', and by '//phase_file()//', '//rtoa(atlas(c,m))// &
            ': the value of input.ini is used'
        elseif (atlas(c,m) /= 0._R8) then
          source(c,m) = FROM_PHASE
          values(c,m) = atlas(c,m)
        endif
        if (source(c,m) /= FROM_NONE) call assign(obj_condensed(m), c, values(c,m))
      enddo
    enddo

  end subroutine Resolve_Constants


  !> The values input.ini gives for constant c (given: false for - and for an absent key) and the name it uses. The
  !> registry has checked each value (Validate_Registry); their number is checked here.
  subroutine read_ini(c, x, given, name)
    use ICE_Input_Registry, only: param_text
    use ICE_Fields_m,       only: next_field, count_fields, read_real
    integer,                       intent(in)  :: c
    real(R8),                      intent(out) :: x(:)
    logical,                       intent(out) :: given(:)
    character(len=:), allocatable, intent(out) :: name
    character(len=:), allocatable :: text, alias
    character(len=256) :: field
    integer :: m, k, kn

    x = 0._R8; given = .false.
    name = constant_key(c)
    text = param_text(constant_section(c), name)
    if (c == C_TBOIL) then
      alias = param_text(constant_section(c), tboil_alias)
      if (len(alias) > 0) then
        if (len(text) > 0) call refuse('['//constant_section(c)//']: give '//name//' or its alias '//tboil_alias// &
                                       ', not both')
        name = tboil_alias; text = alias
      endif
    endif
    if (len(text) == 0) return
    if (count_fields(text) /= size(x)) call refuse('['//constant_section(c)//'] '//name//' carries '// &
      itoa(count_fields(text))//' values for '//itoa(size(x))//' material(s): give one value per material (- leaves '// &
      'one to the phase file or the property table)')
    k = 1
    do m = 1, size(x)
      call next_field(text, k, field, kn); k = kn
      if (trim(field) /= '-') call read_real(field, x(m), given(m))
    enddo
  end subroutine read_ini


  !> The constants on the line of material m, as key=value; 0 is "not given". A word that selects a model, a key that
  !> is no constant, one given twice and a value out of its range stop the run. breakup=<model> is ignored with a
  !> warning: ICE has no breakup model (IGLOO has).
  subroutine read_line(m, line, x)
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Input_Registry, only: Check_Rule
    use ICE_Fields_m,       only: next_field, read_real
    use ICE_Mod_MPI,        only: mpi_is_root
    integer,          intent(in)    :: m
    character(len=*), intent(in)    :: line
    real(R8),         intent(inout) :: x(NCONST)
    character(len=256)  :: tok
    character(len=1024) :: out
    character(len=:), allocatable :: key, value
    integer :: k, kn, e, c
    logical :: ok, seen(NCONST)

    seen = .false.
    k = 1
    do
      call next_field(line, k, tok, kn); k = kn
      if (len_trim(tok) == 0) exit
      e = index(tok, '=')
      if (e < 2) call refuse(material_label(m)//': "'//trim(tok)//'" is not a key=value pair')
      key   = tok(:e-1)
      value = trim(tok(e+1:))
      select case (key)
      case ('evaporation', 'liquid-conduction', 'boiling', 'combustion', 'solidification')
        call refuse(material_label(m)//': '//trim(tok)//': the phase file holds constants only; give the model in '// &
                    'input.ini, [ICE-Physics] '//key//', one word per material')
      case ('interface')
        call refuse(material_label(m)//': '//trim(tok)//': the phase file holds constants only; give the model in '// &
                    'input.ini, [ICE-Physics] evaporation-interface, one word per material')
      case ('carry')
        call refuse(material_label(m)//': carry='//value//' names a material a burning drop carries, which ICE '// &
                    'does not model (IGLOO does): remove it')
      case ('breakup')
        if (mpi_is_root) write(*,'(A)') ' [WARNING] [ICE::Material_Constants] '//material_label(m)//': breakup='// &
          value//' is ignored: ICE has no breakup model (IGLOO has)'
        cycle
      case ('vapour-mass-fraction', 'X-eff')
        call refuse(material_label(m)//': '//key//' '//removed_constant(key))
      case ('density', 'specific-heat')
        call refuse(material_label(m)//': '//key//' is no constant of the phase file: ATLAS gives it in the '// &
                    'property table; without a table give it in ['//constant_section(C_RHO)//']')
      end select
      do c = 1, NCONST
        if (trim(table(c)%key) == key) exit
      enddo
      if (c > NCONST) call refuse(material_label(m)//': unknown constant "'//key//'"; the constants are '//key_list())
      if (seen(c)) call refuse(material_label(m)//': '//key//' is given twice')
      seen(c) = .true.
      call read_real(value, x(c), ok)
      if (.not. ok) call refuse(material_label(m)//': '//key//'='//value//' is not a finite real number')
      if (x(c) == 0._R8) cycle
      out = ''
      call Check_Rule(key, x(c), trim(table(c)%rule), out)
      if (len_trim(out) > 0) call refuse(material_label(m)//': '//trim(tok)//': '//key//' must be '// &
                                         trim(table(c)%rule)//' (0: not given)')
    enddo
  end subroutine read_line


  subroutine assign(mat, c, x)
    use ICE_Config_Types_m, only: condensed_phase_t
    type(condensed_phase_t), intent(inout) :: mat
    integer,                 intent(in)    :: c
    real(R8),                intent(in)    :: x
    select case (c)
    case (C_RHO);    mat%rho_al   = x
    case (C_CP);     mat%cs_al    = x
    case (C_EMISS);  mat%emiss    = x
    case (C_LV);     mat%lv_al    = x
    case (C_KLIQ);   mat%kLiq     = x
    case (C_MULIQ);  mat%muLiq    = x
    case (C_MV);     mat%Mv       = x
    case (C_CPV);    mat%cpv      = x
    case (C_TBOIL);  mat%Tboil    = x
    case (C_PBOIL);  mat%pBoil    = x
    case (C_LE);     mat%Le       = x
    case (C_ALPHAE); mat%alphaE   = x
    case (C_QCOMB);  mat%qComb    = x
    case (C_TBURN);  mat%Tburn    = x
    case (C_KBURN);  mat%Kburn    = x
    case (C_NBURN);  mat%nBurn    = x
    case (C_BETA);   mat%betaPart = x
    case (C_TIGN);   mat%Tign     = x
    case (C_DSTOP);  mat%dRes     = x
    case (C_DBURN);  mat%dBurn    = x
    case (C_DGEN);   mat%dGen     = x
    case (C_TMELT);  mat%Tmelt    = x
    case (C_HFUS);   mat%hFus     = x
    case (C_CPSOL);  mat%cpSol    = x
    case (C_TNUC);   mat%Tnuc     = x
    end select
  end subroutine assign


  !> The constants given for each material, with the file each comes from (rank 0 calls it).
  subroutine Print_Constants()
    use ICE_Config_Types_m, only: obj_condensed
    integer :: c, m
    if (.not. allocated(source)) return
    do m = 1, size(source, 2)
      if (all(source(:,m) == FROM_NONE)) cycle
      write(*,'(A)') ' [ICE] constants of material '//itoa(m)//' ('//trim(obj_condensed(m)%name)//'):'
      do c = 1, NCONST
        if (source(c,m) == FROM_INI) then
          write(*,'(A)') '   '//table(c)%key//' '//rtoa(values(c,m))//'  input.ini'
        elseif (source(c,m) == FROM_PHASE) then
          write(*,'(A)') '   '//table(c)%key//' '//rtoa(values(c,m))//'  '//phase_file()
        endif
      enddo
    enddo
  end subroutine Print_Constants


  !> Where the value of constant c of material m comes from (FROM_NONE before Resolve_Constants).
  pure integer function constant_source(c, m)
    integer, intent(in) :: c, m
    constant_source = FROM_NONE
    if (allocated(source)) constant_source = source(c, m)
  end function constant_source


  function constant_key(c) result(txt)
    integer, intent(in) :: c
    character(len=:), allocatable :: txt
    txt = trim(table(c)%key)
  end function constant_key


  !> The section of input.ini that holds constant c.
  function constant_section(c) result(txt)
    use ICE_Parameters_m, only: codename
    integer, intent(in) :: c
    character(len=:), allocatable :: txt
    txt = trim(codename)//'-'//trim(table(c)%group)
  end function constant_section


  function phase_file() result(txt)
    use ICE_Global_m, only: ICE_phase_prefix
    character(len=:), allocatable :: txt
    txt = 'INPUT/'//trim(ICE_phase_prefix)//'phase.txt'
  end function phase_file


  function material_label(m) result(txt)
    use ICE_Config_Types_m, only: obj_condensed
    integer, intent(in) :: m
    character(len=:), allocatable :: txt
    txt = phase_file()//', material '//itoa(m)//' ('//trim(obj_condensed(m)%name)//')'
  end function material_label


  !> Why a constant that was removed is no longer given, for the keys vapour-mass-fraction and X-eff; '' for any other.
  function removed_constant(key) result(why)
    character(len=*), intent(in)  :: key
    character(len=:), allocatable :: why
    select case (key)
    case ('vapour-mass-fraction')
      why = 'was removed: the vapour in the gas around the drops is the gas''s own, set cell by cell by the '// &
            'coupler (hydra); ICE alone takes a dry gas. To switch evaporation off, set [ICE-Physics] evaporation = none'
    case ('X-eff')
      why = 'was removed: Beckstead takes the oxidiser of the gas around the drops, set cell by cell by the coupler '// &
            '(hydra); ICE alone takes X = 1. K-burn is the rate in pure oxidiser: a K-burn tuned with X-eff < 1 must '// &
            'be multiplied by it'
    case default
      why = ''
    end select
  end function removed_constant


  !> The constants a line of the phase file may hold.
  function key_list() result(txt)
    character(len=:), allocatable :: txt
    integer :: c
    txt = ''
    do c = 1, NCONST
      if (c == C_RHO .or. c == C_CP) cycle
      if (len(txt) > 0) txt = txt//', '
      txt = txt//trim(table(c)%key)
    enddo
  end function key_list


  function itoa(i) result(txt)
    integer, intent(in) :: i
    character(len=:), allocatable :: txt
    character(len=16) :: buf
    write(buf, '(I0)') i
    txt = trim(buf)
  end function itoa


  function rtoa(x) result(txt)
    real(R8), intent(in) :: x
    character(len=:), allocatable :: txt
    character(len=16) :: buf
    write(buf, '(ES12.5)') x
    txt = trim(adjustl(buf))
  end function rtoa


  !> Every rank prints, as the BC reader does.
  subroutine refuse(msg)
    character(len=*), intent(in) :: msg
    write(*,'(A)') ' [ERROR] [ICE::Material_Constants] '//msg
    error stop 1
  end subroutine refuse

end module ICE_Material_Constants
