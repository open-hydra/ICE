!>@brief The condensed materials. INPUT/<prefix>phase.txt names them, one line each, "<name> <groups> [key=value ...]":
!> the families map onto them in that order, as ATLAS orders the populations. [ICE-Physics] gives each material its
!> models, ICE_Material_Constants its constants (from input.ini or its line), and the property table its tabulated
!> properties, one zone per material. A constant that a model of a material needs and that none of the three gives
!> stops the run.
module ICE_Setup_Materials
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  private
  public :: Setup_Materials

contains

  subroutine Setup_Materials()
    use ICE_Global_m,        only: ngroups, nmat, mat_of, ICE_gas_by_coupler, ncond, nbase, solid_of
    use ICE_Config_Types_m,  only: obj_condensed, obj_sim_param, obj_time_scheme, COMB_DIRECT, COMB_BECKSTEAD
    use ICE_Load_Table,      only: Load_Table
    use ICE_Lib_Evaporation, only: Ru, Patm, iMv, iLv, icpv, iLe, iYinf, iLvMvOverRu, iinvTboil, ialphaE, invTboil_at
    use ICE_Mod_MPI,         only: mpi_is_root
    use ICE_Parameters_m,    only: codename
    use ICE_Material_Constants
    implicit none
    character(len=64),   allocatable :: names(:)
    character(len=1024), allocatable :: lines(:)
    integer,             allocatable :: groups(:)
    integer :: m, p, q
    logical :: coupled
    character(len=12) :: given

    call refuse_models_file()
    call read_phase_file(names, groups, lines)
    nmat = max(size(names), 1)
    if (allocated(obj_condensed)) deallocate(obj_condensed)
    allocate(obj_condensed(nmat))
    do m = 1, size(names)
      obj_condensed(m)%name = names(m)
    enddo

    ! Families map material-major, as ATLAS orders the populations
    if (allocated(mat_of)) deallocate(mat_of)
    allocate(mat_of(ngroups)); mat_of = 1
    if (nmat > 1) then
      if (sum(groups) /= ngroups) call refuse(phase_file()//' declares '// &
        trim(itoa(sum(groups)))//' populations over '//trim(itoa(nmat))//' materials, but [ICE-Family*] defines '// &
        trim(itoa(ngroups))//' families')
      q = 0
      do m = 1, nmat
        do p = 1, groups(m)
          q = q + 1
          mat_of(q) = m
        enddo
      enddo
    endif

    call Resolve_Constants(lines)
    if (mpi_is_root) call Print_Constants()

    ! A grey body emits at most as a black body: an emissivity above 1 is cut to 1
    do m = 1, nmat
      if (obj_condensed(m)%emiss > 1._R8) then
        write(given, '(ES12.5)') obj_condensed(m)%emiss
        if (mpi_is_root) write(*,'(A)') ' [WARNING] [ICE::Setup_Materials] '//material_label(m)// &
          ': emissivity above 1 cut to 1.0 (given '//trim(adjustl(given))//')'
        obj_condensed(m)%emiss = 1._R8
      endif
    enddo

    ! The exchange models act in a run with a gas; solidification in any run
    coupled = obj_sim_param%owcoupled .or. obj_sim_param%twcoupled
    do m = 1, nmat
      call select_models(m)
      if (obj_condensed(m)%intfSelect == 1 .and. obj_condensed(m)%evapSelect == 1) &
        call refuse(material_label(m)//': evaporation-interface = LK needs a gas-side evaporation model '// &
                    '(CEM, CEM-B, ASM or TC), not d2-law')
      if (obj_condensed(m)%solid) call check_solidification(m)
      if (.not. coupled) then
        obj_condensed(m)%evapSelect = 0
        obj_condensed(m)%liqSelect  = 0
        obj_condensed(m)%boilSelect = 0
        obj_condensed(m)%combSelect = 0
      endif
    enddo

    ! A solidifying family carries the frozen and nucleated fractions after its closure's slots
    do p = 1, ngroups
      solid_of(p) = obj_condensed(mat_of(p))%solid
      ncond(p)    = nbase(p) + merge(2, 0, solid_of(p))
    enddo

    ! The constants no column can give come before the table, which is checked against some of them
    do m = 1, nmat
      call require_constants(m)
    enddo
    call Load_Table()
    do m = 1, nmat
      call require_constants_or_columns(m)
    enddo

    ! Vapour properties of an evaporating material, packed as Lib_Evaporation indexes them
    do m = 1, nmat
      associate (mat => obj_condensed(m))
        mat%ep = 0._R8
        if (mat%evapSelect == 0) cycle
        mat%ep(iMv)         = mat%Mv
        mat%ep(iLv)         = mat%lv_al
        mat%ep(icpv)        = mat%cpv
        mat%ep(iLe)         = mat%Le
        mat%ep(iYinf)       = mat%Yinf
        mat%ep(iLvMvOverRu) = mat%lv_al*mat%Mv/Ru
        mat%ep(iinvTboil)   = 1._R8/mat%Tboil
        mat%ep(ialphaE)     = mat%alphaE
        ! boiling-temperature given at boiling-pressure: the same Clausius-Clapeyron line anchored at one atmosphere
        if (mat%pBoil /= Patm) then
          mat%ep(iinvTboil) = invTboil_at(mat%Tboil, mat%pBoil, mat%ep(iLvMvOverRu))
          if (.not. mat%ep(iinvTboil) > 0._R8) call refuse(material_label(m)//': boiling-pressure and '// &
            'boiling-temperature give no one-atmosphere boiling point on the Clausius-Clapeyron line')
          if (mpi_is_root) write(*,'(A,ES12.5,A,ES12.5,A,ES12.5,A)') '   boiling-temperature ', mat%Tboil, &
            ' K at boiling-pressure ', mat%pBoil, ' Pa: Clausius-Clapeyron through ', 1._R8/mat%ep(iinvTboil), &
            ' K at one atmosphere'
        endif
      end associate
    enddo

    ! Each burning material is checked on its own; its vapour is the gas itself, so one gas species
    do m = 1, nmat
      if (obj_condensed(m)%combSelect > 0) call check_combustion(m)
    enddo

    ! A solidifying material keeps a constant density (its cp may vary: the liquid's energy is the table's)
    do m = 1, nmat
      if (.not. obj_condensed(m)%solid) cycle
      if (obj_condensed(m)%rho_varies) &
        call refuse(material_label(m)//': solidification = on requires a constant-density material')
    enddo

  contains

    !> The models of material m: its word of each [ICE-Physics] key, which the registry has checked.
    subroutine select_models(m)
      use ICE_Lib_Evaporation, only: assign_evaporation, assign_interface, assign_liquid, assign_boiling
      integer, intent(in) :: m
      associate (mat => obj_condensed(m))
        mat%evapWord = word('evaporation', obj_time_scheme%evaporation, m)
        call assign_evaporation(trim(mat%evapWord), mat%evapSelect)
        mat%intfWord = word('evaporation-interface', obj_time_scheme%interface_model, m)
        call assign_interface(trim(mat%intfWord), mat%intfSelect)
        mat%liqWord  = word('liquid-conduction', obj_time_scheme%liquid_conduction, m)
        call assign_liquid(trim(mat%liqWord), mat%liqSelect)
        mat%boilWord = word('boiling', obj_time_scheme%boiling, m)
        call assign_boiling(trim(mat%boilWord), mat%boilSelect)
        select case (word('combustion', obj_time_scheme%combustion, m))
        case ('direct');    mat%combSelect = COMB_DIRECT
        case ('Beckstead'); mat%combSelect = COMB_BECKSTEAD
        case default;       mat%combSelect = 0
        end select
        mat%solid = word('solidification', obj_time_scheme%solidification, m) == 'on'
      end associate
    end subroutine select_models


    !> The word of material m, for all its groups, in the value of an [ICE-Physics] key: one for every material, or
    !> one per material. Words beyond the materials are ignored with a warning; too few stop the run.
    function word(key, text, m) result(w)
      use ICE_Fields_m, only: next_field, count_fields
      character(len=*), intent(in) :: key, text
      integer,          intent(in) :: m
      character(len=16) :: w
      integer :: n, i, k, kn
      n = count_fields(text)
      if (n /= 1 .and. n < nmat) call refuse('['//trim(codename)//'-Physics] '//key//' carries '//trim(itoa(n))// &
        ' words for '//trim(itoa(nmat))//' material(s): give one for all of them, or one per material')
      k = 1
      do i = 1, merge(1, m, n == 1)
        call next_field(text, k, w, kn); k = kn
      enddo
      ! After the last material's word come the ignored ones
      if (n > nmat .and. m == nmat .and. mpi_is_root) write(*,'(A)') ' [WARNING] [ICE::Setup_Materials] ['// &
        trim(codename)//'-Physics] '//key//' carries '//trim(itoa(n))//' words for '//trim(itoa(nmat))// &
        ' material(s): each material takes one word, in order, for all its groups; used: '// &
        trim(adjustl(text(:k-1)))//'; ignored: '//trim(adjustl(text(k:)))
    end function word


    !> Stops unless input.ini or the phase file gives constant c of material m, or its column of the table does.
    subroutine require(m, c, model, column, in_table)
      integer,          intent(in)           :: m, c
      character(len=*), intent(in)           :: model
      character(len=*), intent(in), optional :: column
      logical,          intent(in), optional :: in_table
      character(len=:), allocatable :: places
      if (constant_source(c, m) /= FROM_NONE) return
      if (present(in_table)) then
        if (in_table) return
      endif
      places = 'in ['//constant_section(c)//'] of input.ini'
      if (c /= C_RHO .and. c /= C_CP) places = places//', on the material line'
      if (present(column)) places = places//', or as the '//column//' column of the property table'
      call refuse(material_label(m)//': '//model//' requires '//constant_key(c)//', which is not given: give it '// &
                  places)
    end subroutine require


    !> The constants the models of material m need and no column gives.
    subroutine require_constants(m)
      integer, intent(in) :: m
      character(len=:), allocatable :: model
      associate (mat => obj_condensed(m))
        if (mat%evapSelect > 0) then
          model = 'evaporation = '//trim(mat%evapWord)
          call require(m, C_TBOIL, model)
          call require(m, C_LE,    model)
          call require(m, C_YINF,  model)
          if (mat%intfSelect == 1) call require(m, C_ALPHAE, 'evaporation-interface = LK')
        else
          if (mat%liqSelect > 0)  call refuse(material_label(m)//': liquid-conduction = P2T requires an '// &
                                              'evaporating material')
          if (mat%boilSelect > 0) call refuse(material_label(m)//': boiling = ZGR requires an evaporating material')
        endif
        select case (mat%combSelect)
        case (COMB_DIRECT)
          call require(m, C_QCOMB, 'combustion = direct')
          call require(m, C_TBURN, 'combustion = direct')
          ! the burning drop's boiling temperature is its burning temperature (evaporation is exclusive with it)
          mat%Tboil = mat%Tburn
        case (COMB_BECKSTEAD)
          model = 'combustion = Beckstead'
          call require(m, C_QCOMB, model)
          call require(m, C_KBURN, model)
          call require(m, C_NBURN, model)
          call require(m, C_XEFF,  model)
          call require(m, C_BETA,  model)
          call require(m, C_TIGN,  model)
        end select
      end associate
    end subroutine require_constants


    !> The constants material m needs and a column of its table may give.
    subroutine require_constants_or_columns(m)
      integer, intent(in) :: m
      character(len=:), allocatable :: model
      associate (mat => obj_condensed(m))
        call require(m, C_RHO, 'a material', 'Density', mat%use_table)
        call require(m, C_CP,  'a material', 'Cp',      mat%use_table)
        if (mat%evapSelect > 0) then
          model = 'evaporation = '//trim(mat%evapWord)
          call require(m, C_LV,  model, 'Lv',  mat%use_lv)
          call require(m, C_MV,  model, 'Mv',  mat%use_mv)
          call require(m, C_CPV, model, 'Cpv', mat%use_cpv)
        endif
        if (mat%combSelect == COMB_DIRECT) call require(m, C_LV, 'combustion = direct', 'Lv', mat%use_lv)
        if (mat%liqSelect > 0) then
          call require(m, C_KLIQ,  'liquid-conduction = P2T', 'Conductivity', mat%use_kl)
          call require(m, C_MULIQ, 'liquid-conduction = P2T', 'Viscosity',    mat%use_mul)
        endif
      end associate
    end subroutine require_constants_or_columns


    !> The constants of a solidifying material, its nucleation temperature (0.8 T-melt by default) and IGLOO's refusals,
    !> before a run without a gas drops evaporation.
    subroutine check_solidification(m)
      integer, intent(in) :: m
      call require(m, C_TMELT, 'solidification = on')
      call require(m, C_HFUS,  'solidification = on')
      call require(m, C_CPSOL, 'solidification = on')
      if (.not. obj_condensed(m)%Tnuc > 0._R8) obj_condensed(m)%Tnuc = 0.8_R8*obj_condensed(m)%Tmelt
      if (obj_condensed(m)%Tnuc >= obj_condensed(m)%Tmelt) &
        call refuse(material_label(m)//': solidification = on requires T-nuc < T-melt')
      if (obj_condensed(m)%evapSelect > 0) &
        call refuse(material_label(m)//': solidification = on is exclusive with evaporation')
    end subroutine check_solidification


    !> The refusals of the burning material m, and its values printed: it does not evaporate or solidify; it leaves a
    !> residue (d-stop) or burns out (d-burnout); ICE alone has one gas species.
    subroutine check_combustion(m)
      integer, intent(in) :: m
      character(len=:), allocatable :: gfile, model
      integer :: ns
      character(len=16) :: a, b, c
      associate (mat => obj_condensed(m))
        model = 'direct'
        if (mat%combSelect == COMB_BECKSTEAD) model = 'Beckstead'
        if (mat%evapSelect > 0) call refuse(material_label(m)//': combustion = '//model//' is exclusive with '// &
                                            'evaporation (the burning drop vaporises by its own rate)')
        if (mat%solid) call refuse(material_label(m)//': combustion = '//model//' is exclusive with solidification')
        if (mat%dRes > 0._R8 .and. mat%dBurn > 0._R8) call refuse(material_label(m)//': d-stop beside d-burnout: '// &
          'a drop that stops at its residue is never removed; give one (0 in input.ini cancels that of the phase file)')
        if (ICE_gas_by_coupler) then
          if (len_trim(obj_sim_param%gas_phase) > 0) call refuse('gas-phase = '//trim(obj_sim_param%gas_phase)// &
            ' is read by ICE running alone; the coupler of this run owns the gas phase: remove the key')
        else
          gfile = 'INPUT/phase.txt'
          if (len_trim(obj_sim_param%gas_phase) > 0) gfile = 'INPUT/'//trim(obj_sim_param%gas_phase)//'-phase.txt'
          if (gfile == phase_file()) call refuse('combustion = '//model//' reads the gas and the condensed phase '// &
            'from two files, and both are '//gfile//': name one of them in ['//trim(codename)//'-Parameters], with '// &
            'gas-phase or phase')
          ns = gas_species(gfile)
          if (ns /= 1) call refuse('combustion = '//model//' needs one gas species: '//gfile//' declares '// &
                                   trim(itoa(ns))//' (the vapour that burns is taken as the gas itself)')
        endif
        if (mpi_is_root) then
          write(a,'(ES12.5)') mat%qComb; write(b,'(ES12.5)') mat%dRes
          if (mat%combSelect == COMB_DIRECT) then
            write(c,'(ES12.5)') mat%Tboil
            write(*,'(A)') '   '//trim(mat%name)//': combustion = direct, q-comb '//trim(adjustl(a))//' J/kg, d-stop '// &
              trim(adjustl(b))//' m, burning at '//trim(adjustl(c))//' K'
          else
            write(c,'(ES12.5)') mat%Tign
            write(*,'(A)') '   '//trim(mat%name)//': combustion = Beckstead, q-comb '//trim(adjustl(a))// &
              ' J/kg, d-stop '//trim(adjustl(b))//' m, burning from '//trim(adjustl(c))//' K'
          endif
          if (.not. mat%dRes > 0._R8) then
            write(b,'(ES12.5)') mat%dBurn
            if (mat%dBurn > 0._R8) then
              write(*,'(A)') '   '//trim(mat%name)//': no residue: the drops of a cell are removed at d-burnout '// &
                trim(adjustl(b))//' m, or when a step would burn them whole'
            else
              write(*,'(A)') '   '//trim(mat%name)//': no residue: the drops of a cell are removed at a drop mass of '// &
                '1e-20 kg, or when a step would burn them whole'
            endif
          endif
        endif
      end associate
    end subroutine check_combustion


    !> The number of species of a gas phase file written by ATLAS: the lines after "ideal-gas phase", or 1 for a
    !> "real-fluid phase"; refuses a missing file and any other type.
    integer function gas_species(file) result(ns)
      character(len=*), intent(in) :: file
      character(len=1024) :: line
      integer :: unit, ios
      logical :: exists
      inquire(file=file, exist=exists)
      if (.not. exists) call refuse('combustion reads the gas phase file '//file//', which is missing: '// &
        'name the gas phase with gas-phase in ['//trim(codename)//'-Parameters]')
      open(newunit=unit, file=file, status='old', action='read', iostat=ios)
      if (ios /= 0) call refuse('cannot open '//file)
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) line = ''
      if (index(line, 'real-fluid') > 0) then
        ns = 1
      elseif (index(line, 'ideal-gas') > 0) then
        ns = 0
        do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
          if (len_trim(line) > 0) ns = ns + 1
        enddo
      else
        close(unit)
        call refuse(file//' is not a gas phase file: its first line is "'//trim(line)// &
                    '", not "ideal-gas phase" or "real-fluid phase"')
      endif
      close(unit)
    end function gas_species


  end subroutine Setup_Materials


  !> The material lines of the phase file: name, families, and the rest of the line (the constants). No file, no lines.
  subroutine read_phase_file(names, groups, lines)
    use ICE_Fields_m,           only: next_field
    use ICE_Material_Constants, only: phase_file
    use ICE_Parameters_m,       only: codename
    character(len=64),   allocatable, intent(out) :: names(:)
    integer,             allocatable, intent(out) :: groups(:)
    character(len=1024), allocatable, intent(out) :: lines(:)
    character(len=1200) :: line
    character(len=64)   :: f1, f2
    integer :: unit, ios, q, k1, k2
    logical :: exists

    allocate(names(0), groups(0), lines(0))
    inquire(file=phase_file(), exist=exists)
    if (.not. exists) return
    open(newunit=unit, file=phase_file(), status='old', action='read', iostat=ios)
    if (ios /= 0) call refuse('cannot open '//phase_file())
    read(unit, '(A)', iostat=ios) line                  ! the type word
    if (ios /= 0) line = ''
    if (index(line, 'ideal-gas') > 0 .or. index(line, 'real-fluid') > 0) call refuse(phase_file()//' is the file of '// &
      'a gas phase ("'//trim(line)//'"): name the condensed phase with phase in ['//trim(codename)//'-Parameters]')
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      call next_field(line, 1, f1, k1)
      call next_field(line, k1, f2, k2)
      read(f2, *, iostat=ios) q
      if (len_trim(f1) > 0 .and. ios == 0 .and. q == 0) call refuse(phase_file()//': material '//trim(f1)// &
        ' has 0 groups: it is a material a burning drop carries, which ICE does not model (IGLOO does)')
      if (len_trim(f1) == 0 .or. ios /= 0 .or. q < 1) &
        call refuse(phase_file()//': "'//trim(line)//'" is not a material line, "<name> <groups> [key=value ...]"')
      if (len_trim(line(k2:)) > len(lines)) call refuse(phase_file()//': the line of '//trim(f1)//' is longer than '// &
                                                        trim(itoa(len(lines)))//' characters')
      names  = [character(len=64)   :: names, f1]
      groups = [groups, q]
      lines  = [character(len=1024) :: lines, line(k2:)]
    enddo
    close(unit)
  end subroutine read_phase_file


  !> The models file is no longer read: a run must not go on without the constants it holds.
  subroutine refuse_models_file()
    use ICE_Global_m, only: ICE_phase_prefix
    character(len=:), allocatable :: file
    logical :: exists
    file = 'INPUT/'//trim(ICE_phase_prefix)//'models.txt'
    inquire(file=file, exist=exists)
    if (exists) call refuse(file//' is no longer read: give its constants in [ICE-Combustion] of input.ini or on the '// &
      'material line of the phase file, the model in [ICE-Physics], and remove the file')
  end subroutine refuse_models_file


  !> Every rank prints, as the BC reader does.
  subroutine refuse(msg)
    character(len=*), intent(in) :: msg
    write(*,'(A)') ' [ERROR] [ICE::Setup_Materials] '//msg
    error stop 1
  end subroutine refuse


  pure function itoa(i) result(txt)
    integer, intent(in) :: i
    character(len=16) :: txt
    write(txt, '(I0)') i
  end function itoa

end module ICE_Setup_Materials
