module ICE_Read_Physics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ICE_Parameters_m
  use ICE_Config_Types_m, only: obj_time_scheme
  use ICE_Input_Registry
  use ICE_Material_Constants, only: Register_Constants

  implicit none
  private
  public :: Register_Physics

contains

  subroutine Register_Physics()
    implicit none
    character(len=:), allocatable :: section

    !! ------------------------------------------------------
    !! Models (the constants they read: Register_Constants) -
    !! ------------------------------------------------------
    section = trim(codename)//'-Physics'

    call reg%add(section, 'drag', obj_time_scheme%drag, 'none', &
                 'Drag model, global for all families; required for a coupled run (none = not set, '// &
                 'NoDrag = no momentum exchange)', &
                 'Newton, Stokes, Schlichting, Schiller-Naumann, Wen-Yu, Putnam, '// &
                 'Clift-Gauvin, Morsi-Alexander, Carlson-Hoglund, Henderson, Crowe, '// &
                 'Hermsen, NoDrag, none', .false.)
    call reg%add(section, 'heat-transfer', obj_time_scheme%heat, 'none', &
                 'Convective heat transfer model, global for all families; required for a coupled run '// &
                 '(none = not set, NoHeat = no convective exchange; Chang stops with a pointer to JAXA3, '// &
                 'which is its formula)', &
                 'Stokes, JAXA1, JAXA2, JAXA3, JAXA4, Chang, Ranz-Marshall, Kavanau-Drake, NoHeat, none', &
                 .false.)
    call reg%add(section, 'evaporation-blowing', obj_time_scheme%blowing, 'none', &
                 'Stefan-blowing reduction of the convective heat, global for all families; LK applies '// &
                 'Miller-Harstad-Bellan f2. Ignored under ASM and TC, which carry '// &
                 'their own gas-side heat', &
                 'LK, none', .false.)

    ! One word for every material, or one per material
    call reg%add(section, 'evaporation', obj_time_scheme%evaporation, 'none', &
                 'Evaporation model; constants in [ICE-Phase] and [ICE-Evaporation]; one word, or one per material', &
                 'd2-law, CEM, CEM-B, ASM, TC, none', .false., per_material=.true.)
    call reg%add(section, 'evaporation-interface', obj_time_scheme%interface_model, 'VLE', &
                 'Vapour-liquid interface: VLE equilibrium, or LK Langmuir-Knudsen '// &
                 'non-equilibrium (needs alpha-e); ignored when evaporation is none; one word, or one per material', &
                 'VLE, LK', .false., per_material=.true.)
    call reg%add(section, 'liquid-conduction', obj_time_scheme%liquid_conduction, 'ITC', &
                 'Heat conduction inside the drop: ITC infinite conductivity, P2T the parabolic temperature '// &
                 'profile of an evaporating drop (needs k-liq and mu-liq); one word, or one per material', &
                 'ITC, P2T', .false., per_material=.true.)
    call reg%add(section, 'boiling', obj_time_scheme%boiling, 'clamp', &
                 'The surface above the boiling temperature at the gas pressure: clamp holds the vapour fraction '// &
                 'below 1, ZGR the Zuo-Gomes-Rutland boiling branch of an evaporating drop; one word, or one per '// &
                 'material', &
                 'clamp, ZGR', .false., per_material=.true.)
    call reg%add(section, 'combustion', obj_time_scheme%combustion, 'none', &
                 'Combustion model: direct burns the drops at T-burn, Beckstead on the d^n law from T-ign; constants '// &
                 'in [ICE-Combustion]; one word, or one per material', &
                 'none, direct, Beckstead', .false., per_material=.true.)
    call reg%add(section, 'solidification', obj_time_scheme%solidification, 'off', &
                 'Solidification with supercooling and recalescence, and melting at T-melt, also in a run without a '// &
                 'gas; constants in [ICE-Solidification]; one word, or one per material', &
                 'on, off', .false., per_material=.true.)

    call Register_Constants()

  end subroutine Register_Physics

end module ICE_Read_Physics
