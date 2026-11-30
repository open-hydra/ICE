module ICE_Read_Sim_Param
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: Register_Sim_Param

contains

  subroutine Register_Sim_Param()
    use ICE_Input_Registry
    use ICE_Config_Types_m
    use ICE_Parameters_m, only: codename
    implicit none
    character(len=:), allocatable :: section

    obj_sim_param%warning_message = 'none'
    obj_sim_param%error_message   = 'none'
    obj_sim_param%description     = 'ICE'

    section = trim(codename)//'-Parameters'

    call reg%add(section, 'phase',          obj_sim_param%phase,           &
                 '',          'ATLAS name of the condensed phase: its files are <phase>-phase.txt, <phase>-bc.txt, '// &
                 '<phase>-field.tec and so on. Absent: names without a prefix (a coupler sets its own)', &
                 '',           .false.)
    call reg%add(section, 'gas-phase',      obj_sim_param%gas_phase,       &
                 '',          'ATLAS name of the gas phase: combustion = direct reads INPUT/<gas-phase>-phase.txt '// &
                 '(INPUT/phase.txt when absent, which then needs phase set) and requires it to declare one species', &
                 '',           .false.)
    call reg%add(section, 'newrun',         obj_sim_param%newrun,          &
                 'true',      'Start a new simulation (false = restart)',   &
                 'true, false', .false.)
    call reg%add(section, 'res-threshold',  obj_sim_param%res_threshold,   &
                 '1e-10',     'Residual convergence threshold, relative to the first non-zero density residual, '// &
                 'steady runs only (0 = never stop on it)', &
                 '>= 0',       .false.)
    call reg%add(section, 'time-threshold', obj_sim_param%time_threshold,  &
                 '1e30',      'Maximum simulation time',                    &
                 '> 0',        .false.)
    call reg%add(section, 'iter-threshold', obj_sim_param%iter_threshold,  &
                 '1000000000','Maximum number of iterations',               &
                 '> 0',        .false.)

  end subroutine Register_Sim_Param

end module ICE_Read_Sim_Param
