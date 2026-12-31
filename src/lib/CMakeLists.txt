file(GLOB_RECURSE ICE_SRC
    CONFIGURE_DEPENDS
    ${CMAKE_CURRENT_SOURCE_DIR}/*.f90
)

# C: the size and the cut of the files written row by row (IO_Rows.f90), and the
# cycle counter, which needs perf_event_open, without a Fortran binding: a no-op
# away from Linux, left out with -DICE_CYCLES=OFF (see the top-level CMakeLists).
set(ICE_SRC_C ${CMAKE_CURRENT_SOURCE_DIR}/io/ice_rows.c)
IF(ICE_HAVE_CYCLES)
    list(APPEND ICE_SRC_C ${CMAKE_CURRENT_SOURCE_DIR}/diagnostic/ice_cycles.c)
ENDIF()

add_library(ICEL ${ICE_SRC} ${ICE_SRC_C})
add_library(ICEL::ICEL ALIAS ICEL)
target_link_libraries(ICEL PRIVATE FiNeR::FiNeR ORION)

target_include_directories(ICEL INTERFACE $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)

IF(ICE_HAVE_CYCLES)
    target_compile_definitions(ICEL PUBLIC ICE_HAVE_CYCLES)
ENDIF()

IF(USE_OPENMP)
    target_link_libraries(ICEL PUBLIC OpenMP::OpenMP_Fortran)
ENDIF(USE_OPENMP)

IF(ICE_RACE_PROBE)
    target_compile_definitions(ICEL PRIVATE ICE_RACE_PROBE)
ENDIF()

# Binary Tecplot goes through TecIO, which ORION builds only with USE_TECIO (ICE's option in a standalone build, the
# master project's inside one): without it the set-up refuses tecplot binary (Assign_Setup.f90).
IF(USE_TECIO)
    target_compile_definitions(ICEL PRIVATE USE_TECIO)
ENDIF()

IF(USE_MPI)
    target_compile_definitions(ICEL PUBLIC USE_MPI)
    target_link_libraries(ICEL PUBLIC MPI::MPI_Fortran)
    # An mpi module made for a compiler that cannot ignore the type of a choice buffer declares no
    # interface for the routines that take one (MPI 4.1, Section 19.1.3), as the gfortran modules of
    # Intel MPI do: gfortran >= 10 then stops on calls of one such routine with buffers of different
    # types or ranks in one file. Mod_MPI.f90 makes such calls (MPI_BCAST of a LOGICAL and of an
    # INTEGER, MPI_ALLREDUCE of a scalar and of an array); -fallow-argument-mismatch turns those errors
    # into warnings for that file only, and the other files keep the full check.
    IF(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
        set_source_files_properties(parallel/Mod_MPI.f90 PROPERTIES COMPILE_OPTIONS -fallow-argument-mismatch)
    ENDIF()
ENDIF(USE_MPI)
