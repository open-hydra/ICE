# ---------------------------------------------------------------------------
#  CTest definitions for the ICE test cases
#
#  Tiers are expressed through LABELS:
#    fast        -> short runs of hard invariants; run by the pre-push hook
#                   (ctest -L fast)
#    validation  -> full case compared against its stored reference solution
#    needs-mpi   -> requires an MPI build (USE_MPI=ON); registered only then
#    tecio       -> requires a TecIO build (USE_TECIO=ON); registered only then
#    debug       -> requires a DEBUG build (array bounds checked); registered only then
#
#  The cases run in their own source directory and leave their output in it,
#  exactly as when they are run by hand with ./ICE.sh.
# ---------------------------------------------------------------------------

set(ICE_TEST_THREADS 1 CACHE STRING "OpenMP threads per rank used by the CTest cases")
set(ICE_TEST_RANKS   1 CACHE STRING "MPI ranks used by the CTest validation cases (needs USE_MPI)")

set(_ICE_TEST_ENV "KMP_STACKSIZE=100M")

# Register a case: run the solver through its ICE.sh, then its verify.py.
function(ice_add_case)
    cmake_parse_arguments(T "" "NAME;DIR;TIMEOUT" "LABELS" ${ARGN})
    if(NOT T_TIMEOUT)
        set(T_TIMEOUT 1800)
    endif()
    add_test(
        NAME    ${T_NAME}
        COMMAND bash -c "./ICE.sh -m ${ICE_TEST_RANKS} -p ${ICE_TEST_THREADS} solve && python3 -B verify.py"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/test/${T_DIR}"
    )
    set_tests_properties(${T_NAME} PROPERTIES
        LABELS      "${T_LABELS}"
        TIMEOUT     ${T_TIMEOUT}
        ENVIRONMENT "${_ICE_TEST_ENV}"
    )
endfunction()

# Register a code-verification case: a Python driver that builds its own inputs,
# runs the solver and compares against a solution known independently of ICE.
function(ice_add_verification NAME DIR)
    add_test(
        NAME    ${NAME}
        COMMAND bash -c "python3 -B run.py"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/test/verification/${DIR}"
    )
    set_tests_properties(${NAME} PROPERTIES
        LABELS      "${ARGN}"
        TIMEOUT     900
        ENVIRONMENT "${_ICE_TEST_ENV}"
    )
endfunction()

# Register a self-contained fast test driven by its own run.sh.
function(ice_add_fast_script NAME DIR)
    add_test(
        NAME    ${NAME}
        COMMAND bash -c "./run.sh"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/test/${DIR}"
    )
    set_tests_properties(${NAME} PROPERTIES
        LABELS      "${ARGN}"
        TIMEOUT     600
        ENVIRONMENT "${_ICE_TEST_ENV}"
    )
endfunction()

# ===========================================================================
#  VALIDATION tier  (ctest -L validation) - the crossing-jets suite
# ===========================================================================

# Free-streaming crossing jets, one case per closure (docs/vv/crossing-jets.md)
ice_add_case(NAME DoisneauMK DIR Doisneau/MK LABELS "validation;MK;2D")
ice_add_case(NAME DoisneauIG DIR Doisneau/IG LABELS "validation;IG;2D")
ice_add_case(NAME DoisneauAG DIR Doisneau/AG LABELS "validation;AG;2D")

# Same case on two overlapping non-matching blocks (docs/vv/chimera.md)
ice_add_case(NAME DoisneauChimera DIR Doisneau/IG-chimera LABELS "validation;IG;chimera;2D")

# Same case on four blocks joined by connections (docs/vv/multiblock-mpi.md)
ice_add_case(NAME DoisneauSplit4 DIR Doisneau/IG-split4 LABELS "validation;IG;connection;2D")

# ===========================================================================
#  VERIFICATION tier  (ctest -L verification) - exact and reference solutions
#
#  These compare ICE against solutions that do not come from ICE, so they can
#  fail on day one; the validation cases above can only detect a change.
# ===========================================================================

# Drag and heat source terms against their closed-form relaxation
ice_add_verification(DragRelaxation    A-drag-relaxation   "fast;verification;sources")
ice_add_verification(ThermalRelaxation B-thermal-relaxation "fast;verification;sources")

# Particles whose relaxation time is below dt-max: tau-factor bounds the step by it in
# both stepping modes, and cells below the empty-cell density do not set it.
ice_add_verification(TauLimit          J-tau-limit         "fast;verification;sources")

# The property table read at one fixed temperature through the drag relaxation: linear
# interpolation between the integer-kelvin rows, a table from Tmin > 1, saturation below it.
ice_add_verification(PropertiesTable   K-properties-table  "fast;verification;sources")

# Several materials: the phase file maps the families onto materials, each with its own
# table zone, models, constants and inlet records, against each material's own oracle.
ice_add_verification(Materials         L-materials         "fast;verification;sources")

# Solidification: a closed cell through supercooling, recalescence, the plateau, the solid and melting at T-melt, against
# the closed forms; a steady stream against its first-order recursion, the closed form and a Rusanov model, a heated
# solid melting, a gas change that must move the nucleation front back (no lock), and the stream on two blocks.
ice_add_verification(SolidCooling      N-solid-cooling     "fast;verification;sources;phase-change")
ice_add_verification(SolidAdvection    O-solid-advection   "fast;verification;sources;transport;phase-change")
set_tests_properties(SolidAdvection PROPERTIES RESOURCE_LOCK O-solid-advection-work)

# The drop's internal heating and the boiling branch: a uniform cloud at rest whose drops conduct (P2T) or boil (ZGR),
# against ICE's own time scheme on the same ODEs, typed in the driver; the surface temperature through the probe
ice_add_verification(DropHeating       M-drop-heating      "fast;verification;sources;phase-change")

# combustion = direct (Gallier and Godfroy 2009): drops burning at their boiling temperature in a closed cell on the
# D^2 law down to the residue, the residue's heating, an ignition from below, the IG and AG closures, and the refusals
ice_add_verification(DirectCombustion  P-direct-combustion "fast;verification;sources;phase-change")

# Water drops in a steady column of air: the wet-bulb drop on the d-squared law, a spray with slip, freezing through
# supercooling, the plateau and the ice, evaporation then freezing, and the two models on two materials in one run
ice_add_verification(WaterColumn       Q-water-column      "fast;verification;sources;transport;phase-change")

# Eulerian transport against free advection, with a grid-refinement study
ice_add_verification(SineAdvection     C-advection-sine    "fast;verification;transport")

# Every drag and Nusselt correlation against an independent integration. Slower
# than the fast tier allows, since each law is a separate run.
ice_add_verification(DragMatrix        D-drag-matrix       "verification;sources")
ice_add_verification(HeatMatrix        E-heat-matrix       "verification;sources")

# Every evaporation model against the d-squared law it reduces to at zero slip, then
# the coupled mass-and-temperature system against an independent integration
# (docs/vv/verification/phase-change.md).
ice_add_verification(Evaporation       F-evaporation       "verification;sources;phase-change")

# A cloud released into a frozen gas: transport and drag together, against the exact
# rigid translation the two produce (docs/vv/verification/transport.md).
ice_add_verification(CloudTranslation  G-cloud-translation "verification;sources;transport")

# The same cloud in a gas that strains it, against the exact affine solution, and its
# slip against the small-Stokes asymptote u_p ~ u_g - tau Du_g/Dt.
ice_add_verification(LinearStrain      H-linear-strain     "verification;sources;transport")

# Two-dimensional: a cloud orbiting in a prescribed solid-body vortex, against the
# exact conformal map, swept over four decades of Stokes number. The only verification
# case that exercises the j-direction fluxes.
ice_add_verification(VortexCloud       I-vortex-cloud      "verification;sources;transport;2D")

# A field of one coordinate at second order on a cut-overlap pair whose cut spans the section between walls, and on its
# 2-D form between extrapolation faces, between inlets of no mass flux (they mirror the cell) and with a stream that
# leaves by such an inlet (it copies the cell): kept so (no velocity across it, every row alike) to round-off with the
# MK, IG and AG closures and two limiters
ice_add_verification(CutSymmetry       S-cut-symmetry      "fast;verification;transport;cut;3D")

# A cloud on cut-overlap pairs (105, 106) at first order: a free stream kept on the 3-D pair and on a wedge pair and
# the composite mass and momentum conserved while the cloud crosses the cut (and does cross it), with the MK, IG and
# AG closures; no density floored in a translation and in a collision of two clouds, on the pair and on the cut block
# alone, and the collision's composite mass kept (the cut block periodic: the domain closed); a steady run converged to
# its exact uniform state; a one-way drag relaxation on its closed form, in 2 thread groups bit for bit as in one; two
# families through the cut, each bit for bit itself alone
ice_add_verification(CutOverlap        R-cut-overlap       "fast;verification;transport;cut;3D")

# A cloud translated across a cut-overlap pair at second order (MUSCL, minmod: the band reconstruction next to the
# cut): no density floored, and its error against the exact cell averages at most 1.02 of the cut block's alone and at
# most the same ratio at first order (a dilute cloud printed)
ice_add_verification(CutSecondOrderCloud T-cut-second-order "fast;verification;transport;cut;3D")
set_tests_properties(CutSecondOrderCloud PROPERTIES ENVIRONMENT "${_ICE_TEST_ENV};ICE_T_LEGS=t1")

# Two clouds colliding on a cut-overlap pair at second order (the cut block periodic: the domain closed): the run
# completes, its composite mass kept, its velocities within the clouds' own
ice_add_verification(CutCollision      T-cut-second-order  "fast;verification;transport;cut;3D")
set_tests_properties(CutCollision PROPERTIES ENVIRONMENT "${_ICE_TEST_ENV};ICE_T_LEGS=t2")

# A coupled slab with drag = NoDrag and heat-transfer = NoHeat: the particles must keep
# their initial state bit for bit although the gas moves and is hotter.
ice_add_case(NAME NoExchangeMK DIR NoExchange/MK LABELS "fast;verification;MK;sources;2D")

# A one-degree wedge about the x axis: the ghosts of the wedge side faces (code 200) are
# mirrored, and for IG/AG the pressure on those faces balances the radial faces, so a
# cloud at rest stays at rest.
ice_add_case(NAME AxisMK DIR Axis/MK LABELS "fast;verification;MK;2D")
ice_add_case(NAME AxisIG DIR Axis/IG LABELS "fast;verification;IG;2D")
ice_add_case(NAME AxisAG DIR Axis/AG LABELS "fast;verification;AG;2D")

# Berthon's Riemann problems for the anisotropic Gaussian closure, against the
# analytical wave patterns (docs/vv/berthon.md). These are full case directories
# rather than self-building drivers, so they go through ice_add_case; they are the
# only fast-tier cases that exercise AG, its Rusanov solver and the MC limiter.
ice_add_case(NAME BerthonSCS DIR Berthon/SCS LABELS "fast;verification;AG;transport;1D")
ice_add_case(NAME BerthonRCS DIR Berthon/RCS LABELS "fast;verification;AG;transport;1D")
ice_add_case(NAME BerthonRCR DIR Berthon/RCR LABELS "fast;verification;AG;transport;1D")

# The same problem through the HLLE flux, which the `riemann` key selects in place of
# the solver the closure would pick. Nothing else exercises that path.
ice_add_case(NAME BerthonHLLE DIR Berthon/SCS-hlle LABELS "verification;AG;transport;1D")

# A pressurised blob expanding from rest in a closed box at uniform temperature: with
# the pressure work in the energy flux the thermal energy moves with the mass, so the
# temperature of the Gaussian closures stays uniform to round-off.
ice_add_case(NAME ThermalIG DIR Thermal/IG LABELS "fast;verification;IG;2D")
ice_add_case(NAME ThermalAG DIR Thermal/AG LABELS "fast;verification;AG;2D")

# A strongly anisotropic Sod tube (P11/P22 = 1e7) through explicit Euler and first order,
# against the exact gamma = 3 solution the 1-D AG system reduces to. Free of oscillations
# only when Rusanov and the time step use the directional speed sqrt(3 P_nn / rho).
ice_add_case(NAME RiemannAG DIR Riemann/AG LABELS "fast;verification;AG;transport;1D")

# A sheared AG blob on a code-200 symmetry plane: the mirrored tensor exerts no shear
# on the plane, so the x-momentum is conserved to round-off.
ice_add_case(NAME ReflectAG DIR Reflect/AG LABELS "fast;verification;AG;2D")

# ===========================================================================
#  FAST tier  (pre-push: ctest -L fast) - short runs, no stored references
# ===========================================================================

# Thread count must not change the answer: 1 vs 4 threads, bit-identical
ice_add_fast_script(OpenMPEquiv fast/openmp-equiv "fast;implementation")

# Which copy of the ATLAS boundary table belongs to which particle family: one
# copy speaks for all of them, one copy per family speaks for its own, anything
# else stops the setup. Builds its own cases, so it owns no data.
ice_add_fast_script(PopulationBinding fast/populations "fast;implementation;bc")

# Grid sequencing: the multigrid levels run, and neither the thread count nor the
# rank count changes the answer. Nothing else in the suite sets MG-levels > 1, so
# this is the only cover the restriction, the prolongation, the per-level boundary
# tables and the per-level halo schedules have. Builds its own case.
ice_add_fast_script(Multigrid fast/multigrid "fast;implementation;multigrid")

# A run that cannot proceed must stop with a non-zero status (broken inputs, a
# required model left unset in a coupled run, a NaN after the update). The build's
# USE_TECIO decides the rows on binary Tecplot, which a build without TecIO refuses.
ice_add_fast_script(Refusals fast/refusals "fast;implementation;refusal")
if(USE_TECIO)
    set(_ICE_TECIO ON)
else()
    set(_ICE_TECIO OFF)
endif()
set_tests_properties(Refusals PROPERTIES ENVIRONMENT "${_ICE_TEST_ENV};ICE_USE_TECIO=${_ICE_TECIO}")

# A DEBUG build checks every array subscript: five iterations of shipped and generated cases on it, which must
# exit 0 without a subscript error and show the bounds flag among the compiler options of their banner. Only in a
# DEBUG configure, on its own binary rather than the source tree's bin/ICE; not in CI.
if(CMAKE_BUILD_TYPE STREQUAL "DEBUG")
    ice_add_fast_script(Bounds fast/bounds "debug;implementation")
    set_tests_properties(Bounds PROPERTIES ENVIRONMENT "${_ICE_TEST_ENV};ICE_BIN=$<TARGET_FILE:${solver}>")
endif()

# res-threshold relative to the first non-zero density residual: the same stop at loadings
# 1 and 2^-16, a cloud at rest whose first residual is zero, a run in which nothing moves
ice_add_fast_script(ResThreshold fast/res-threshold "fast;implementation")

# input.ini edited during the run with an error: with ini-error = warn the reading is not
# taken and the run keeps every value it had, with ini-error = stop it stops
ice_add_fast_script(IniError fast/ini-error "fast;implementation")

# An inlet on a face whose normal points out of the domain injects into it: `normal` along the
# inward normal, a 401's speed signed by the gas entering, one `normal` with one number refused
ice_add_fast_script(InletDirection fast/inlet-direction "fast;implementation;bc")

# The inlet records with an acceleration length, 411 and 413 (a 401 and a 403 whose field 2 is delta): a delta no
# particle covers runs byte for byte as kV = 1; the set-up line; a gas at rest reported once; delta zero, negative or not
# finite, a 411 without G and drag = NoDrag refused at set-up
ice_add_fast_script(InletDelta fast/inlet-delta "fast;implementation;bc")

# End to end: a 411 (413) run against the 401 (403) whose kV is the speed ratio of the Stokes closed form, every field
# of the solution to 1e-7 (the march's error, ~2e-9); the mass flux of the injected state read back from the steady state
ice_add_fast_script(InletDeltaE2E fast/inlet-delta-e2e "fast;implementation;bc")

# Particles entering through extrapolation faces (400) are reported: a line at the first such stage of a face
# of a block, with the level, and its stages at the end of the run; no line where nothing enters, where the
# cells at the face are empty (below rho_empty) or where the inflow is round-off (MK, IG, AG, 2 threads, 2 levels)
ice_add_fast_script(Inflow400 fast/inflow-400 "fast;implementation;bc")

# Between mirror faces one cell apart (a thin plane layer, a 1-D tube) the
# components odd across them are set to zero and not integrated: they stay
# exactly zero, and a wedge whose side faces do not carry 200 is refused.
ice_add_fast_script(MirrorModes fast/mirror-modes "fast;implementation;bc;1D;2D")

# Drops moving onto a symmetry face (300) stay in the domain, onto a dispersed-phase wall (301) leave it, with
# the face-3 exception of 301: the slab of NoExchange/MK with faces 3-4 = 300 or 301 and the drops moving up or down
ice_add_fast_script(SymmetryOutflow fast/symmetry-outflow "fast;implementation;bc;2D")

# Drops driven obliquely into a symmetry face (300) turned off the axes stay in the domain, MK, IG and AG
ice_add_fast_script(MirrorTurned fast/mirror-turned "fast;implementation;bc;2D")

# No mass crosses the side faces (200) of an axisymmetric wedge: a ring moving away from the axis, IG and AG at 1 and
# 2 degrees (and AG cold, MK), keeps its mass to 1e-12
ice_add_fast_script(WedgeMass fast/wedge-mass "fast;implementation;bc;2D")

# The swirl on an axisymmetric wedge is integrated for MK and IG: a ring in solid-body rotation follows the ballistic
# solution (mass, angular momentum, <r^2>, the L1 order of MK), the step follows the turning rate, and a swirl seeded
# on a 0.01-degree wedge keeps its value; AG keeps its swirl frozen (w, P13, P23 zero, the tensor realisable)
ice_add_fast_script(WedgeSwirl fast/wedge-swirl "fast;implementation;bc;2D")

# A 3-D periodic sector (200 on both k faces): the rotating ring as on the one-cell wedge, a blob carried over the
# seam as on the full annulus, the same blob driven into 300 k faces turned off the axes (no mass lost), threads, and
# the refusals of 200 on the k faces of a 3-D block that is no sector and of AG on a sector
ice_add_fast_script(SectorPeriodic fast/sector-periodic "fast;implementation;bc;3D")

# A restart goes on from the time of its solution: a steady one from its iteration count (minus
# the solution time), Tecplot ASCII and vtk raw, a time-accurate one from the TIME of a vtk solution
ice_add_fast_script(RestartTime fast/restart "fast;implementation")

# A run of 2N iterations and one of N restarted for N more write the same OUTPUT, byte for byte: the
# counters of a solution (CFL ramp, numbering and clock of the outputs, grid level, unit of
# res-threshold) and the probe rows; steady and time-accurate, Tecplot ASCII and vtk raw, a multigrid ring
ice_add_fast_script(RestartExact fast/restart-exact "fast;implementation")

# The same legs in binary Tecplot (sol-format = tecplot binary, .szplt through TecIO), after a floor: two identical
# runs must write the same bytes. Only on a TecIO build, and on its own binary rather than the source tree's bin/ICE,
# which another configuration may have written.
if(USE_TECIO)
    ice_add_fast_script(RestartExactTecIO fast/restart-exact "fast;implementation;tecio")
    set_tests_properties(RestartExactTecIO PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_RESTART_FORMATS=binary;ICE_BIN=$<TARGET_FILE:${solver}>")
endif()

# A probe given by position takes the cell whose centre is nearest, in the block that holds it: against a probe by
# index in that cell and against the solution, on the 1-D stream and on a two-block ring; a probe takes the names of
# the solution files, the IG and AG pressures in both spellings, 24 names in one key
ice_add_fast_script(ProbePosition fast/probe-position "fast;implementation")

# The 3-D gates: a generated 24x16x12 box in 3x2x2 blocks with an MK, an IG and
# an AG family, compared on the raw-binary VTK payload (test/fast/equiv3d/run.py).
# The binary under test is this build's own, so a serial build is reported as a
# SKIP by the driver (exit 77) instead of passing on a comparison of a file with
# itself, which is what OpenMPEquiv does on such a build.
# Each test gets its own work/<NAME>: Equiv3DStage and Equiv3DThreads both write
# t1..t8, and under ctest -j one ran ICE on a case the other was rewriting.
# The two paths are quoted for bash: a checkout under a directory with a space
# would otherwise split them and fail before Python starts.
function(ice_add_equiv3d NAME MODE ENV)
    add_test(
        NAME    ${NAME}
        COMMAND bash -c "ICE_BIN=\"$<TARGET_FILE:${solver}>\" ICE_EQ_MODE=${MODE} ICE_SCRATCH=\"${CMAKE_SOURCE_DIR}/test/fast/equiv3d/work/${NAME}\" ${ENV} python3 -B run.py"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/test/fast/equiv3d"
    )
    set_tests_properties(${NAME} PROPERTIES
        LABELS           "${ARGN}"
        TIMEOUT          900
        SKIP_RETURN_CODE 77
        ENVIRONMENT      "${_ICE_TEST_ENV}"
    )
endfunction()

# One Euler stage, 1 vs 2, 3, 4 and 8 threads, the eight corner cells of every
# block masked: everything but the corners is thread-invariant.
ice_add_equiv3d(Equiv3DStage threads
    "ICE_EQ_ITERS=1 ICE_EQ_MASK_CORNERS=1 ICE_EQ_EXTRA='--scheme euler'"
    "fast;implementation;3D;openmp")

# The full run (RK2, a signal crossing one block width), every cell compared.
# RED until 2026-09-30 on 2, 4 and 8 threads, when a corner cell's three boundary
# records were accumulated with `!$OMP ATOMIC` in thread order; GREEN since the
# boundary loop is owner-computes (Mod_BC_Fluxes).
ice_add_equiv3d(Equiv3DThreads threads "" "fast;implementation;3D;openmp")

# The rank's blocks owned by thread groups (ICE_THREAD_GROUPS): 1 thread against
# 4, 6, 8 and 3 threads in 2, 3, 4 and 2 groups -- first touch, per-cell phases,
# ghost fill, boundary fluxes and the flux kernel's rounds by group. The banner
# must show the groups in use. Measured RED on 2026-10-03 with the last group's
# ghost records left out of the group order (its ghosts keep the NaN sentinel)
# and with every group sweeping group 0's blocks in the flux rounds (4608 cells
# differ); NOT red with the barrier between the kernel's k-faces and its sweep
# removed (5 runs): on 8x8x6 blocks the race window is not hit.
ice_add_equiv3d(Equiv3DGroups groups "" "fast;implementation;3D;openmp")

# The same leg on a race-probe build (cmake -DICE_RACE_PROBE=ON, build-cfg.sh
# omp-race), which is the cover the barrier between the flux kernel's k-faces and
# its sweep lacks above: the group's shared k-face planes start every round as NaN
# and k-face tile 1 sleeps 2 ms before writing, so without that barrier another
# thread of the group takes sweep tile 1, reads the NaN and the run stops. Covers
# only that barrier of the grouped rounds (not the round-start barrier, not the
# ungrouped kernel). Label race, not fast: a local / pre-merge
# check (ctest -L race), outside the gfortran CI, which runs -L fast on a normal
# build where this test is not registered. RED/GREEN record:
# plan-bucket/records/2026-10-08-openmp-loose-ends/.
if (ICE_RACE_PROBE)
    ice_add_equiv3d(Equiv3DGroupsRace groups "ICE_EQ_PROBE=1" "race;implementation;3D;openmp")
endif()

# The threads and groups legs with the shock detector on, which no other test runs on
# more than one thread: compute_beta computes its weights over the flux kernel's tiles
# (by group with thread groups) after the ghost fill, and the boundary fluxes read them.
# Every run's banner must report the detector, or the leg FAILs (RED, both legs, with
# ICE_EQ_EXTRA not forwarded to make_case.py, where both passed without the check).
# Measured RED, both legs: 3 of 3 runs on a variant that computes the weights of the
# last tile of every block after the boundary fluxes (4608 cells differ at every thread
# count), 10 of 10 on one that lets the boundary loop start while the weight pass still
# runs (no barrier between them, tile 1 of every block delayed 2 ms); GREEN 11 of 11 on
# the real code. They compare thread counts: a weight equally stale on every thread
# count passes them.
ice_add_equiv3d(Equiv3DThreadsSD threads "ICE_EQ_EXTRA='--shock-detector Jameson'"
    "fast;implementation;3D;openmp")
ice_add_equiv3d(Equiv3DGroupsSD groups "ICE_EQ_EXTRA='--shock-detector Jameson'"
    "fast;implementation;3D;openmp")

# The threads and groups legs on a cut-overlap pair at first order (ICE_EQ_CASE=cut): the cloud crosses the cut, so
# the retired cells' fill, the pieces' fluxes, which the cut cells gather in the order of the cut file, and the groups
# all run on 1 thread and on 2, 3, 4, 8, and in 2 groups of 4 and of 3 threads.
ice_add_equiv3d(Equiv3DCutThreads threads "ICE_EQ_CASE=cut" "fast;implementation;3D;openmp;cut")
ice_add_equiv3d(Equiv3DCutGroups  groups  "ICE_EQ_CASE=cut" "fast;implementation;3D;openmp;cut")
# The same with MUSCL (minmod): the band's gradients, the owner's at the pieces and the second-order faces, records and
# pieces of the stage, each written by one thread
ice_add_equiv3d(Equiv3DCutThreadsMUSCL threads "ICE_EQ_CASE=cut ICE_EQ_LIMITER=minmod" "fast;implementation;3D;openmp;cut")
ice_add_equiv3d(Equiv3DCutGroupsMUSCL  groups  "ICE_EQ_CASE=cut ICE_EQ_LIMITER=minmod" "fast;implementation;3D;openmp;cut")

# Each family alone against the three together: the ghost fill and the halo
# must carry every family.
ice_add_equiv3d(FamilyHalo3D family "" "fast;implementation;3D;multifamily")

# Unit tests: programs linked against the library, each run in its own directory
function(ice_add_unit_test NAME SOURCE)
    add_executable(${NAME} ${SOURCE})
    set_target_properties(${NAME} PROPERTIES LINKER_LANGUAGE Fortran
                          RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/unit/${NAME}")
    target_link_libraries(${NAME} PRIVATE ICEL FiNeR::FiNeR)
    target_include_directories(${NAME} PRIVATE $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)
    if(USE_TECIO)
        target_link_libraries(${NAME} PRIVATE -pthread)
    endif()
    if(USE_OPENMP)
        target_link_libraries(${NAME} PRIVATE OpenMP::OpenMP_Fortran)
    endif()
    if(USE_MPI)
        target_compile_definitions(${NAME} PRIVATE USE_MPI)
        target_link_libraries(${NAME} PRIVATE MPI::MPI_Fortran)
    endif()
    add_test(NAME ${NAME} COMMAND ${NAME} WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/unit/${NAME}")
    set_tests_properties(${NAME} PROPERTIES LABELS "${ARGN}" TIMEOUT 120 ENVIRONMENT "${_ICE_TEST_ENV}")
endfunction()

# The radiative exchange in the cell source: compute_source_ against eps sigma pi d^2 n (Tg^4 - Tp^4),
# emissivity 0 switching it off, and 0 as the default
ice_add_unit_test(RadiationUnit unit/test_radiation.f90 "fast;unit;implementation")

# The property-table reader: header grammar, node and column checks, Tmin > 1
ice_add_unit_test(PropertiesUnit unit/test_properties.f90 "fast;unit;implementation")

# The ATLAS water table with the Lv, Mv and Cpv columns, the bytes IGLOO's reader test holds
configure_file("${CMAKE_SOURCE_DIR}/test/unit/data/atlas-water-properties.dat"
               "${CMAKE_CURRENT_BINARY_DIR}/unit/PropertiesUnit/INPUT/aw-properties.dat" COPYONLY)

# The solidification functions: the energy against IGLOO's hSolid, the recalescence, melting at T-melt, the
# nucleated fraction's events and majority threshold
ice_add_unit_test(SolidificationUnit unit/test_solidification.f90 "fast;unit;implementation")

# The vapour columns through the cell source: compute_source_ with Lv and Cpv tabulated and their
# scalars poisoned, against the scalars set to the tables' values, for d2-law, CEM, ASM and TC
ice_add_unit_test(VapourSourcesUnit unit/test_vapour_sources.f90 "fast;unit;implementation")

# combustion = direct through the cell source, on Gallier and Godfroy's aluminium: the burn rate of their eq. 4, the
# temperature kept, the heat of reaction to the gas, and the inert source below T_sat, at the residue and at B <= 0
ice_add_unit_test(CombustionUnit unit/test_combustion.f90 "fast;unit;implementation")

# what a material finds in the gas (set_gas_fraction) through the cell source: CEM on the molar mass of the gas without
# its vapour, no evaporation into a saturated gas or a gas of vapour alone, and Beckstead's rate in proportion to x
ice_add_unit_test(GasFractionUnit unit/test_gas_fraction.f90 "fast;unit;implementation")

# the step's source of a two-way coupled run: the stages' sources weighted as RK_stage weighs their residuals, for
# euler, RK2 and RK3, against the change of a cell whose residual is its source alone
ice_add_unit_test(RKStepSourceUnit unit/test_rk_step_source.f90 "fast;unit;implementation")

# liquid-conduction = P2T through the cell source: the surface balance against closed forms at Re 0 and typed gas-side
# models at Re 20, the vapour leaving at the surface temperature, the drag's temperature ratio, the tables, an empty
# cell, no bracket
ice_add_unit_test(LiquidP2TUnit unit/test_liquid_p2t.f90 "fast;unit;implementation")

# boiling = ZGR: the heat-fed rate and its limits, alpha_s, the adiabatic flash through the cell source, the boiling
# temperature from Clausius-Clapeyron and from a Psat column, the regime switch at the boiling temperature
ice_add_unit_test(BoilingZGRUnit unit/test_boiling_zgr.f90 "fast;unit;implementation")
# The OpenMP schedule ICE sets reads back as set, under an OMP_SCHEDULE it must override
if(USE_OPENMP)
    ice_add_unit_test(ScheduleUnit unit/test_omp_schedule.f90 "fast;unit;implementation;openmp")
    set_tests_properties(ScheduleUnit PROPERTIES ENVIRONMENT "${_ICE_TEST_ENV};OMP_SCHEDULE=guided,3")
endif()

# The rows of a history file that a restart drops (Drop_Rows_After), on files written for it: a run gone past its
# solution, a file whose count started again, a solution older than every row, a row cut short, time rows
ice_add_unit_test(DropRowsUnit unit/test_drop_rows.f90 "fast;unit;implementation")

# The dispersion cap of near-empty IG/AG cells: P = rho theta_cap at or below rho_empty, a denser cell untouched,
# the AG tensor scaled by one factor (off-diagonals too), T from the conservative variables, a NaN kept, rho < 0
# left finite
ice_add_unit_test(NearEmptyCapUnit unit/test_near_empty_cap.f90 "fast;unit;implementation")

# The bounds of the MUSCL slopes: on a line of cells of any lengths a cell's value at each of its faces lies between the
# cell and the neighbour across the face; equal cells keep the limiter's own slope bit for bit, linear data are exact
ice_add_unit_test(MusclBoundsUnit unit/test_muscl_bounds.f90 "fast;unit;implementation")

# ICE's exchange with a coupler (ICE_Mod_Exchange): the gas state, the exchange rate, the removals, the births at once
# and in force, where a birth goes, what a burning material generates; and ICE's own generated mass, born the same way
ice_add_unit_test(ExchangeUnit unit/test_exchange.f90 "fast;unit;implementation")

# The time step ICE shares with a coupler (ICE_Mod_Step): the step of the next iteration, in a CFL ramp too, with the
# state and the counters untouched; a step given for one iteration, or refused
ice_add_unit_test(StepUnit unit/test_step.f90 "fast;unit;implementation")

# The cut file of a cut-overlap mesh (Setup_Cut) on the stored pairs of test/Cut (3-D, 2-D one cell 1e-3 of the cell
# size thick, 106 records with donors in the owner's first ghost layer): what is stored against what the generator
# computed, the closure from what is stored, and changed copies refused or read in their own run (a closure defect of
# 1e-8 and, on the 2-D pair, 1e-10 of the cell's side squared; a cut cell in no group within and beyond the round-off
# of one half; an open volume within and beyond 1e-9 above its cell's; a coarse level's file holding 105; a periodic
# record from a retired cell to one that is not, and on a face listed partly closed, refused, between two retired cells
# read)
ice_add_unit_test(CutReaderUnit unit/test_cut_reader.f90 "fast;unit;implementation;cut")
foreach(_pair box thin side periodic)
    foreach(_file INPUT/bc.txt:bc INPUT/cut.txt:cut unit/mesh.txt:mesh unit/expect.txt:expect)
        string(REPLACE ":" ";" _split "${_file}")
        list(GET _split 0 _from)
        list(GET _split 1 _to)
        configure_file("${CMAKE_SOURCE_DIR}/test/Cut/MK-${_pair}/${_from}"
                       "${CMAKE_CURRENT_BINARY_DIR}/unit/CutReaderUnit/INPUT/${_pair}-${_to}.txt" COPYONLY)
    endforeach()
endforeach()

# A cut-overlap mesh's exchange with a coupler and the step rules it reads, on the stored pairs of test/Cut: the class,
# holder and volume of each cell (cut_class, holder_of, cell_volume); a birth rate at a group's holder over one step;
# the group's exchange at its holder and 0 at its other member (fold_groups); a group's generated mass born at its
# holder; a group's removals recorded at its holder; each setter stopped at a group's other member and at a retired
# cell, in its own run; the step of the cut cells of a 2-D and a wedge pair whose owner's faces lie on node lines
# (open whole, a face closed, the pieces over it) against their whole cells' step, and on the wedge an emptied one's a
# birth fills (no swirl term, as an empty whole cell); the ghost fill of a pair with wall records on retired cells: the
# retired cells from their donors, then those records' ghosts from them; and the coupled paths: the burn's step bound
# of each member and the group's smaller one, the sources against the mesh read without its cut file, the steady
# burn-out's diverted outflow (a group's as one cell's: what its residual loses is what the coupler and the generation
# family receive, whichever member holds it), a group's steady births, the generated mass of a group and of a retired
# cell, the step of an emptied group and of an emptied lone cut cell a birth fills (their open geometry), a retired
# cell the burn-out leaves
ice_add_unit_test(CutExchangeUnit unit/test_cut_exchange.f90 "fast;unit;implementation;cut")
foreach(_pair box aligned wedge side)
    foreach(_file INPUT/bc.txt:bc INPUT/cut.txt:cut unit/mesh.txt:mesh unit/expect.txt:expect)
        string(REPLACE ":" ";" _split "${_file}")
        list(GET _split 0 _from)
        list(GET _split 1 _to)
        configure_file("${CMAKE_SOURCE_DIR}/test/Cut/MK-${_pair}/${_from}"
                       "${CMAKE_CURRENT_BINARY_DIR}/unit/CutExchangeUnit/INPUT/${_pair}-${_to}.txt" COPYONLY)
    endforeach()
endforeach()

# The position a cell stands for in the band least squares of a cut-overlap mesh (cell_centroid24): the 24-tetrahedron
# volume centroid and volume of four pinned cells (cube, sheared, wedge, warped), the volume also compute_metrics's
ice_add_unit_test(CentroidUnit unit/test_centroid24.f90 "fast;unit;implementation;cut")

# The step of the empty cells of a family a source fills (bound_empty_dt): steady, at most what the source's speed, the
# family's occupied cells and the cell's own width allow; time-accurate, the global step at most the source's; without
# a source, compute_dt's steps, bit for bit
ice_add_unit_test(EmptyDtUnit unit/test_empty_dt.f90 "fast;unit;implementation")

# The inlet codes 411 and 413 (Setup_BC): stored as a 401 and a 403 with delta = field 2 and a NaN for kV, G read on
# 411; 401, 402 and 403 with delta 0
ice_add_unit_test(InletDeltaReadUnit unit/test_inlet_delta_read.f90 "fast;unit;implementation")

# The injected state of a 411 / 413 (compute_ghost): the speed the drag law's ratio times the gas's, the mass flux that of
# the 401 / 403 (G and angles included), the ratio 1 where the gas leaves
ice_add_unit_test(InjectionGhostUnit unit/test_injection_ghost.f90 "fast;unit;implementation")

# The ghosts of a 200 face (compute_ghost, fill_second_ghost), fed a state with swirl and shear: on the k faces of a
# wedge the cell turned by -/+ the angle (both layers, the AG tensor R P R^T); on the axis face and on a plane mesh the
# mirror image
ice_add_unit_test(WedgeGhostUnit unit/test_wedge_ghost.f90 "fast;unit;implementation;bc")

# A periodic sector (setup_sectors): its 200 k records made connections to the other end, turned; the ghosts of both
# layers the cells at the other end turned by -/+ the angle; an axisymmetric column gives the same state on both sides
# of every k face, the seams included (sector_reconstruction), for MK, IG and AG
ice_add_unit_test(SectorFillUnit unit/test_sector_fill.f90 "fast;unit;implementation;bc")

# A 413 face whose march is not finite (the gas viscosity NaN, the rest finite and entering) stops the run at the fill,
# naming the face and the family, instead of injecting at the ratio 1. Passes on the message alone: the program writes a
# FAIL line if the fill returns
ice_add_unit_test(InjectionStopUnit unit/test_injection_stop.f90 "fast;unit;implementation")
set_tests_properties(InjectionStopUnit PROPERTIES
    PASS_REGULAR_EXPRESSION "speed ratio over the acceleration length is not a positive finite number at block, cell 1 1 1 1, face 1, family 1"
    FAIL_REGULAR_EXPRESSION "test_injection_stop: FAIL")

# The speed ratio over an acceleration length (Lib_Injection) through the drag correlations: the Stokes closed form (drag
# = Stokes to 1e-8; Schiller-Naumann and Clift-Gauvin at Re, Ma < 1e-3 to 1e-3), 1 um over 1 mm above 0.999, decreasing
# with the diameter, to 0 with delta, an integration in time (Clift-Gauvin, Henderson) to 1e-6, Henderson against an
# independent reference (Re, Ma, gamma and Tr all active) to 1e-9; the cost of a call
ice_add_unit_test(InjectionRatioUnit unit/test_injection_ratio.f90 "fast;unit;implementation")

# Rank count must not change the answer either. Needs an MPI build, so it is
# registered only when there is one.
if(USE_MPI)
    ice_add_fast_script(MPIEquivConnection fast/mpi-equiv "fast;implementation;needs-mpi")
    set_tests_properties(MPIEquivConnection PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_FAST_CASE=Doisneau/IG-split4"
        RESOURCE_LOCK fast-mpi-equiv-work)

    # The same with the shock detector on: a connection face whose two cells lie on two ranks
    # takes the smaller of their weights, which the partner cell's rank sends to the owner's
    # (exchange_conn_beta); with the detector off every weight is 1 and nothing would show it.
    # On two ranks the cut at x = 0.5 separates them, and the detector acts on it from about
    # iteration 300, so this leg runs 400: a serial stand-in for a missing weight message (weight
    # 1 for a partner cell on the other rank) is identical to the real run up to iteration 250 and
    # 2.5e-3 of the peak density away at 400.
    ice_add_fast_script(MPIEquivConnectionSD fast/mpi-equiv "fast;implementation;needs-mpi")
    set_tests_properties(MPIEquivConnectionSD PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_FAST_CASE=Doisneau/IG-split4;ICE_FAST_SD=Jameson;ICE_FAST_ITER=400"
        RESOURCE_LOCK fast-mpi-equiv-work)

    # The chimera case puts its two blocks on two ranks. The jets first carry a density above the
    # empty-cell one (1e-6) into block 1's donors of block 2's ghosts (the columns x = 0.375..0.395)
    # at iteration 266, and into block 2's donors of block 1's ghosts (the column x = 0.5) at
    # iteration 334, both first at y = 0 (measured 2026-11-06): at the default 200 every chimera
    # halo the ranks exchange is empty. So this leg runs 500, when those donors hold 6e-2 and
    # 2.9e-3 at y = 0.
    ice_add_fast_script(MPIEquivChimera fast/mpi-equiv "fast;implementation;chimera;needs-mpi")
    set_tests_properties(MPIEquivChimera PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_FAST_CASE=Doisneau/IG-chimera;ICE_FAST_ITER=500"
        RESOURCE_LOCK fast-mpi-equiv-work)

    # The Refusals rows that need ranks (ICE_REFUSALS_MPI): a cut-overlap mesh on 2 ranks stops at set-up
    ice_add_fast_script(RefusalsMPI fast/refusals "fast;implementation;refusal;cut;needs-mpi")
    set_tests_properties(RefusalsMPI PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_REFUSALS_MPI=2")

    # The same multigrid case again, this time also across ranks: each level carries
    # its own halo schedule, so a level switch has to move the exchange with it.
    ice_add_fast_script(MPIEquivMultigrid fast/multigrid "fast;implementation;multigrid;needs-mpi")
    set_tests_properties(MPIEquivMultigrid PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_MG_RANKS=2")

    # The restart legs on two ranks: the ring's blocks, and its probe, on different ranks
    ice_add_fast_script(RestartExactMPI fast/restart-exact "fast;implementation;needs-mpi")
    set_tests_properties(RestartExactMPI PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_RESTART_RANKS=2")

    # The 3-D box on 1 vs 2, 3, 4, 5 ranks (12 blocks: 5 is uneven) and 2 blocks on
    # 3 ranks (one idle), the full run, every cell compared; then ranks x threads,
    # the full run too (masked to one Euler stage until the owner-computes boundary
    # loop of 2026-09-30 made the corners thread-invariant).
    ice_add_equiv3d(Equiv3DRanks ranks "" "fast;implementation;3D;needs-mpi")
    ice_add_equiv3d(Equiv3DHybrid hybrid "" "fast;implementation;3D;openmp;needs-mpi")

    # The ranks leg with the shock detector on, on 2 ranks: the cuts between the two ranks'
    # blocks are connection faces whose partner cell's weight crosses ranks (exchange_conn_beta).
    # A serial stand-in for a missing weight message (weight 1 for a partner cell on the other
    # rank) differs from the real run in every cell, by 2e-2 of the MK density.
    ice_add_equiv3d(Equiv3DRanksSD ranks "ICE_EQ_RANKS=2 ICE_EQ_EXTRA='--shock-detector Jameson'"
        "fast;implementation;3D;needs-mpi")

    # The two-block solidifying stream of SolidAdvection (leg O6) on two ranks, against the serial runs
    ice_add_verification(SolidAdvectionMPI O-solid-advection "fast;verification;phase-change;needs-mpi")
    set_tests_properties(SolidAdvectionMPI PROPERTIES
        ENVIRONMENT "${_ICE_TEST_ENV};ICE_SOLID_LEGS=O6;ICE_MPI_RANKS=2"
        RESOURCE_LOCK O-solid-advection-work)
endif()
