# Input Parameters

Generated from the input registry by `bin/DocGen`; regenerate it after
changing any `reg%add` call. Every parameter is optional unless the
Required column says otherwise, and omitting one selects the default.

## [ICE-Parameters]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `phase` |  |  |  no | ATLAS name of the condensed phase: its files are <phase>-phase.txt, <phase>-bc.txt, <phase>-field.tec and so on. Absent: names without a prefix (a coupler sets its own) |
| `gas-phase` |  |  |  no | ATLAS name of the gas phase: combustion = direct reads INPUT/<gas-phase>-phase.txt (INPUT/phase.txt when absent, which then needs phase set) and requires it to declare one species |
| `newrun` | true | true, false |  no | Start a new simulation (false = restart) |
| `res-threshold` | 1e-10 | >= 0 |  no | Residual convergence threshold, relative to the first non-zero density residual, steady runs only (0 = never stop on it) |
| `time-threshold` | 1e30 | > 0 |  no | Maximum simulation time |
| `iter-threshold` | 1000000000 | > 0 |  no | Maximum number of iterations |

## [ICE-IO]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `ic-format` | tecplot ascii | tecplot ascii, tecplot binary, vtk ascii, vtk binary, vtk raw |  no | Initial condition (INPUT/ic.*) format |
| `sol-format` | tecplot ascii | tecplot ascii, tecplot binary, vtk ascii, vtk binary, vtk raw |  no | Solution (OUTPUT/field.*) format, also read back on restart |
| `sol-diter` | 1000000000 | > 0 |  no | Solution output iter frequency |
| `sol-dtime` | 1e30 | > 0 |  no | Solution output time frequency |
| `sol-overwrite` | true | true, false |  no | Overwrite solution files |
| `shell-diter` | 10 | > 0 |  no | Shell update iter frequency |
| `res-diter` | 10 | > 0 |  no | Residual history iter frequency |
| `ini-diter` | 1000000000 | > 0 |  no | input.ini update iter frequency |
| `ini-error` | warn | warn, stop |  no | input.ini read again with an error: warn and keep every value held before the reading, or stop (at set-up every error stops) |
| `gas-path` | INPUT/ |  |  no | Directory holding the coupling gas field, named gas.tec, gas.szplt or gas.vtm according to ic-format, on a restart too |
| `timers` | false | true, false |  no | Report wall-clock and core-cycle cost per iteration, split into source, flux, halo and collective terms |

## [ICE-Probes]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `probe1` |  |  |  no | Name of the section configuring this probe; it also names its output file OUTPUT/<name>.txt |

## [probe-section]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `variables` | none |  |  no | Probe variables to write |
| `dtime` | 1e30 | > 0 |  no | Probe output time frequency |
| `diter` | 1000000000 | > 0 |  no | Probe output iter frequency |
| `index-position` | 0 0 0 0 | >= 0 |  no | Probe location by index (b i j k) |
| `position` | 0.0 0.0 0.0 |  |  no | Probe location by coordinates |

## [ICE-Numerics]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `time-scheme` | RK2 | euler, RK2, RK3 | yes | Time integration solver |
| `cfl` | 0.5 | > 0 | yes | CFL number of the signal speeds summed over the directions (RK2 <= 1, RK3 <= 1.17, euler with MUSCL <= the limiter's bound, 0.5 for vanleer) |
| `dt-max` | 1e-4 | > 0 |  no | Ceiling on the time step [s], applied after the CFL factor |
| `tau-factor` | 1.0 | >= 0 |  no | Ceiling on the time step as a multiple of the particle relaxation time, coupled runs only (0 = off) |
| `cfl-rise-threshold` | 0 | >= 0 |  no | CFL rise threshold |
| `time-accurate` | .true. | logical | yes | Time accurate switch |
| `irs` | .false. | logical |  no | Implicit Residual Smoothing (steady runs only) |
| `irs-beta` | 0.5 | >= 0 |  no | IRS beta parameter |
| `space-reconstruction` | first-order | MUSCL, first-order | yes | Space reconstruction method |
| `flux-limiter` | none | minmod, vanalbada, vanleer, ospre, umist, osher, sweby, mc, koren, superbee, none |  no | Flux limiter for space reconstruction |
| `shock-detector` | none | Jameson, none |  no | Shock detector method |
| `riemann-solver` |  | Saurel, Rusanov, HLLE |  no | Riemann solver (empty: Saurel for MK, Rusanov for IG and AG) |

## [ICE-Multigrid]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `levels` | 1 | > 0 |  no | Number of grid levels; every block dimension must be divisible by 2^(levels-1) |
| `level1-iter` | 1000000000 | > 0 |  no | Iterations for multigrid level 1 |
| `level2-iter` | 1000000000 | > 0 |  no | Iterations for multigrid level 2 |

## [ICE-Physics]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `drag` | none | Newton, Stokes, Schlichting, Schiller-Naumann, Wen-Yu, Putnam, Clift-Gauvin, Morsi-Alexander, Carlson-Hoglund, Henderson, Crowe, Hermsen, NoDrag, none |  no | Drag model, global for all families; required for a coupled run (none = not set, NoDrag = no momentum exchange) |
| `heat-transfer` | none | Stokes, JAXA1, JAXA2, JAXA3, JAXA4, Chang, Ranz-Marshall, Kavanau-Drake, NoHeat, none |  no | Convective heat transfer model, global for all families; required for a coupled run (none = not set, NoHeat = no convective exchange; Chang stops with a pointer to JAXA3, which is its formula) |
| `evaporation-blowing` | none | LK, none |  no | Stefan-blowing reduction of the convective heat, global for all families; LK applies Miller-Harstad-Bellan f2. Ignored under ASM and TC, which carry their own gas-side heat |
| `evaporation` | none | d2-law, CEM, CEM-B, ASM, TC, none |  no | Evaporation model; constants in [ICE-Phase] and [ICE-Evaporation]; one word, or one per material |
| `evaporation-interface` | VLE | VLE, LK |  no | Vapour-liquid interface: VLE equilibrium, or LK Langmuir-Knudsen non-equilibrium (needs alpha-e); ignored when evaporation is none; one word, or one per material |
| `liquid-conduction` | ITC | ITC, P2T |  no | Heat conduction inside the drop: ITC infinite conductivity, P2T the parabolic temperature profile of an evaporating drop (needs k-liq and mu-liq); one word, or one per material |
| `boiling` | clamp | clamp, ZGR |  no | The surface above the boiling temperature at the gas pressure: clamp holds the vapour fraction below 1, ZGR the Zuo-Gomes-Rutland boiling branch of an evaporating drop; one word, or one per material |
| `combustion` | none | none, direct, Beckstead |  no | Combustion model: direct burns the drops at T-burn, Beckstead on the d^n law from T-ign; constants in [ICE-Combustion]; one word, or one per material |
| `solidification` | off | on, off |  no | Solidification with supercooling and recalescence, and melting at T-melt, also in a run without a gas; constants in [ICE-Solidification]; one word, or one per material |

## [ICE-Phase]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `density` |  | > 0 |  no | Density of the condensed material [kg/m^3]; required without a property table; with one it may be left out, and if given it must equal the table's constant density; one value per material |
| `specific-heat` |  | > 0 |  no | Specific heat of the condensed material [J/(kg K)]; required without a property table; with one it may be left out, and if given it must equal the table's constant cp; one value per material |
| `emissivity` |  | >= 0 |  no | Surface emissivity of the grey-body exchange with the local gas temperature; not given or 0: no radiation; above 1 it is cut to 1 with a warning; it replaces an Emissivity column; one value per material |
| `latent-heat` |  | > 0 |  no | Latent heat of vaporisation [J/kg]: the energy sink of the evaporation and, without a Psat column, the slope of the Clausius-Clapeyron curve; required by evaporation and by combustion = direct, unless the property table has an Lv column (refused beside it); one value per material |
| `k-liq` |  | > 0 |  no | Conductivity of the liquid [W/(m K)]; required by liquid-conduction = P2T unless the property table has a Conductivity column, which it replaces; one value per material |
| `mu-liq` |  | > 0 |  no | Viscosity of the liquid [Pa s]; required by liquid-conduction = P2T unless the property table has a Viscosity column, which it replaces; one value per material |

## [ICE-Evaporation]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `vapour-molar-mass` |  | > 0 |  no | Molar mass of the vapour [kg/kmol]; required by evaporation unless the property table has an Mv column (refused beside it); one value per material |
| `vapour-specific-heat` |  | >= 0 |  no | Specific heat of the vapour [J/(kg K)], 0 for the gas cp; required by evaporation unless the property table has a Cpv column, which it replaces; one value per material |
| `boiling-temperature` |  | > 0 |  no | Boiling temperature at boiling-pressure [K], the anchor of the Clausius-Clapeyron curve; with a Psat column it must lie in [Tmin, Tmax-1] of the table, where the column must give boiling-pressure within a factor 2; required by evaporation; one value per material |
| `Tboil` |  | > 0 |  no | Alias of boiling-temperature; give one or the other |
| `boiling-pressure` |  | > 0 |  no | Pressure at which boiling-temperature is given [Pa]; not given: 101325; one value per material |
| `lewis-number` |  | > 0 |  no | Lewis number of the vapour in the gas, Le = k/(rho cp D); required by evaporation; one value per material |
| `vapour-mass-fraction` |  | >= 0 |  no | Vapour mass fraction in the far-field gas; evaporation stops once the surface value falls to it; required by evaporation; one value per material |
| `alpha-e` |  | > 0 |  no | Evaporation (accommodation) coefficient; required by evaporation-interface = LK; one value per material |

## [ICE-Combustion]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `q-comb` |  | >= 0 |  no | Heat of reaction per kg burnt [J/kg]; required by both models; one value per material |
| `T-burn` |  | > 0 |  no | Burning temperature [K]; required by combustion = direct; one value per material |
| `K-burn` |  | > 0 |  no | Burn-rate coefficient of the d^n law at X-eff = 1 [m^n-burn/s]; required by combustion = Beckstead; one value per material |
| `n-burn` |  | in (0, 3) |  no | Diameter exponent of the d^n law; required by combustion = Beckstead; one value per material |
| `X-eff` |  | in (0, 1] |  no | Effective oxidiser mole fraction; required by combustion = Beckstead; one value per material |
| `beta-part` |  | in [0, 1] |  no | Share of q-comb kept by the drop; required by combustion = Beckstead; one value per material |
| `T-ign` |  | > 0 |  no | Ignition temperature [K]; required by combustion = Beckstead; one value per material |
| `d-stop` |  | >= 0 |  no | Diameter of the inert residue, where the burning stops [m]; not given or 0: the drop burns out; one value per material |
| `d-burnout` |  | >= 0 |  no | Diameter at which a burning drop without residue is removed [m]; not given or 0: a drop mass of 1e-20 kg; one value per material |
| `d-gen` |  | > 0 |  no | Diameter of the drops a burning material generates [m]; required when a coupler declares the generated mass; one value per material |

## [ICE-Solidification]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `T-melt` |  | > 0 |  no | Melting temperature [K]; required by solidification = on; one value per material |
| `h-fus` |  | > 0 |  no | Heat of fusion [J/kg]; required by solidification = on; one value per material |
| `cp-solid` |  | > 0 |  no | Specific heat of the solid [J/(kg K)]; required by solidification = on; one value per material |
| `T-nuc` |  | >= 0 |  no | Nucleation temperature of the supercooled liquid [K], below T-melt; not given or 0: 0.8 T-melt; one value per material |

## [ICE-Family1]

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| `closure` |  | MK, IG, AG | yes | Kinetic closure for this family |
