# Water in a Column

Drops of water in a column of air, evaporating or freezing. The other cases isolate one term on chosen numbers; this
one runs water as a user would, with transport, drag, heat and mass together, against closed forms and an independent
integration. The driver is `test/verification/Q-water-column/run.py`.

## Q. The column

**Setup.** A steady 1-D column along $x$: drops of 50 µm enter at $x = 0$ (inlet `402`) in air at one atmosphere and
1 m/s, which the drops do not change. MK closure, MUSCL with van Leer, local time step of at most 2 ms: the sources are
explicit, and the temperature of the smallest evaporating drop relaxes in about 4 ms.

One line of the phase file holds water's constants, the same in every leg. `input.ini` selects the models and gives
the state of the air.

| Water | Value |
|---|---|
| Density, specific heat of the liquid | 1000 kg/m³, 4184 J/(kg K) (`[ICE-Phase]`) |
| Latent heat, vapour molar mass | 2.4535 MJ/kg, 18.015 kg/kmol |
| Saturation curve | Clausius-Clapeyron through 2339 Pa at 293.15 K, not through the boiling point at one atmosphere: the drops are cold |
| Melting | 273.15 K, 333.4 kJ/kg, ice 2100 J/(kg K), nucleation at 253.15 K |
| Air | $k_g$ = 0.026 W/(m K), $\mu_g$ = 1.8×10⁻⁵ Pa s, $Le$ = 0.86; 303.15 K (warm) or 243.15 K (cold) |

!!! note "What ICE cannot run"
    The chain vapour → liquid → ice starts with condensation, which ICE does not model, so the liquid is injected.
    Evaporation and solidification exclude each other in one material: Q4 runs them on the same drops in two columns,
    Q5 on two materials in one.

| Leg | Setup | What it checks | Measured |
|---|---|---|---|
| Q1 | Drops carried by warm air, injected at the wet-bulb temperature; dry air and 50 % humidity; 50, 100, 200 cells | $T_p = T_{wb}$ all along; $d^2 = d_0^2 - Kx/u$; humid air is warmer at the drop and slower to evaporate | order 1.96 and 1.99; mean error of $d^2$ $9.3\times10^{-7}$ and $1.3\times10^{-7}$ of $d_0^2$ |
| Q2 | A spray at 5 m/s and 293.15 K in warm dry air: Schiller-Naumann, Ranz-Marshall; 100, 200, 400 cells | Mass, velocity and temperature along $x$ | order 2.03, 2.02, 2.04; largest errors $1.0\times10^{-5}$, $3.8\times10^{-5}$, $4.4\times10^{-5}$ of their scales |
| Q3 | Drops at 283.15 K in cold air; 100, 200, 400 cells | Supercooling, nucleation ($f_0$ = 0.2510), the plateau at 273.15 K, the ice; the mass of the drops kept | liquid $3.9\times10^{-3}$ K; front within a cell; after it, at most 0.32 of a cell |
| Q4 | Q1's dry column, then a cold one fed by what leaves it | The closed forms chained from the first injection | size between the two columns $1.3\times10^{-5}$; liquid $1.0\times10^{-2}$ K; ice at the outlet |
| Q5 | "wet" (`evaporation = CEM none`) and "ice" (`solidification = off on`), warm air then cold air | Each material has the fields of its own single run | identical, value for value |
| Q5 | One material of two groups, with one word too many (`evaporation = CEM none`) | Both groups have the fields of the evaporating run | identical, value for value |

The wet-bulb temperature is the model's: the heat a drop receives is what it spends to evaporate,
$c_{p,g}Le\,(T_g - T_{wb}) = L_v\ln(1 + B_M(T_{wb}))$. It is 282.46 K in dry air and 294.81 K at 50 % humidity, and
$K = 8k_g\ln(1 + B_M)/(\rho c_{p,g}Le)$.

### Balances

At steady state the scheme conserves to round-off, so the exchange summed over the cells must be the change of the
fluxes through the column:

- **Q3**: the heat given to the air is the fall of the energy of the drops, the heat of fusion and the recalescence
  included, to $8\times10^{-14}$;
- **Q2**: the mass and the energy, with the rates computed by the driver at each cell's state, to
  $1.2\times10^{-13}$.

Every run is also a fixed point: twice the iterations give the same fields.

### Where the order drops

- **The outlet.** A `400` outlet carries out the state of the last cell, so at steady state that cell holds the state of
  the outlet face, half a cell downstream of its centre. The driver compares it there. It also changes the slopes of the
  cells before it: their error is first order, up to 7.5 % of the change over a cell in the next one, and fades within a
  few cells. The orders leave out the last eight cells, which have their own bound (10 %).
- **The maximum of the bulk density in Q2.** The drops slow down, which raises it, then evaporate, which lowers it. Van
  Leer's limiter is first order at that maximum, so the order is taken on the mean error.
- **The inlet flux in Q2.** The Saurel flux carries the injected state at the mean of the velocities on the two sides of
  the face. Where the drops slow down at the inlet, the prescribed flux enters to second order only: 0.037 % low with
  100 cells, 0.0023 % with 400. The balances take the number flux that enters.
- **The front in Q3 and Q4** falls in one cell, so the states after it are first order.
