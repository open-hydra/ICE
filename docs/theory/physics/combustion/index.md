# Combustion

A burning drop loses its mass to the gas and gives it the heat of reaction. The symbols are those of
[Exchange with the Gas](../exchange/index.md#notation).

!!! info "Switching it on"
    `combustion = direct` or `Beckstead` in `[ICE-Physics]`, its constants in `[ICE-Combustion]`: see
    [Combustion](../../../user/configure/combustion.md).

ICE has two burning models. Each material burns on its own.

| | Direct | Beckstead |
|---|---|---|
| Source | Gallier & Godfroy (2009) | Beckstead (2005), as IGLOO's parcels |
| Burns from | the burning temperature $T_{sat}$ | the ignition temperature $T_{ign}$ |
| Rate | $d^2$ law, with the heat of reaction in the transfer number | $d^n$ law |
| Drop temperature while burning | constant | follows its heat balance |

Both end at a residue, or burn out completely ([burn-out](burn-out.md)). Both can make the oxide of a burning metal born
as drops of another family ([generated mass](generated-mass.md)).

## Ignition and extinction

A drop burns only while three conditions hold:

| Condition | Otherwise |
|---|---|
| it is hot enough: $T_p \ge T_{sat}$ (direct) or $T_p \ge T_{ign}$ (Beckstead) | it is inert: drag, convection and radiation heat it like any drop, until it ignites |
| it is larger than the residue, $d_p > d_{res}$ | it stops: an inert residue of that diameter remains, the alumina of an aluminium drop |
| direct: the gas is hot enough to keep it burning, $B > 0$ | it stops burning |

These switches act at the end of a stage, which costs a little accuracy: a drop that ignites keeps the temperature
it reached in that stage (up to $\Delta t\,\mathrm{d}T/\mathrm{d}t$ above $T_{sat}$), and a residue can be up to
$K\Delta t/(2 d_{res})$ smaller than $d_{res}$. The temperature is compared within $10^{-10}$ of $T_{sat}$, so that
round-off does not switch off a drop held there.

## The gas the burnt mass becomes

- **ICE running alone** takes the burning vapour to be the gas itself, as in the paper. The gas phase file must then
  declare one species.
- **A coupler that owns the gas** (hydra-MI2) tells ICE so before the set-up. ICE then reads no gas phase file, and the
  coupler gives the burnt mass the species of its reaction.
