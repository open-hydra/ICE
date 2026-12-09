# Physics

ICE carries a cloud of drops or particles as a continuum: a few fields per cell, governed by conservation laws, with
source terms for what the drops exchange with the gas.

| Topic | What it covers | Pages |
|---|---|---|
| Governing equations | the Eulerian state, the closures MK, IG and AG, energy and temperature | [The Eulerian Description](governing-equations/index.md), [Closures](governing-equations/closures.md), [Energy and Temperature](governing-equations/energy.md) |
| Exchange with the gas | the notation, drag, convective heat and radiation | [Exchange with the Gas](exchange/index.md), [Drag](exchange/drag.md), [Heat Transfer](exchange/heat.md) |
| Evaporation | the surface state, the evaporation models, conduction inside the drop, boiling | [Evaporation](evaporation/index.md), [Models](evaporation/models.md), [Conduction Inside the Drop](evaporation/internal-conduction.md), [Boiling](evaporation/boiling.md) |
| Solidification | supercooling, recalescence, freezing and melting | [Solidification](solidification.md) |
| Combustion | the direct and Beckstead models, burn-out, the generated mass | [Combustion](combustion/index.md), [Direct](combustion/direct.md), [Beckstead](combustion/beckstead.md), [Burn-out](combustion/burn-out.md), [Generated Mass](combustion/generated-mass.md) |
| Coupling with the gas | what the gas receives, the gas fraction, the shared step, stage by stage | [Coupling with the Gas](coupling.md) |

```mermaid
flowchart LR
    gas(("Gas"))
    drops(("Drops"))
    oxide(("Generated<br/>drops"))
    gas -- "drag, heat" --> drops
    drops -- "evaporation, combustion" --> gas
    drops -- "generated mass" --> oxide
```
