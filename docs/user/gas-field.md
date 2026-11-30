# Gas Field & Coupling

A gas field makes the drops exchange momentum, heat and mass with a gas. Without one, the cloud moves alone.

## Standalone or coupled

There is no key for it: **the gas field decides**.

```mermaid
flowchart TD
    q{"INPUT/gas.tec<br/>exists?"}
    alone["Standalone<br/>the cloud moves with no exchange:<br/>no drag, no heat, no mass"]
    coupled["Coupled (one way)<br/>the drops exchange momentum, heat<br/>and mass with a frozen gas field"]
    q -- no --> alone
    q -- yes --> coupled
    coupled --> need["drag and heat-transfer<br/>are required"]
```

| | Standalone | Coupled |
|---|---|---|
| Switched on by | no gas file | `INPUT/gas.tec` (`.szplt` or `.vtm` after `ic-format`) |
| Exchange models | not read | `drag` and `heat-transfer` required, the others as asked ([Physical Models](configure/models.md)) |
| The gas | none | read once, never changed by ICE |
| `tau-factor` | not used | bounds the step by the relaxation time ([Time Step](advanced/time-step.md)) |

`gas-path` in `[ICE-IO]` changes the folder ICE looks in (default `INPUT/`). Inside hydra, the coupler hands ICE the
gas at every step instead: see [Coupling Interface](../development/coupling.md).

## The gas file

`INPUT/gas.tec` is read only if it exists, and its presence switches the exchange
with the gas on. It must match the mesh block by block, with ten variables per cell:
density, the three velocity components, temperature, $R$, $\gamma$, thermal
conductivity, viscosity and a time step. ICE reads it once and never changes it.
