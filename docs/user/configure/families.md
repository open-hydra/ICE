# Families & Closures

ICE solves the drops as one or more **families**. A family is a population of drops of one material with its own state
on the mesh. Its **closure** sets how much of the drops' velocity spread it carries.

## Declaring families

One `[ICE-FamilyN]` section per family, numbered from 1. ICE stops at the first missing number, and a file with no
family stops the run.

```ini
[ICE-Family1]
closure = MK

[ICE-Family2]
closure = AG
```

| Key | Values | Required |
|---|---|---|
| `closure` | `MK`, `IG`, `AG` | yes |

The families share the mesh, the gas field and the scheme. Each has its own state, and they do not interact, except
for the [generated mass](../../theory/physics/combustion/generated-mass.md) a burning family can give another. A polydisperse
cloud is one family per size.

## Choosing the closure

```mermaid
flowchart TD
    q1{"Can drops of one cell<br/>move at different velocities?<br/>(crossing jets, rebounds,<br/>drops from several sources)"}
    mk["MK<br/>one velocity per cell"]
    q2{"Is the spread the same<br/>in every direction?"}
    ig["IG<br/>one dispersion P"]
    ag["AG<br/>a dispersion tensor P_ij"]
    q1 -- no --> mk
    q1 -- yes --> q2
    q2 -- yes --> ig
    q2 -- "no, or not known" --> ag
```

| Closure | Velocities in a cell | Variables | Two crossing streams | Default Riemann solver |
|---|---|---|---|---|
| `MK`, monokinetic | one | 6 | merge into a $\delta$-shock | `Saurel` |
| `IG`, isotropic Gaussian | spread equally in every direction | 7 | merge, then spread as one jet | `Rusanov` |
| `AG`, anisotropic Gaussian | spread differently by direction | 12 | cross, diffused | `Rusanov` |

- **MK** is the cheapest and right for a cloud that follows the gas, or one stream. Where streams cross it piles them
  up into one.
- **IG** and **AG** add a velocity dispersion that acts like a pressure, with its own signal speed. AG lets two streams
  cross; it costs twice MK's variables.
- `riemann-solver = Saurel` works with MK only: ICE refuses it for an IG or AG family
  ([Numerics](numerics.md#riemann-solver)).
- A coupled IG or AG run with `RK2` wants `tau-factor = 0.5` ([Time Step](../advanced/time-step.md)).

The equations of each closure are in [Governing Equations](../../theory/physics/governing-equations/closures.md), and
the crossing-jets test in [Crossing Jets](../../vv/crossing-jets.md).

## The material of each family

The phase file says which families each material makes:
[Families and materials](../phase.md#families-and-materials).
