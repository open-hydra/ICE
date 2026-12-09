# Solidification

!!! example "Switch it on"
    ```ini
    [ICE-Physics]
    solidification = on

    [ICE-Solidification]
    T-melt   = 273.15
    h-fus    = 3.334e5
    cp-solid = 2100
    T-nuc    = 253.15
    ```

| Constant of `[ICE-Solidification]` | Meaning | Not given |
|---|---|---|
| `T-melt` | melting temperature [K] | the run stops |
| `h-fus` | heat of fusion [J/kg] | the run stops |
| `cp-solid` | specific heat of the solid [J/(kg K)] | the run stops |
| `T-nuc` | nucleation temperature [K], below `T-melt` | 0.8 `T-melt` |

- The liquid's specific heat and the density are the material's. The specific heat may vary with temperature (a `Cp`
  column); the density must be constant.
- The run stops on a `Density` column that varies, and on a material that also evaporates.
- Each family of the material carries two more variables, the frozen and the nucleated fractions, in its initial state
  ([Initial Conditions](../initial-conditions.md#variable-order)).
- The set-up prints each solidifying material's values.

Theory: [Solidification](../../theory/physics/solidification.md).
