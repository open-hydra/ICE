# Residual Smoothing

!!! example "Switch it on (steady runs)"
    ```ini
    [ICE-Numerics]
    time-accurate = false
    irs           = true
    irs-beta      = 0.5
    ```

Implicit residual smoothing widens the stability region, so a larger `cfl` becomes usable. It changes the transient,
so it belongs to steady runs: a time-accurate run with `irs = true` stops at set-up.
Theory: [Residual smoothing](../../theory/time-integration.md#residual-smoothing).
