# Drag, Heat & Radiation

## Drag and heat transfer

!!! example "Switch it on"
    ```ini
    [ICE-Physics]
    drag          = Schiller-Naumann
    heat-transfer = Ranz-Marshall
    ```

Both apply to every family, and **a coupled run needs both**: if either is left at `none`, the run stops and lists the
valid names.

| Key | Values | Off |
|---|---|---|
| `drag` | `Newton`, `Stokes`, `Schlichting`, `Schiller-Naumann`, `Wen-Yu`, `Putnam`, `Clift-Gauvin`, `Morsi-Alexander`, `Carlson-Hoglund`, `Henderson`, `Crowe`, `Hermsen` | `NoDrag` |
| `heat-transfer` | `Stokes`, `JAXA1`, `JAXA2`, `JAXA3`, `JAXA4`, `Ranz-Marshall`, `Kavanau-Drake` | `NoHeat` |

`NoDrag` and `NoHeat` switch the exchange off on purpose. The word `Chang` is refused with a pointer to `JAXA3`, which
is its formula. The correlations are in [Exchange with the Gas](../../theory/physics/exchange/index.md).

## Radiation

!!! example "Switch it on"
    ```ini
    [ICE-Phase]
    emissivity = 0.3          ; one value per material
    ```

There is no model key: the emissivity of each material decides.

| Value | Effect |
|---|---|
| 0 (default) | no radiation |
| between 0 and 1 | a grey body of that emissivity, against the local gas temperature |
| above 1 | cut to 1, with a warning |
| negative | the run stops |

Without the constant, an `Emissivity` column of the property table gives it. With both, `emissivity` of `input.ini` is
used, 0 included, with a warning.
