# Combustion

!!! example "Switch it on"
    ```ini
    [ICE-Physics]
    combustion  = direct

    [ICE-Phase]
    latent-heat = 10.8e6

    [ICE-Combustion]
    T-burn = 2791
    q-comb = 9.53e6
    d-stop = 6e-5
    ```

| | `direct` | `Beckstead` |
|---|---|---|
| Burns from | the burning temperature | the ignition temperature `T-ign` |
| Rate | $d^2$ law, the heat of reaction in the transfer number | $d^n$ law |
| Drop temperature while burning | held at the burning temperature | follows its heat balance |

The constants, in `[ICE-Combustion]`:

| Constant | Meaning | Model | Not given |
|---|---|---|---|
| `q-comb` | heat of reaction per unit burnt mass [J/kg], 0 allowed | both | the run stops |
| `T-burn` | burning temperature [K] | `direct` | the run stops |
| `K-burn` | burning coefficient in pure oxidiser [m$^n$/s] | `Beckstead` | the run stops |
| `n-burn` | exponent of the $d^n$ law, between 0 and 3 | `Beckstead` | the run stops |
| `T-ign` | ignition temperature [K] | `Beckstead` | the run stops |
| `beta-part` | share of the heat of reaction the drop keeps, 0 to 1 | `Beckstead` | the run stops |
| `d-stop` | diameter of the inert residue [m] | both | none (also 0): the drop burns out |
| `d-burnout` | diameter at which the last drops of a cell are removed [m] | both | a drop mass of 1e-20 kg (also 0) |
| `d-gen` | diameter of the drops of the generated mass [m] | both | needed only when a coupler declares a generated mass |

`direct` also needs the latent heat at the burning temperature: `latent-heat` of `[ICE-Phase]`, or the `Lv` column of
the property table.

### The oxidiser in the gas

`Beckstead` burns at `K-burn` $X$, with $X$ the effective oxidiser mole fraction of the gas around the drops,
$X = \sum_s w_s X_s$. A coupler that knows the species of the gas (hydra) sets $X$ cell by cell from the weights $w_s$
of the reaction's oxidisers. Where the gas holds no oxidiser, the drops do not burn. ICE alone takes $X = 1$.

The constant `X-eff` was removed, and the run stops on it. A `K-burn` tuned together with `X-eff` must be multiplied
by it.

## Residue or burn-out

```mermaid
flowchart LR
    burn["burning drop"]
    q{"d-stop<br/>given?"}
    res["stops at d-stop:<br/>an inert residue stays"]
    out["burns out: the last drops<br/>of a cell are removed<br/>(below d-burnout)"]
    burn --> q
    q -- yes --> res
    q -- no --> out
```

A drop that does not burn is never removed. `d-stop` and `d-burnout` exclude each other: 0 in `input.ini` cancels the
one the phase file gives.
Theory: [Burn-out](../../theory/physics/combustion/burn-out.md).

!!! tip "Comparing with IGLOO"
    To compare a material with its IGLOO run, give `d-burnout` in both decks, at about 0.1 of the injected diameter:
    the removal then hands over a thousandth of the drop's mass.

## The generated mass

ICE running alone generates none. Inside hydra, a coupler that knows the reaction declares it, and the oxide of the
burning drops is born in another family, with the diameter `d-gen`
([Generated mass](../../theory/physics/combustion/generated-mass.md)).

## The gas the burnt mass becomes

ICE running alone takes the burnt vapour to be the gas itself, so the gas phase file must declare one species:
`INPUT/<gas-phase>-phase.txt` with `gas-phase` in `[ICE-Parameters]`, else `INPUT/phase.txt`. It cannot be the file
of the drops: name one of the two phases ([Names of the files](../case-directory.md#names-of-the-files)). For
example, with `gas-phase = gas`, `INPUT/gas-phase.txt` written by hand:

```text
ideal-gas phase
GAS 30.14
```

Inside hydra the coupler owns the gas, and ICE reads no gas phase file.

## What stops the set-up

- a burning material that also evaporates or solidifies;
- a constant its model needs and that is not given;
- `d-stop` beside `d-burnout`;
- with ICE running alone, a gas phase file that does not declare one species, or that is also the file of the drops.

Theory: [Combustion](../../theory/physics/combustion/index.md).
