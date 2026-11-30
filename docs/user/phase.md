# Phase & Material Data

The drops are made of one or more **materials**. The phase file names them, and the property table gives their
properties against temperature. This page says which files a case needs and how the materials map onto the families;
the exact layouts are in [Phase & Property Files](reference/phase-format.md).

## The phase file

`INPUT/phase.txt`, written by ATLAS:

```text
condensed-dispersed phase
water 1 latent-heat=2.4535e6 vapour-molar-mass=18.015 T-melt=273.15 h-fus=3.334e5 cp-solid=2100
alumina 2 T-melt=2327 h-fus=1.07e6 cp-solid=1360
```

The first line names the phase type. Each further line is a material: its **name**, its number of **groups** (the
families it makes, as [below](#families-and-materials)), and its constants as `key=value`, in
any order. The keys are those of `input.ini`, but for `density` and `specific-heat`, which belong to the property
table. **0 means "not given"**, as a missing key does. Constants of a model that is off are not used.

What stops the run is in [Phase & Property Files](reference/phase-format.md#what-ice-checks-in-the-phase-file).

## Families and materials

Each family is made of one material. The [phase file](#the-phase-file) gives each material a number of groups,
and the families take the materials in order:

```text
condensed-dispersed phase
A 1
B 2
```

Here family 1 is material A, and families 2 and 3 are material B. The groups must add up to the number of families.
Without the phase file every family is made of one material.

| Families | Phase file | Property table |
|---|---|---|
| any number, one material | optional | optional |
| several materials | one line per material | required, one zone per material ([Phase & Property Files](reference/phase-format.md#the-property-table)) |

Each family takes its initial state from `ic.tec` ([Initial Conditions](initial-conditions.md#variable-order)) and
its inlets from its own copy of the boundary table ([Several families](reference/boundary-conditions.md#several-families)).

A material whose line asks for solidification adds two variables to each of its families
([Solidification](../theory/solidification.md)).

## Constants and tabulated properties

A material's properties come from two places: the property table gives them against temperature, and the constants of
`input.ini` or of the phase file give one value per material.

```mermaid
flowchart LR
    keys["constants<br/>input.ini, or the phase file"]
    table["properties.dat<br/>one zone per material,<br/>columns against T"]
    mat(("a material's<br/>properties"))
    keys --> mat
    table --> mat
```

| Material | Property table |
|---|---|
| one | optional: without it, `density` and `specific-heat` of `[ICE-Phase]` |
| several | required, one zone per material |
