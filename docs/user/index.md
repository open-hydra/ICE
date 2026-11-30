---
title: User Guide
---

# User Guide

This guide follows the order in which you work: prepare a case, configure it, run it, restart it, and tune it. Each
step has its own section in the sidebar.

<div class="grid cards" markdown>

-   :material-folder-open-outline:{ .lg .middle } __1. Prepare a Case__

    ---

    The materials, the mesh and initial state, the gas field and the boundary conditions, in `INPUT/`

    [:octicons-arrow-right-24: The case directory](case-directory.md)

-   :material-cog-outline:{ .lg .middle } __2. Configure__

    ---

    `input.ini`: the families of drops, the models and their constants, the numerics, the output

    [:octicons-arrow-right-24: Configure](configure/index.md)

-   :material-play:{ .lg .middle } __3. Run__

    ---

    Launch ICE, read its report, choose ranks and threads

    [:octicons-arrow-right-24: Run a case](run-a-case.md)

-   :material-restart:{ .lg .middle } __4. Restart__

    ---

    Continue from a saved solution

    [:octicons-arrow-right-24: Restart](restart.md)

-   :material-tune:{ .lg .middle } __5. Advanced Setup__

    ---

    The time step, residual smoothing, grid levels

    [:octicons-arrow-right-24: Advanced setup](advanced/index.md)

-   :material-format-list-bulleted:{ .lg .middle } __Reference__

    ---

    Every `input.ini` key, and the exact format of each file

    [:octicons-arrow-right-24: Parameter registry](reference/registry.md)

</div>

New to ICE? Start with [Getting Started](../getting-started/index.md), then follow the
[Quick Start](../getting-started/quick-start.md).

## I want to…

| I want to… | Go to |
|---|---|
| Know what a case directory holds, and how its files are named | [Case Directory](case-directory.md) |
| Describe the materials and their properties | [Phase & Material Data](phase.md) |
| Prepare the mesh and the initial state | [Initial Conditions](initial-conditions.md) |
| Couple the drops to a gas | [Gas Field & Coupling](gas-field.md) |
| Set up the boundaries | [Boundary Conditions](boundary-conditions.md) |
| Switch on a model or an option | [Configure](configure/index.md) |
| Declare the families of drops and choose MK, IG or AG | [Families & Closures](configure/families.md) |
| Give the materials, or groups of one substance, different models | [Physical Models](configure/models.md#models-of-each-material) |
| Know where a constant comes from | [Material Constants](configure/constants.md) |
| Run a prepared case | [Run a Case](run-a-case.md) |
| Use MPI and OpenMP | [Parallel Execution](parallel.md) |
| Check the startup report, or time a run | [Log & Timing](log.md) |
| Continue from a saved solution | [Restart](restart.md) |
| Choose `cfl`, residual smoothing or grid levels | [Advanced Setup](advanced/index.md) |

## Reference

Exact formats and values, for looking things up:

- [Parameter Registry](reference/registry.md): every key, its default and its allowed values, generated from
  the code.
- [Initial-Condition Format](reference/initial-conditions.md)
- [Boundary-Condition Records](reference/boundary-conditions.md)
- [Phase & Property Files](reference/phase-format.md)
- [Parallel Scaling & Memory](reference/parallel.md)
