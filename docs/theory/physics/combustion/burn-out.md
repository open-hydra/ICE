# Burn-out

A material with no residue burns out. The number of drops has no sink in the equations, so the last drops of a cell
must leave together. ICE removes them in two ways, depending on the run.

**Time-accurate runs.** After the last stage of a step, a cell whose drops are burning is emptied when

- its drops are at or below the removal size (a diameter, or else a drop mass of $10^{-20}$ kg), or
- the step burnt as much as was left.

Every primitive goes to the empty state except the velocity, which stays: the flux upwinds at the mean of two cells'
velocities, and an emptied cell at rest would halve its inflow. What the cell held is kept as an amount for the gas
(`removed`); a coupler takes it and hands it to its gas over its own steps. Nothing is lost.

**Steady runs.** A removal at once has no fixed point, so the removal becomes a sink on the flux instead. Of what
leaves a cell whose burning drops are smaller than the removal size, a fraction $f$ burns at the cell's exit and goes
to the gas like any burn. $f$ rises as a cubic in the diameter, from 0 at 1.0 times the removal size to 1 at 0.9 times
it, so no cell's outflow jumps at a threshold. The flux of a face next to such a cell is blended toward its
first-order value by $f$.

A drop that does not burn is never removed, whatever its size.
