# Shock Detector

The shock detector lowers the reconstruction to first order at a shock. Its sensor is a normalised second difference
of the density,

$$
s = \max_{d}\ \left|\frac{\rho_{d+1} - 2\rho + \rho_{d-1}}{\rho_{d+1} + 2\rho + \rho_{d-1}}\right|,
$$

from which the weight multiplying every limited slope is

$$
\beta = \begin{cases}
1 - \tanh\!\big(10\,\varphi^3\big),\quad \varphi = s\,\Delta, & s < 1/\Delta \\[2pt]
0, & \text{otherwise}
\end{cases}
\qquad \Delta = 20 .
$$

So:

| Flow | $\beta$ | Scheme |
|---|---|---|
| smooth ($s = 0$) | 1 | plain MUSCL |
| steepening ($0 < s < 1/\Delta$) | falls continuously | between the two |
| shock ($s \ge 1/\Delta$) | 0 | first order |

Which weight a face takes:

- a face inside a block, or between two connected blocks (`101`, `201`): the smaller of its two cells',
  $\min(\beta_L, \beta_R)$. This treats a face the same from both sides and keeps mirror-image flows symmetric to
  round-off;
- a face on a physical boundary, and a chimera face (`102`), whose ghost is a blend of donor cells: its own cell's.

**Differences from the original.** The form is that of Tramel, Nichols and Buning (AIAA 2009-3988, eqs. 29-30), with
two changes:

- There $\varphi = s/\Delta$, which with $\Delta = 20$ makes the weight a switch: 1 below the threshold $1/\Delta$
  and 0 above. ICE takes $\varphi = s\,\Delta$, which keeps the threshold but spreads the fall of $\beta$ over
  $0 \le s < 1/\Delta$, down to $1 - \tanh 10$ ($4\times10^{-9}$) at the threshold.
- The paper thickens the sensor over the 27 cells around a cell (its eq. 31); ICE uses the face rule above instead.

**Why a continuous weight.** With a switch, the cells near the threshold flip from one iteration to the next, and a
steady residual levels off instead of falling. The price is a little more dissipation below the threshold: on the AG
crossing jets, the RMS distance to the exact solution grows from $2.7\times10^{-2}$ to $2.8\times10^{-2}$ kg/m³.

**Several blocks.** A domain split into connected blocks gets the same weights as in one block. The two runs differ by
round-off only, which the detector can amplify where the crossing jets collide: $2\times10^{-9}$ of the peak density
after 5000 iterations ([Multi-block and MPI](../../../vv/multiblock-mpi.md)). Blocks joined by chimera faces still differ
where the detector acts at the interface.

**When to use it.** On the [crossing jets](../../../vv/crossing-jets.md) the detector lets the MK and AG runs converge,
keeps the AG pressure tensor off its floor in the nearly empty cells around the jets, and keeps AG from gathering mass
on either side of the crossing. It costs accuracy where the flow is smooth: without it MK and AG are nearer their exact
solutions, but neither converges (MK's residual stalls, AG's cycles). The crossing-jets tests run without it, for all
three closures.
