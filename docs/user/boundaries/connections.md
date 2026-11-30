# Connections & Chimera

`101` joins the faces of two blocks and `201` closes a periodic direction: the ghost cells come from the neighbouring
block, and the flux through the face is computed once, for both blocks. `102` joins blocks that overlap.

## Chimera (`102`) { #chimera }

ATLAS BCB finds the cells of an overlapping block that cover each ghost layer, and
writes their volume weights, which add up to 1 per layer. ICE blends these donor cells
in conservative variables, so the interpolation conserves mass, momentum and energy.

ICE stops at setup if the weights of a layer add up to nearly zero: ATLAS found no
donor for it. Partial coverage is **not** caught, because ATLAS normalises the weights
over the donors it did find. Check `chimera.log` from the BCB run.

[Chimera Overset](../../vv/chimera.md) shows the accuracy this reaches.
