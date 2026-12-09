# Beckstead Model

At and above the ignition temperature $T_{ign}$ the drop burns by Beckstead's $d^n$ law, as IGLOO's parcels do:

$$
d^n = d_0^n - K X_{eff}\,t, \qquad \dot m = \rho_{al}\,\frac{\pi K X_{eff}}{2 n}\,d^{\,3-n},
$$

with $K$ the burning coefficient in pure oxidiser, $n$ the exponent (between 0 and 3) and
$X_{eff} = \sum_s w_s X_s$ the effective oxidiser mole fraction of the gas of the cell, which a coupler gives from the
weights $w_s$ of the reaction's oxidisers (1 for ICE alone; for aluminium, O$_2$ 1, H$_2$O 0.6, CO$_2$ 0.22, Beckstead 2005).

- The law has no latent sink: the drop exchanges heat with the gas as an inert drop does.
- The drop keeps a share $\beta$ of the heat of reaction, which heats it; the gas pays that share through the drop's
  energy.
- ICE does not model the material a burning drop carries (IGLOO's carried material, an oxide cap for instance).
