# Direct Model

A burning drop vaporises at its saturation temperature, the vapour burns at once, and the heat of reaction goes to the
gas (Gallier & Godfroy, J. Propuls. Power 25(2), 2009, section II.A). It holds for any drop whose vapour burns in the
gas around it, not only aluminium.

**Burning rate.** The drop loses mass by the $d^2$ law of a vaporising drop, with the heat of reaction $Q$ in the
transfer number (unit Lewis number):

$$
\dot m = \pi d_p\,\frac{k_g}{c_{p,g}}\,Nu\,\ln(1 + B), \qquad
B = \frac{c_{p,g}\,(T_g - T_p) + Q}{L_v},
$$

with $L_v$ the material's latent heat at the burning temperature and $Nu$ from the chosen heat-transfer law. With
`Ranz-Marshall`, this is their eq. 4: the burning responds to the slip.

**Energy.** All the heat the drop receives feeds its vaporisation, $\dot Q = \dot m L_v$, so its temperature stays
constant while it burns. The gas receives, per unit volume and apart from the drag work,

$$
n\,\dot m\,\big(e_p(T_p) + \tfrac12|\mathbf u_p|^2 + Q\big).
$$

The first two terms are what the drops lose, as in evaporation. The heat of reaction $n\,\dot m\,Q$ is kept apart, in
the family's `heat` field: a gas of one species adds it to its energy, while a gas whose species carry their formation
enthalpies gains it from the change of species ([Coupling Interface](../../../development/coupling.md)).

**Burning time.** The number of drops does not change, so a drop shrinks as $d^2 = d_0^2 - K t$ with
$K = 8 k_g \ln(1 + B)/(c_{p,g}\,\rho_{al})$ at $Nu = 2$, and burns out in $d_0^2/K$ (their eq. 10).

!!! example "Aluminium"
    Gallier and Godfroy take $Q$ = 9.53 MJ/kg, $L_v$ = 10.8 MJ/kg and $T_{sat}$ = 2791 K.
