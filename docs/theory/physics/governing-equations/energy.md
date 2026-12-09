# Energy and Temperature

In all three closures the particle temperature enters through the internal energy per
unit mass $e(T_p)$ of the condensed material. With a constant specific heat $c_s$, the
`specific-heat` of `[ICE-Phase]` or a constant `Cp` column of the
[property table](../../../user/reference/phase-format.md#the-property-table), it is $e = c_s T_p$, and
$T_p$ follows from the energy variable in one division. With a `Cp` column that varies, it
is the table's enthalpy less the value its first segment extrapolates to at 0 K,

$$
e(T) = h(T) - h_{off}, \qquad
h_{off} = h(T_{min}) - T_{min}\,\big[h(T_{min}+1) - h(T_{min})\big],
$$

linear between the rows, continued down to $e(0) = 0$ along the first segment and above
$T_{max}$ along the last one. $T_p$ is recovered by inverting that line, which increases
with $T$, with a bisection on the rows. $e$ is then the integral of the tabulated $c_s$:
it does not depend on the datum of the enthalpy column, and an empty cell keeps a
temperature near zero, as it does with a constant $c_s$.

A family of a solidifying material carries $\rho_p f$ and $\rho_p \chi$ after $n_p$, the frozen and nucleated
fractions, and its energy per unit mass includes the latent part, $e = c_l T_p - f\,L(T_p)$; $T_p$, $f$ and $\chi$
follow from the energy and the transported $\chi$ (see [Solidification](../solidification.md#liquid-plateau-or-solid)).
