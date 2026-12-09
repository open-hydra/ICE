# Conduction Inside the Drop

By default (`ITC`) a drop has one uniform temperature. Under `P2T` its temperature is parabolic in the radius
(Dombrovsky & Sazhin 2003):

$$
T(r) = T_c + (T_s - T_c)\,(r/R)^2, \qquad \bar T = \frac{2T_c + 3T_s}{5}.
$$

**Surface temperature.** The heat the liquid conducts inward at the surface is the heat the surface absorbs. That
balance fixes $T_s$:

$$
T_s - \bar T = \frac{\dot Q_{net}(T_s)}{10\pi\,k_{eff}\,d}, \qquad
\dot Q_{net}(T) = \dot Q_g(T) + \dot Q_r(T) + \dot m(T)\,L_v(T),
$$

where $\dot Q_g = \pi d\,k_g\,Nu\,(T_g - T)$ is the convective heat (times $f_2$ with Stefan blowing, or the model's
own heat under ASM and TC), $\dot Q_r$ the radiative exchange, and $\dot m$ the evaporation rate with the surface
state at $T$.

**Circulation inside the drop.** A drop in a slip flow circulates inside, which raises its effective conductivity to
$k_{eff} = \chi\,k_l$ (Abramzon & Sirignano 1989, eqs. 30, 32, 39):

$$
U_s = \frac{12.69}{32}\,|\Delta u|\,\frac{\mu_g}{\mu_l}\,\frac{Re^{1/3}}{1 + B_M}, \qquad
Pe_L = \frac{U_s\,d\,\rho_l\,c_l}{k_l}, \qquad
\chi = 1.86 + 0.86\tanh\left[2.245\log_{10}\frac{Pe_L}{30}\right],
$$

with $\chi = 1$ without slip. $k_l$ and $\mu_l$ are the liquid conductivity and viscosity (`k-liq`, `mu-liq`, or the
`Conductivity` and `Viscosity` columns). $\rho_l$, $c_l$ and $k_l$ are taken at $\bar T$, and $\mu_l$ at the surface
temperature, as Abramzon & Sirignano do.

**How $T_s$ is found.** Brent's method solves the balance, to $4\varepsilon$ in at most 100 evaluations. The
bracket starts between $\bar T$ and $\bar T + \dot Q_{net}(\bar T)/(10\pi k_{eff} d)$ and widens to $T_g$ for a heated
drop, or to the low end for a cooled one. Every gas-side quantity then takes $T_s$: $p_{sat}$, $Y_s$, $B_M$, $L_v$ and
$c_{p,v}$, the convective and radiative heats, and the temperature ratio of the drag laws. The density, the diameter
and the energy stay at $\bar T$.

**A closed form.** At $Re = 0$ without mass transfer, $T_s = (5\bar T + \zeta T_g)/(5 + \zeta)$ with
$\zeta = Nu\,k_g/(2k_l)$, and $\bar T$ relaxes with the time constant $\tau_{ITC}(1 + \zeta/5)$.

**Edge cases.**

- A cell below the empty-cell density keeps $T_s = \bar T$.
- A surface balance with no root gives $T_s$ = NaN. The run then stops on the invalid state after the update and
  names the cell: ICE has no step rejection to retry it with.
