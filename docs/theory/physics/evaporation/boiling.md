# Boiling

By default (`clamp`) the surface vapour fraction stays below 1 at any temperature. Under `ZGR` (Zuo, Gomes & Rutland
2000) a drop **boils** once its mean temperature reaches the boiling temperature at the gas pressure,
$\bar T \ge T_B(p)$ with $p = \rho_g R_g T_g$. $T_B$ inverts the Clausius-Clapeyron curve,

$$
T_B = \left(\frac{1}{T_{boil,1}} - \frac{\mathcal{R}}{L_v M_v}\ln\frac{p}{p_{atm}}\right)^{-1},
$$

with $T_{boil,1}$ the boiling temperature at one atmosphere, on the same curve:
$1/T_{boil,1} = 1/T_{boil} + \ln(p_B/p_{atm})\,\mathcal{R}/(L_v M_v)$. With a `Psat` column, $T_B$ inverts the column
instead: a column below $p$ at its last node has no boiling regime, and one at or above $p$ at its first node gives
$T_{min}$.

Below $T_B$ the material's evaporation model runs as usual.

While the drop boils, its surface sits at $T_B$ and two mechanisms vaporise it.

**The flash, fed by the superheat.** With $\Delta T = \bar T - T_B$ and $\Delta T_f = \max(\Delta T, 0.5\ \mathrm{K})$,

$$
G_f = \frac{\alpha_s\,\Delta T_f\,\pi d^2}{L_v}, \qquad
\alpha_s = 760\,\Delta T_f^{0.26}\ (\Delta T_f < 5),\quad 27\,\Delta T_f^{2.33}\ (< 25),\quad
13800\,\Delta T_f^{0.39}\ \mathrm{W\,m^{-2}\,K^{-1}}.
$$

A `P2T` drop takes its parabolic conduction instead, $G_f = 10\pi k_l d\,\Delta T_f/L_v$.

**The heat from the gas**, through the film the vapour blows. With $A = c_{p,g}(T_g - T_B)/L_v$, the film
conductivity $k_f = k_g (T_f/T_g)^{0.7}$ at $T_f = T_B + (T_g - T_B)/3$, and $B = \pi k_f d\,Nu/c_{p,g}$, the
heat-fed rate $G$ solves

$$
G\,(1 + G_f/G) = B\ln\big(1 + A(1 + G_f/G)\big)
$$

($G = 0$ for $A \le 0$). With $S = G + G_f$ the drop then loses mass and receives heat as

$$
\dot m = -S, \qquad \dot Q_s = \frac{S\,c_{p,g}(T_g - T_B)}{e^{S/B} - 1},
$$

$\dot Q_s$ replacing the convective heat. It is negative for a gas colder than $T_B$ and 0 at $T_g = T_B$, the
adiabatic flash. $L_v$ and the radiative exchange are taken at $T_B$; the interface and blowing models do not act while
the drop boils.

!!! warning "The time step near the boiling temperature"
    Just below $T_B$ the evaporation rate is far larger than just above it. On a 20 µm water drop in a gas at $T_B$,
    $d\bar T/dt = -7.7\times10^6$ K/s at $10^{-6}$ K below, against $-24$ K/s at 0.1 K above. A step that carries a
    drop across $T_B$ overshoots, the more the longer the step, and can even leave a negative density.

    Under `ZGR`, ICE watches the fraction $\Delta t\,|S_1|/\rho_p$ of a cell's drop mass that one step removes. The
    first time it exceeds 0.5 for a family, ICE warns once:

        [WARNING] boiling = ZGR, family <p> (material <m>, rank <r>): at iteration <n>, time <t>, a step removes <f> of a
        cell's drop mass (more than 0.5): the step does not resolve the evaporation at the boiling temperature and the
        result is not trusted; lower dt-max

    The run goes on. The warning has two causes: a drop crossing $T_B$ with too long a step, or a cell whose drops
    evaporate completely within one step. In the first case the solution is not to be trusted: lower `dt-max`. On the drop above, the fraction is 0.012 at `dt-max` = 1e-6 s and 0.37 at 4e-5 s, where the result is
    still right; at 5e-5 s it is 0.57 and the mean temperature undershoots to 382 K.
