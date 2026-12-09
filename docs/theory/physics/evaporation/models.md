# Evaporation Models

|  Model | $\dot m$ | Gas-side heat |
|---|---|---|
| **d2-law** | $-2\pi d\,\dfrac{k_g}{c_{p,g}}\ln(1+B_T)$, with $B_T = c_{p,g}(T_g-T_p)/L_v$ | Nusselt |
| **CEM** | $-\pi d\,\rho_g D_v\,Sh\,\ln(1+B_M)$, $Sh = 2+0.6\,Re^{1/2}Sc^{1/3}$ | Nusselt |
| **CEM-B** | CEM with $\rho_g$, $\mu_g$, $k_g$ re-evaluated at the 1/3-rule film temperature | Nusselt |
| **ASM** | CEM with $Sh^\star = 2 + (Sh_0-2)/F(B_M)$, $Sh_0$ Frössling, $F(B)=(1+B)^{0.7}\ln(1+B)/B$ | its own |
| **TC** | $-\pi d\,\rho_g D_v\,Sh\,\hat m$, $\hat m$ from a monotone transcendental solved by Newton | its own |

- `d2-law` is the classical Godsave-Spalding stagnant-film rate, the only model driven by the thermal Spalding number.
- `CEM` adds the Ranz-Marshall convective correction; `CEM-B` adds the Hubbard film rule on top.
- `ASM` (Abramzon-Sirignano) and `TC` (Tonini-Cossali) compute the gas-side heat inside their own film, Stefan flow
  included. That heat replaces the Nusselt one.

## Non-equilibrium interface

The Langmuir-Knudsen interface (Miller-Harstad-Bellan model M2) replaces the equilibrium surface condition. A Knudsen
layer lowers the surface mole fraction in proportion to the evaporation rate itself:

$$
X_s = X_{s,eq} - \frac{2L_K}{d}\beta, \qquad
\beta = -\frac{\dot m\,Pr}{2\pi\mu_g d}.
$$

$\alpha_e$ in $L_K$ is the accommodation coefficient. The relation is implicit in $\dot m$; a damped fixed-point
iteration solves it. Since $L_K/d$ grows as the drop shrinks, the effect grows over a drop's life.

## Stefan blowing

The outgoing vapour thickens the thermal film and reduces the convective heat by the Miller-Harstad-Bellan factor

$$
f_2 = \frac{b}{e^{b}-1}, \qquad b = -\frac{3}{2}\,Pr\,\tau_p\,\frac{\dot m}{m_p}.
$$

It applies only where the Nusselt correlation is in use, so not under `ASM` and `TC`. $f_2 \to 1$ as the rate
vanishes.

!!! note "`d2-law` with $Nu = 2$ and blowing keeps the drop temperature fixed"
    Substituting the $d^2$-law rate into $b$ cancels every property and leaves $b = \ln(1+B_T)$, so
    $f_2 = \ln(1+B_T)/B_T$. The blown convective heat $2\pi d k_g (T_g-T_p) f_2$ then equals the latent sink
    $-\dot m L_v$ exactly, for any gas, material and drop temperature. The drop temperature stays fixed and the
    textbook $d^2$ law is reproduced exactly:
    [case F](../../../vv/verification/phase-change.md#an-exact-check-with-nothing-frozen) uses this as its sharpest check.
