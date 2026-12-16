# Drag

The drag coefficient $C_d$ sets the relaxation time of the drops,

$$
\tau_p = \frac{8\,\rho_{al}(T_p)\,R_p}{3\,\rho_g\,C_d\,|\Delta\mathbf u|}.
$$

The drops relax toward the gas velocity at that rate:

$$
\mathbf S_{\rho_p \mathbf u} = \rho_p \frac{\mathbf u_g - \mathbf u_p}{\tau_p},
$$

and the energy equation gains the matching work, $\rho_p\,\mathbf u_p\cdot(\mathbf u_g-\mathbf u_p)/\tau_p$.
With $C_d = 24/Re$ the relaxation time is exactly Stokes's, $\rho_{al}d_p^2/(18\mu_g)$.

| Name | $C_d$ | Notes |
|---|---|---|
| `Newton` | $0.45$ | Constant |
| `Stokes` | $24/Re$ | Creeping flow |
| `Schlichting` | $\frac{24}{Re}\left(1 + \frac{3}{16}Re\right)$ | Oseen correction |
| `Schiller-Naumann` | $\frac{24}{Re}\left(1+0.15\,Re^{0.687}\right)$ | Standard sub-critical fit |
| `Wen-Yu` | Schiller-Naumann for $Re \le 1000$, else $0.43$ | |
| `Putnam` | $\frac{24}{Re}\left(1+\frac{1}{6}Re^{2/3}\right)$ for $Re < 1000$, else $0.4392$ | |
| `Clift-Gauvin` | $\frac{24}{Re}\left(1+0.15Re^{0.687}+\frac{0.0175\,Re}{1+4.25\times10^{4}Re^{-1.16}}\right)$ | Valid through the drag crisis |
| `Morsi-Alexander` | $a_1 + a_2/Re + a_3/Re^2$ | Piecewise over eight $Re$ ranges; the first is exactly Stokes |
| `Carlson-Hoglund` | Wen-Yu times a rarefaction and compressibility factor in $Ma$ and $Re$ | |
| `Henderson` | Separate subsonic and supersonic fits, linearly bridged over $1 < Ma < 1.75$ | The bridge is continuous at both ends |
| `Crowe` | Wen-Yu blended towards $C_d = 2$ by $Ma$, with a $\tanh(\log_{10} Re)$ function | |
| `Hermsen` | Same structure as Crowe with a rational $Re$ function | |
| `NoDrag` | $0$ | No momentum exchange; the relaxation time is infinite |

!!! note "Henderson's supersonic fit"
    For $Ma \ge 1.75$, with $S = Ma\sqrt{\gamma/2}$,

    $$
    C_d = \frac{0.9 + \dfrac{0.34}{Ma^2} + 1.86\sqrt{\dfrac{Ma}{Re}}\left(2 + \dfrac{2}{S^2}
          + \dfrac{1.058}{S}\sqrt{T_r} - \dfrac{1}{S^4}\right)}{1 + 1.86\sqrt{Ma/Re}},
    $$

    which tends to $0.9 + 0.34/Ma^2$ in the continuum ($Re \to \infty$) and to the bracket in free-molecule flow
    ($Re \to 0$). Over $1 < Ma < 1.75$, $C_d = C_d(1) + \frac{4}{3}(Ma - 1)\left[C_d(1.75) - C_d(1)\right]$. These are
    eqs. (2) and (3) of Henderson (AIAA Journal 14(6), 1976), who gives Mach 6 as the upper end of the fit; Shimada
    (2006, eq. 20) places $-1/S^4$ outside the bracket, and prints $3/4$ for $4/3$ in its eq. 22.

Verification: [case A](../../../vv/verification/exchange.md#a-relaxation-under-stokes-drag) checks the Stokes limit, and
[case D](../../../vv/verification/exchange.md#d-every-drag-correlation) checks every correlation, including transonic and
supersonic slip for the four with a compressible branch. The unit test `DragHendersonUnit` checks `Henderson` against
the form above, typed from the paper, and against its two limits.
