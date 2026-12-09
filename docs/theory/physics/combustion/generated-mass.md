# Generated Mass

A burning metal can make a condensed oxide, a material of another ICE family: the **generated mass**. ICE running
alone generates none. A coupler that knows the reaction declares it: the material the oxide is,
and $\nu_s$, the kilograms of oxide per kilogram burnt.

```mermaid
flowchart LR
    burn["Burning drops"]
    gas["Gas"]
    oxide["Generation family<br/>(oxide drops)"]
    burn -- "vapour, heat of reaction" --> gas
    gas -- "oxygen" --> oxide
    burn -- "ν<sub>s</sub> × burnt mass" --> oxide
```

The oxide takes its oxygen from the gas, so $\nu_s$ can exceed 1: aluminium makes 1.89 kg of alumina per kg burnt.

Drops that burn $\dot m_b$ per unit volume and time give the generation family, per unit volume and time,

$$
\dot M = \nu_s\,\dot m_b, \qquad \dot M\,\mathbf u_p, \qquad
\dot M\big(e_s(T_p) + \tfrac12|\mathbf u_p|^2\big), \qquad
\dot N = \frac{\dot M}{\tfrac{\pi}{6}\,\rho_s(T_p)\,d_s^3},
$$

its mass, momentum, energy and number of drops. The oxide is born with the burning drops' velocity and temperature;
$e_s$ and $\rho_s$ are its energy and density, and $d_s$ the diameter each oxide drop is born with.

**When it is born.** ICE steps its families one after the other, so the generated mass is collected first and born
afterwards:

1. In each stage of the burning family, the rates above are added to the step's sum with the weight the update gives
   the stage: $r_1$ (Euler), $(r_1 + r_2)/2$ (RK2), $r_1/6 + r_2/6 + 2r_3/3$ (RK3).
2. After every family has taken its step, the sum is born in the generation family:
    - in a time-accurate run, $\Delta t$ times it is added to the cells at once;
    - in a steady run, it becomes the births in force over every stage of the generation family's next step, so that
      the fixed point does not depend on either family's step.

Per cell and step, the generation family thus gains $\nu_s$ times the mass burnt, with that mass's momentum and the
birth energy. The gas does not receive it.

A burn-out (above) generates its oxide too, at the end of the step it ends. A coupler can also have mass born in a
family, the oxide of another solver's burning particles for instance. Both routes are described on the
[Coupling Interface](../../../development/coupling.md) page.
