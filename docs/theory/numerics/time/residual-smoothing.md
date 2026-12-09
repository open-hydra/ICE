# Residual Smoothing

Implicit residual smoothing filters the residual after it is formed and before the state is updated. It is a Jacobi
solve of

$$
\tilde{\mathcal R}_i - \beta\big(\tilde{\mathcal R}_{i-1} - 2\tilde{\mathcal R}_i + \tilde{\mathcal R}_{i+1}\big) = \mathcal R_i,
$$

direction by direction, with a free coefficient $\beta$ and two Jacobi iterations per direction. The residual's ghost
cells take zero-gradient values, held fixed across the iterations.

Smoothing widens the stability region, so a larger CFL number becomes usable. It also changes the answer, so it belongs
to steady runs, not time-accurate ones.
