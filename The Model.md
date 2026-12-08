# The Model

The compactified two-channel Kondo model can be written as
$$ H_"C-2CK" = J_1 bold(upright(S_f)) dot bold(upright(sigma)) + J_2 bold(upright(S_f)) dot bold(upright(tau)) + H_(c), $$
where $S_f$ is the impurity spin and $sigma,tau$ are the local spin and charge density of the conduction bath. $H_c$ is the kinetic energy of the non-interacting conduction bath. See the [[Overview|overview]] for why this model is interesting.

One can construct an Anderson model counterpart of this model:
$$ H_"C-AIM" = H_"AIM" + V_a (c^dagger_(0 arrow.b) + c_(0 arrow.b)) (c^dagger_(f arrow.b) - c_(f arrow.b))$$
where $H_"AIM" = H_c + V sum_sigma (c^dagger_(0 sigma)c_(f sigma) + "h.c.") + U (n_(f arrow.t) - 1/2) (n_(f arrow.b) - 1/2)$ is the single impurity Anderson model describing a correlated impurity hybridising with a conduction bath at half-filling. This can be verified by carrying out a Schrieffer-Wolff transformation on $H_"C-AIM"$ that integrates out the charge fluctuations of the impurity orbital.

- [ ] Introduce four Majorana at every site and show how they gather into one scalar and one vector under the transformation $sigma + tau$.
- [ ] Interpret the symmetry as $O(3)$ or $O(4)$ depending on the Hamiltonian.
- [ ] Complete Schrieffer-Wolff calculation.
