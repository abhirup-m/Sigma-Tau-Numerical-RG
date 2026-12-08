# The Model

The standard two-channel Kondo model,
$$ H_"2CK" = J_1 bold(upright(S_f)) dot bold(upright(sigma_1)) + J_2 bold(upright(S_f)) dot bold(upright(sigma_2)) + H_(c 1) + H_(c 2), $$
has a stable intermediate coupling fixed point that evades a strong-coupling expansion using standard renormalised peturbation theory.  This motivates a mapping where one replaces the two spin currents on distinct channels with a spin and charge current on the same channel:
$$ H_"2CK" = J_1 bold(upright(S_f)) dot bold(upright(sigma)) + J_2 bold(upright(S_f)) dot bold(upright(tau)) + H_(c) $$
where $bold(upright(sigma))$ and $bold(upright(tau))$ are the spin and charge isospin on the first bath site. In particular, $bold(upright(tau)) = sum_(alpha,beta) tilde(c)^dagger_alpha bold(upright(sigma)) tilde(c)_beta$, where $tilde(c)$ is the Nambu spinor:
$$ tilde(c) = vec(c_arrow.t, c^dagger_arrow.b). $$
This gives $bold(upright(tau))^plus.minus equiv 1/2 (bold(upright(tau))^x plus.minus i bold(upright(tau))^y) = c^dagger_arrow.t c^dagger_arrow.b thin \/ thin c_arrow.b c_arrow.t$. 

# Motivation

The difference from the usual two-channel model is the following:
- for the uncompactified 2CK, the ground state manifold (if one ignores the conduction bath) at strong-coupling $J_1=J_2=infinity$ consists of two states with non-zero $S = S_d + s_0$, and this remnant magnetism leads to further scattering processes with the conduction bath that renders the strong-coupling fixed point unstable, while
- for the compactified counterpart, the analogous ground state manifold would consist of completely screened non-magnetic $S=0$ singlets between the impurity spin and the bath spin and charge respectively:  $$ Psi_s ~ bar.v arrow.t,arrow.b chevron.r - |arrow.b,arrow.t chevron.r,\ Psi_c ~ |arrow.t,0 chevron.r - |arrow.b,2 chevron.r $$
As a result, the compactified ground states do not allow further screening and stabilise the strong-coupling ground states and make the application of renormalized perturbation theory possible.

# Low-energy Effective Hamiltonian

At strong coupling, one can consider the effects of hopping from the zeroth site into the bath perturbatively. This will cause virtual fluctuations between the eigenstates of the $J_1-J_2$ part of the Hamiltonian. By integrating out these virtual fluctuations up to second order,  we obtain a low-energy Hamiltonian within the ground state manifold (for the impurity-bath zeroth site complex):
$$ H_"eff" = H_"chain" (n >= 1) + delta (f^dagger f - 1/2) + alpha (f^dagger - f) (c_(1 arrow.b) - c^dagger_(1 arrow.b )) + beta (f^dagger + f) (n_(1 arrow.t)  - 1/2) (c_(1 arrow.b) + c^dagger_(1 arrow.b ))$$
where $f$ is an emergent fermionic spinless degree of freedom arising from treating the two ground states as the occupied or unoccupied states:
$$ f = |s chevron.r chevron.l c|. $$


- [ ] Verify the expression for $H_"eff"$.
- [ ] Write down expressions for the parameters $alpha, beta, delta$.
- [ ] Substantiate why the mapping works (in terms of correspondence between correlation functions from perturbation theory)