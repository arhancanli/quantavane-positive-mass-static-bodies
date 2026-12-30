# Positive mass of bodies at rest and of rotating bodies in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 3.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Versions 1.0 and 2.0 had the title "Positive mass of static bodies in semiclassical gravity".

## The question
In general relativity the total mass of an isolated body is positive if its matter obeys the dominant energy condition. This is the positive mass theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey this condition. Near a body the vacuum is polarised, and its stress tensor violates the condition even in the state of lowest energy. The paper asks what remains of the theorem for bodies at rest and for steadily rotating bodies, if the vacuum is included.

For structure far above the Planck length the vacuum part is small, but not in comparison with the matter at the same point: outside a body there is no matter that could make up for it. What has to be shown is that its total is at most a small fraction of the mass of the matter, also for strong gravity, and that without matter only flat space is left.

## What is assumed
- The body is **stationary**: its geometry does not change in time. It may be at rest or rotate steadily. There is **no horizon** and **no ergoregion**: the direction of time in which nothing changes is timelike everywhere, with a margin. Space is asymptotically flat. The metric is comparable to the flat metric, with a constant Λ, in one global coordinate system.
- Space is a **maximal slice**. Such slices exist here by a theorem of Bartnik, Chruściel and Ó Murchadha. For a static body they are the usual static slices.
- **One global harmonic chart.** The space metric is written as u⁴k with a metric k of vanishing scalar curvature, and the coordinates are harmonic functions for k. This is a property of the space, not a choice of coordinates. All conformally flat spaces that are comparable to flat space have it, among them all round ones, and so do some small deformations of them. Spaces in which the harmonic coordinates fold over or are strongly distorted are excluded, and so are handles, horizons and infinitely deep wells.
- The metric has a **smallest length L**: nine derivatives bounded on the scale L, and no ripples of much shorter wavelength.
- The matter consists of n free, minimally coupled scalar fields in stationary Hadamard states and of any classical matter that obeys the dominant energy condition.
- The **existence** of the solution is assumed in results 1 to 3.
- The constant C(Λ) is **not computed**.

## The results
ℓ_P is the Planck length, and ε = n ℓ_P² (1 + log) / L², where the logarithm and the two free renormalisation constants are written out in the paper.

1. **Bodies of any strength, at rest or rotating.** In the class above, and if C(Λ) ε ≤ 1/2, one has |M − M(k) − M_K − M₀| ≤ C(Λ) ε M₀. Here M(k) ≥ 0 is the classical mass of the space k. M_K ≥ 0 is the integral of the square of the extrinsic curvature of the slices, divided by 16πG; it describes how a rotating body drags space along, and it is zero for static bodies. M₀ ≥ 0 is the classical expression for the mass made from the matter and the quanta alone (written m with a star in the paper). So M is positive, and zero only for flat space, as soon as L² is larger than a constant times n ℓ_P² (1 + log). For static bodies this is the main result of version 2.0. If space is conformally flat, which includes every static, spherically symmetric body, M(k) = 0.
2. **Weak static fields, any shape.** The same kind of statement for weak static fields in space-time harmonic coordinates.
3. **No matter, no quanta.** In these classes, and under the same condition on L, flat space is the only solution without classical matter and with all fields in their ground states.
4. **Examples, with the metric chosen and the matter read off.** For known families of metrics, large compared with the Planck length, the classical matter that the exact equation requires is computed from the metric, and it obeys the dominant energy condition. The matter is close to a known fluid star (2Gm/r at most about 0.65) or to extremally charged dust. Only for the charged bodies 2Gm/r comes as close to 1 as one likes. The dust can form any number of lumps in any arrangement, so these bodies can be far from round; their space is still conformally flat. In a further family the space is not conformally flat; it is a small deformation of the space of the lumps, and how small is not computed. In another family the lumps carry a shift like that of a slowly rotating body: these have angular momentum, how slow the rotation has to be is not computed, and space is again conformally flat. There is no example far from conformally flat or with fast rotation. The matter fills all of space and is not derived from an equation of state.

Two further statements in the paper, for static bodies, use coordinates that are harmonic for the space metric itself or for the space-time.

The statements are perturbative in ħ: the vacuum is a small correction of relative size ε. They are not perturbative in the strength of gravity (results 1 and 3). The constant C(Λ) does not depend on the size of the body. It is **not computed**, and it grows without control for very deep gravitational wells and for bodies that come close to having an ergoregion.

## How the proof works
For minimal coupling the quanta contribute like classical matter, also around a rotating body, as long as there is no ergoregion. The energy of the ground state has no term linear in the gravitational field, and the paper bounds it by L⁻² times a quadratic expression in the field. For a rotating body this uses heat operators of a complex metric, and they stay under control exactly as long as there is no ergoregion. It remains to show that matter pays for the quadratic expression. The curvature of the space k pays for itself: in harmonic coordinates its mass is the integral of a square. The rotation is paid by moving matter, through the momentum constraint. The rest follows from the equations for the gravitational potential. Together this bounds the whole gradient energy of the field by the mass of the matter.

## What was known
- **Classical theorems:** Schoen and Yau, Witten. **Roger Penrose**, **Rafael Sorkin** and **Eric Woolgar** ([gr-qc/9301015](https://arxiv.org/abs/gr-qc/9301015)) gave a proof by focusing of light rays and mentioned semiclassical gravity as a possible extension.
- **Mass and harmonic functions:** the splitting u⁴k is due to Schoen and Yau. **Robert Bartnik** (1986) used harmonic coordinates for the mass. **Hubert Bray**, **Demetre Kazaras**, **Marcus Khuri** and **Daniel Stern** ([1911.06754](https://arxiv.org/abs/1911.06754)) gave the mass formula with harmonic functions that the present proof uses for k.
- **Maximal slices:** **Robert Bartnik**, **Piotr Chruściel** and **Niall Ó Murchadha** (1990); **Chruściel** and **Robert Wald** ([gr-qc/9304009](https://arxiv.org/abs/gr-qc/9304009)).
- **Ground states on stationary spacetimes:** **Bernard Kay** (1978), **Ko Sanders** ([1209.6068](https://arxiv.org/abs/1209.6068)). **Christian Gérard** ([1806.07645](https://arxiv.org/abs/1806.07645)) used Wick rotation for stationary metrics.
- **Instability with an ergoregion and no horizon:** **John Friedman** (1978), **Georgios Moschidis** ([1608.02035](https://arxiv.org/abs/1608.02035)).
- **Stationary solutions without matter:** **André Lichnerowicz** (1955) and **Michael Anderson** ([gr-qc/0001091](https://arxiv.org/abs/gr-qc/0001091)) in general relativity; **Tetsuya Shiromizu**, **Seiju Ohashi** and **Ryotaku Suzuki** ([1207.7250](https://arxiv.org/abs/1207.7250)) for form fields and complex scalar fields; **Tetsuya Shiromizu** and **Seiju Ohashi** ([1302.3066](https://arxiv.org/abs/1302.3066)) for a theory with quadratic curvature terms.
- **Averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)) prove a positive energy theorem for general initial data under an averaged condition. For quantum fields they use a quantum energy inequality that they state as a conjecture. **Éanna Flanagan** and **Robert Wald** ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)) studied averaged energy with back reaction for weak fields.
- **In words:** **A. Mirzabekian** and **G. Vilkovisky** ([gr-qc/9803006](https://arxiv.org/abs/gr-qc/9803006)) state that the mass stays positive in a setting in which the vacuum stress vanishes in the remote past. A stationary body is not of this kind.
- **Static quantum inequalities:** **Christopher Fewster** and **Edward Teo**. They contain the comparison with the ground state for the energy density.
- **One instant of time:** **Lawrence Ford**, **Adam Helfer** and **Thomas Roman** ([gr-qc/0208045](https://arxiv.org/abs/gr-qc/0208045)) showed that the energy of a quantum field in a region at one instant has no lower bound. The paper contains a small variant.
- **Semiclassical stars:** for example **Julio Arrechea**, **Carlos Barceló**, **Raúl Carballo-Rubio** and **Luis Garay** ([2110.15680](https://arxiv.org/abs/2110.15680)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- Nothing about spaces without the harmonic chart described above.
- Nothing about black holes, horizons or ergoregions.
- Nothing about systems that change in time. The paper proves one statement on fixed flat space that shows why the method stops there: at one instant the energy of a quantum field, added up with a weight that is not constant, has no lower bound for arbitrary states. It constructs no data with negative mass, and it claims nothing about averages over time.
- Nothing about stability. Stationary solutions can be unstable, and the linearised semiclassical equations around flat space have unstable solutions.
- Nothing about structure near the Planck length, handles or thin circles in space.
- Nothing about Dirac, Maxwell or non-minimally coupled quantum fields.
- No solution for a given kind of matter, or for a body with a surface and no classical matter outside.
- No value for the constant.

## Programs
The proofs are by hand. The programs test formulas, not estimates. Each contains controls, formulas with one wrong sign, factor or index, which it has to reject.

- `programs/rotating.py` (standard library, exact fractions): the field equations with rotation, the operator identities with a shift, the boundary terms of the mass formula, and the rotating examples. The energy condition at sample points is tested in floating point.
- `programs/level_sets.py` (numpy): the mass formula for the space k on strong spaces that are neither round nor conformally flat.
- `programs/checks.py` (standard library, exact fractions): the field equations, two families of explicit metrics with the full Einstein tensor, one operator identity, the coefficient that shows that the vacuum has no charge at first order, and the numbers for weak fields. The largest values of 2Gm/r are computed in floating point.
- `programs/identities.py` (standard library, exact fractions): the curvature identities of Section 7 at a point, for random metrics without any symmetry.
- `programs/shapes.py` (numpy): two integrated curvature identities on spaces that are not round, one of them scalar-flat and not conformally flat. One identity was used in version 2.0 and is no longer needed.
- `programs/round_bodies.py` (numpy, scipy): the integrated identities on six round classical bodies.

Python 3.9 or newer. All together take a few minutes.

    cd programs
    ./run_and_check.sh python3 rotating.py
    ./run_and_check.sh python3 level_sets.py
    ./run_and_check.sh python3 checks.py
    ./run_and_check.sh python3 identities.py
    ./run_and_check.sh python3 shapes.py
    ./run_and_check.sh python3 round_bodies.py

## Versions
1.0: static bodies in conformally flat space. 2.0: static bodies with a harmonic chart. 3.0: rotating bodies included, shorter proof. No statement of an earlier version is withdrawn. The numbers of the theorems of version 2.0 are unchanged.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
