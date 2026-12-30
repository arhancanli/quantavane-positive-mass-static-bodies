# Positive mass of static bodies in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 2.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In general relativity the total mass of an isolated body is positive if its matter obeys the dominant energy condition. This is the positive mass theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey this condition. Near a body the vacuum is polarised, and its stress tensor violates the condition even in the state of lowest energy. The paper asks what remains of the theorem for bodies at rest, if the vacuum is included.

For structure far above the Planck length the vacuum part is small, but not in comparison with the matter at the same point: outside a body there is no matter that could make up for it. What has to be shown is that its total is at most a small fraction of the mass of the matter, also for strong gravity, and that without matter only flat space is left.

## What is assumed
- The body is **static**, there is **no horizon**, and space is asymptotically flat. The metric is comparable to the flat metric, with a constant Λ, in one global coordinate system.
- **One global harmonic chart.** The space metric is written as u⁴k with a metric k of vanishing scalar curvature, and the coordinates are harmonic functions for k. This is a property of the space, not a choice of coordinates. All conformally flat spaces that are comparable to flat space have it, among them all round ones, and so do some small deformations of them. Spaces in which the harmonic coordinates fold over or are strongly distorted are excluded, and so are handles, horizons and infinitely deep wells.
- The metric has a **smallest length L**: nine derivatives bounded on the scale L, and no ripples of much shorter wavelength.
- The matter consists of n free, minimally coupled scalar fields in stationary Hadamard states and of any classical matter that obeys the dominant energy condition.
- The **existence** of the solution is assumed in results 1 to 3.

## The results
ℓ_P is the Planck length, and ε = n ℓ_P² (1 + log) / L², where the logarithm and the two free renormalisation constants are written out in the paper.

1. **Bodies of any strength.** In the class above |M − M(k) − M₀| ≤ C(Λ) ε M₀. Here M(k) ≥ 0 is the classical mass of the space k, and M₀ ≥ 0 is the classical expression for the mass made from the matter and the quanta alone (written m with a star in the paper). So M is positive, and zero only for flat space, as soon as L² is larger than a constant times n ℓ_P² (1 + log). If space is conformally flat, which includes every spherically symmetric body, M(k) = 0. This case was the main result of version 1.0.
2. **Weak fields, any shape.** The same kind of statement for weak fields in space-time harmonic coordinates.
3. **No matter, no quanta.** In these classes flat space is the only solution without classical matter and with all fields in their ground states.
4. **Examples, with the metric chosen and the matter read off.** For known families of metrics, large compared with the Planck length, the classical matter that the exact equation requires is computed from the metric, and it obeys the dominant energy condition. The matter is close to a known fluid star (2Gm/r at most about 0.65) or to extremally charged dust. Only for the charged bodies 2Gm/r comes as close to 1 as one likes. The dust can form any number of lumps in any arrangement, so these bodies can be far from round; their space is still conformally flat. In a further family the space is not conformally flat; it is a small deformation of the space of the lumps, and how small is not computed. There is no example far from conformally flat. The matter fills all of space and is not derived from an equation of state.

Two further statements in the paper use coordinates that are harmonic for the space metric itself or for the space-time.

The statements are perturbative in ħ: the vacuum is a small correction of relative size ε. They are not perturbative in the strength of gravity (results 1 and 3). The constant C(Λ) does not depend on the size of the body. It is **not computed**, and it grows without control for very deep gravitational wells.

## How the proof works
For minimal coupling the quanta contribute like classical matter. The energy of the ground state has no term linear in the gravitational field, and the paper bounds it by L⁻² times a quadratic expression in the field. It remains to show that matter pays for this quadratic expression. One could fear curvature of space that no matter pays for, as in a gravitational wave. A static field without horizon has none: the static Einstein equation expresses the curvature of space by the gradients of the gravitational potential and the stresses of the matter. Integrated in harmonic coordinates, this bounds the whole gradient energy of the field by the mass of the matter.

## What was known
- **Classical theorems:** Schoen and Yau, Witten. **Roger Penrose**, **Rafael Sorkin** and **Eric Woolgar** ([gr-qc/9301015](https://arxiv.org/abs/gr-qc/9301015)) gave a proof by focusing of light rays and mentioned semiclassical gravity as a possible extension.
- **Mass and harmonic functions:** the splitting u⁴k is due to Schoen and Yau. **Robert Bartnik** (1986) used harmonic coordinates for the mass. **Hubert Bray**, **Demetre Kazaras**, **Marcus Khuri** and **Daniel Stern** ([1911.06754](https://arxiv.org/abs/1911.06754)) gave a mass formula with harmonic functions.
- **Static solutions without matter:** **André Lichnerowicz** (1955) in general relativity; **Tetsuya Shiromizu** and **Seiju Ohashi** ([1302.3066](https://arxiv.org/abs/1302.3066)) for a theory with quadratic curvature terms.
- **Averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)) prove a positive energy theorem for general initial data under an averaged condition. For quantum fields they use a quantum energy inequality that they state as a conjecture. **Éanna Flanagan** and **Robert Wald** ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)) studied averaged energy with back reaction for weak fields.
- **In words:** **A. Mirzabekian** and **G. Vilkovisky** ([gr-qc/9803006](https://arxiv.org/abs/gr-qc/9803006)) state that the mass stays positive in a setting in which the vacuum stress vanishes in the remote past. A static body is not of this kind.
- **Static quantum inequalities:** **Christopher Fewster** and **Edward Teo**. They contain the comparison with the ground state for the energy density.
- **Semiclassical stars:** for example **Julio Arrechea**, **Carlos Barceló**, **Raúl Carballo-Rubio** and **Luis Garay** ([2110.15680](https://arxiv.org/abs/2110.15680)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- Nothing about spaces without the harmonic chart described above.
- Nothing about black holes or horizons, rotating or moving bodies, or general initial data.
- Nothing about stability. Static solutions can be unstable, and the linearised semiclassical equations around flat space have unstable solutions.
- Nothing about structure near the Planck length, handles or thin circles in space.
- Nothing about Dirac, Maxwell or non-minimally coupled quantum fields.
- No solution for a given kind of matter, or for a body with a surface and no classical matter outside.
- No value for the constant.

## Programs
The proofs are by hand. The programs test formulas, not estimates. Each contains controls, formulas with one wrong sign, factor or index, which it has to reject.

- `programs/checks.py` (standard library, exact fractions): the field equations, two families of explicit metrics with the full Einstein tensor, one operator identity, the coefficient that shows that the vacuum has no charge at first order, and the numbers for weak fields. The largest values of 2Gm/r are computed in floating point.
- `programs/identities.py` (standard library, exact fractions): the curvature identities of Section 7 at a point, for random metrics without any symmetry.
- `programs/shapes.py` (numpy): the two integrated curvature identities on spaces that are not round, one of them scalar-flat and not conformally flat.
- `programs/round_bodies.py` (numpy, scipy): the integrated identities on six round classical bodies.

Python 3.9 or newer. All together take about a minute.

    cd programs
    ./run_and_check.sh python3 checks.py
    ./run_and_check.sh python3 identities.py
    ./run_and_check.sh python3 shapes.py
    ./run_and_check.sh python3 round_bodies.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
