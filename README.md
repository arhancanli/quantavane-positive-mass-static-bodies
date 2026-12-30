# Positive mass of static bodies in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In general relativity the total mass of an isolated body is positive if its matter obeys the dominant energy condition. This is the positive mass theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey this condition. Near a body the vacuum is polarised, and its stress tensor violates the condition even in the state of lowest energy. The paper asks what remains of the theorem for bodies at rest, if the vacuum is included.

For structure far above the Planck length the vacuum part is small, but not in comparison with the matter at the same point: outside a body there is no matter that could make up for it. What has to be shown is that its total is at most a small fraction of the mass of the matter, also for strong gravity, and that without matter only flat space is left.

## What is assumed
- The body is **static**, there is **no horizon**, and space is asymptotically flat. The metric is comparable to the flat metric, with a constant Λ, in one global coordinate system.
- The metric has a **smallest length L**: nine derivatives bounded on the scale L, and no ripples of much shorter wavelength.
- The matter consists of n free, minimally coupled scalar fields in stationary Hadamard states and of any classical matter that obeys the dominant energy condition.
- The **existence** of the solution is assumed in results 1 to 3.

## The results
ℓ_P is the Planck length, and ε = n ℓ_P² (1 + log) / L², where the logarithm and the two free renormalisation constants are written out in the paper.

1. **Bodies of any strength.** If space is conformally flat, which includes every spherically symmetric body, then |M − M₀| ≤ C(Λ) ε M₀, where M₀ ≥ 0 is the classical expression for the mass made from the matter and the quanta alone (written m with a star in the paper). So M is positive, and zero only for flat space, as soon as L² is larger than a constant times n ℓ_P² (1 + log).
2. **Weak fields, any shape.** The same without conformal flatness, for weak fields in harmonic coordinates.
3. **No matter, no quanta.** In these classes flat space is the only solution with all fields in their ground states.
4. **Examples, with the metric chosen and the matter read off.** For two known families of metrics, large compared with the Planck length, the classical matter that the exact equation requires is computed from the metric, and it obeys the dominant energy condition. The matter is close to a known fluid star (2Gm/r at most about 0.65) or to extremally charged dust. Only for the charged bodies 2Gm/r comes as close to 1 as one likes. The matter fills all of space and is not derived from an equation of state.

The statements are perturbative in ħ: the vacuum is a small correction of relative size ε. They are not perturbative in the strength of gravity (results 1 and 3 for conformally flat space). The constant C(Λ) does not depend on the size of the body. It is **not computed**, and it grows without control for very deep gravitational wells.

## How the proof works
For minimal coupling the quanta contribute like classical matter. The energy of the ground state has no term linear in the gravitational field, and the paper bounds it by L⁻² times a quadratic expression in the field. The field equations bound this quadratic expression by the mass of the matter.

## What was known
- **Classical theorems:** Schoen and Yau, Witten. **Roger Penrose**, **Rafael Sorkin** and **Eric Woolgar** ([gr-qc/9301015](https://arxiv.org/abs/gr-qc/9301015)) gave a proof by focusing of light rays and mentioned semiclassical gravity as a possible extension.
- **Averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)) prove a positive energy theorem for general initial data under an averaged condition. For quantum fields they use a quantum energy inequality that they state as a conjecture. **Éanna Flanagan** and **Robert Wald** ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)) studied averaged energy with back reaction for weak fields.
- **In words:** **A. Mirzabekian** and **G. Vilkovisky** ([gr-qc/9803006](https://arxiv.org/abs/gr-qc/9803006)) state that the mass stays positive in a setting in which the vacuum stress vanishes in the remote past. A static body is not of this kind.
- **Static quantum inequalities:** **Christopher Fewster** and **Edward Teo**. They contain the comparison with the ground state for the energy density.
- **Semiclassical stars:** for example **Julio Arrechea**, **Carlos Barceló**, **Raúl Carballo-Rubio** and **Luis Garay** ([2110.15680](https://arxiv.org/abs/2110.15680)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- Nothing about black holes or horizons, rotating or moving bodies, or general initial data.
- Nothing about stability. Static solutions can be unstable, and the linearised semiclassical equations around flat space have unstable solutions.
- Nothing about structure near the Planck length, handles or thin circles in space.
- Nothing about Dirac, Maxwell or non-minimally coupled quantum fields.
- No solution for a given kind of matter, or for a body with a surface and no classical matter outside.
- No value for the constant.

## Program
The proofs are by hand. `programs/checks.py` (Python 3.9 or newer, standard library only, a few seconds) checks formulas with exact fractions: the field equations used in the proof, the two families of explicit metrics with the full Einstein tensor, one operator identity, the coefficient that shows that the vacuum has no charge at first order, and the numbers for weak fields. The largest values of 2Gm/r are computed in floating point. It contains controls, formulas with one wrong sign or factor, which it has to reject. The estimates are not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
