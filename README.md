# Every state that is regular at the horizon of a fixed Kerr black hole radiates at least at Unruh's rate if little falls in

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
The usual calculation of the radiation of a black hole concerns one state of the quantum field, Unruh's state. How much of it remains true for every state? Two earlier preprints, [quantavane-black-holes-lose-mass](https://github.com/arhancanli/quantavane-black-holes-lose-mass) (a scalar field) and [quantavane-black-holes-lose-mass-by-light](https://github.com/arhancanli/quantavane-black-holes-lose-mass-by-light), give an answer for holes that are almost at rest and spherically symmetric, with the action of the field on the metric. This one treats rotating holes, but **the metric is held fixed**.

## Result
**Setting.** The metric of a Kerr hole with |a| < M, fixed; a free massless scalar field; any state of Hadamard type on the exterior and across the future horizon. The state need not be Gaussian, stationary or symmetric.

**Theorem 1.** Let L_E/M² be the energy per time that Unruh's state sends out, and 0 < d < 1. There is a sphere r = ρM, with ρ depending on a/M and d, such that after a delay D = C·M(1 + ln E), and until a time D before the end of the period that is considered, the Killing energy that leaves through this sphere during a time τ ≥ D is on average at least

    (1 − d) · (L_E/M²) · τ  −  (C′/d) · (integral of the incoming part of the flux at the sphere, from D before to D after).

E is the largest size of the mean values of the stress tensor and of the square of the field near the hole, in units of M. C depends on a/M and d, C′ on a/M only. The average and the integral are taken with smooth weights between 0 and 1.

**Corollary.** For a state that does not depend on time the averages and the delay drop out. If the incoming part of the flux tends to zero at large distance, along a sequence of spheres, the outflow is at least L_E/M².

**Theorem 3.** For finitely many modes there are bounds on both sides, and so the energy, the angular momentum and the heat that these modes carry are those of Unruh's state, up to what comes in and a small error.

With M = 1, L_E = 7.44·10⁻⁵, 7.00·10⁻⁵, 1.04·10⁻⁴, 2.29·10⁻⁴ for a = 0.01, 0.5, 0.9, 0.99 (numerical values, in agreement with B. E. Taylor, C. M. Chambers and W. A. Hiscock, 1998).

## What is quoted
- Y. Shlapentokh-Rothman (arXiv:1302.6902), Theorem 1.6: no modes with real frequency that are regular at the horizon and outgoing at infinity.
- M. Dafermos, I. Rodnianski, Y. Shlapentokh-Rothman (arXiv:1412.8379), Theorem 11: the reflection coefficients are bounded. This is used only to make C′ independent of d.
- D. Häfner, C. Klein (arXiv:2602.09796): Unruh's state exists on Kerr metrics and is of Hadamard type. This gives an example; the proof does not use it.

For the part of L_E outside the superradiant range the first two theorems are not used.

## What is not shown
- **Nothing about the mass or the spin of a hole.** The metric does not react to the field here.
- Bounds for the angular momentum and for the heat of all modes together are open. There is no upper bound for the total energy.
- The constants are not computed, and they are not uniform for |a| → M or for large spheres. For time dependent states the statement concerns a sphere of finite radius. Waves that are scattered back from outside count as incoming.
- Light, neutrinos and gravitons are not treated. A collapse is not treated.

## How it works
At late times an outgoing wave comes from an exponentially small neighbourhood of the horizon. There all Hadamard states look alike, in coordinates that rotate with the horizon, and this gives the thermal occupation. It is positive also in the superradiant range. Incoming quanta can interfere with the outgoing ones, but positivity limits what they can do. Every quantum that reaches infinity carries positive energy, so the modes that are not controlled can only help. For angular momentum and heat this last step fails.

## Relation to earlier work
K. Fredenhagen and R. Haag (1990) derived the radiation from the form of the state at short distances. A. Bachelot (1999), A. Drouot (arXiv:1510.02398) and, for fermions and the collapse of rotating charged stars, D. Häfner (arXiv:math/0612501) proved Hawking's effect for one state that is followed through a collapse. V. Moretti and N. Pinamonti (arXiv:1011.2994) show for a large class of states that correlations at a Killing horizon are thermal, also for rotating holes. S. E. Gralla, M. Mizuno and S. Salamat (arXiv:2612.17146) derive the approach to Unruh's state on the Schwarzschild metric and conclude that, within their assumptions, it is the only stationary state that is regular at the future horizon and has no incoming radiation. L. Fu and coauthors (arXiv:2512.06790) show for a massive field that the superradiant bound states fill up for every initial state. The energy inequality goes back to C. J. Fewster and C. J. Smith (arXiv:gr-qc/0702056). The search for earlier work was limited; Section 9 of the paper says what was looked at. We make no claim of priority.

## Program
The proofs are by hand and do not use a computer. `programs/checks.py` (Python 3.12, numpy, scipy, sympy; about one minute) computes the numbers of Section 8 in floating-point arithmetic without error bounds: energy and angular momentum per time in Unruh's state with the convergence in l, the reflection coefficients in two ways, their limit from finite spheres, and symbolically the coordinates at the horizon. Four controls with a wrong thermal factor, a wrong angular eigenvalue, a wrong temperature and a wrong angular velocity must fail.

    cd programs
    pip install numpy==2.5.4 scipy==1.18.1 sympy==1.14.0
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
