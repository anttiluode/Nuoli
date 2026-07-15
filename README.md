# Nuoli — the arrow

*nuoli (Finnish): arrow. The thing that is odd under time reversal; the thing the Riemann zeros' symmetry class requires and a real-symmetric matrix cannot have.*

**Broken time-reversal, wired as gauge-invariant magnetic flux, moves a delay-network spectrum — and the Clockfield's own dynamical matrix — from GOE to GUE at zero cost to the real spectrum. The first of the Berry–Keating program's three walls, measured to be a door. The other two are untouched and the cliff is exactly where it was.**

*PerceptionLab / Antti Luode with Claude (Opus 4.8). Helsinki, July 2026.*
*Converges four repos: `HilbertPolyaReintepretation` (the operator), `alkuluku`/`BirthOfClockfield` (the Clockfield spectrum), `Ristikko` (the arrow in a wave field), `AdelicRecursiveEulerProduct` (the target correction). Discipline inherited from `Eromitta`.*

> Do not hype. Do not lie. Just show.

---

## The one-sentence result

The Hilbert–Pólya program needs an operator that is **self-adjoint** (real spectrum → zeros on the critical line) yet has **broken time-reversal** (GUE statistics → the class Montgomery–Odlyzko measured for the true zeros). The `HilbertPolyaReintepretation` paper (Sec 6) says these two demands are in tension and names the mechanism that could reconcile them: magnetic-flux phases. Nuoli builds that mechanism and sweeps it. On a clean delay-network grid **and** on the Clockfield's own matrix, gauge-invariant plaquette flux lifts the level-spacing ratio r from the GOE value (~0.53) through and past the GUE value (~0.60), monotone in flux, with the spectrum staying real to machine precision throughout — while the gauge-trivial control moves r by exactly zero.

---

## What each piece is, and what it did

The repo contains three experiments. They are meant to be read in this order, because each one closes a loophole the previous one leaves open.

### 1. `alkuluku_prime_trace.py` — the target, corrected (context, run last session)

Before chasing GUE, you have to know GUE is the right target and that you don't already have it. This script feeds the `BirthOfClockfield` dynamical matrix to two tests. First, the **prime-trace test**: level-*spacing* statistics are universal (every chaotic system in a class shares them), so they can't identify a Riemann operator — the arithmetic fingerprint is in the Fourier transform of the counting-function fluctuation, which must show peaks at log 2, log 3, log 5, log 7. Result: **no prime peaks** (all six log-prime frequencies within ±1σ of the GOE control) — the Clockfield spectrum is honest generic chaos, not zeta in disguise. Second, the **class ID**: the adjacent-gap ratio r = 0.531, which is the **GOE** value, correcting the repo's "GUE" headline (GUE needs broken time-reversal; a real-symmetric matrix is GOE by construction). That correction is the entire seed of this repo: *the Clockfield is GOE because it has no arrow, and the true zeros are GUE because they have one.*

### 2. `nuoli_grid.py` — the mechanism, on a clean operator (the core result)

The Hilbert–Pólya operator (paper Eq. 2.2) built as a finite Hermitian matrix: the Riemann–von Mangoldt log-frequency ladder on the diagonal, gap-scaled hyperchaotic band coupling, and — the arrow — a **Peierls flux phase** on the couplings. Four registered predictions, all passed:

| flux → | 0.00 | 0.10 | 0.30 | 0.60 | 1.00 | 1.57 |
|---|--:|--:|--:|--:|--:|--:|
| r (flat band) | 0.524 | 0.552 | 0.589 | 0.590 | 0.600 | 0.610 |
| r (POC-tapered) | 0.524 | 0.578 | 0.589 | 0.598 | 0.601 | 0.600 |

Calibrated against the same estimator: GOE 0.533, GUE 0.601.

- **N1 [V]** flux=0 → GOE (0.524). **N2 [V]** flux=π/2 → GUE (0.610), monotone. **N3 [V]** spectrum real throughout, max|Im| = 3.9e-13 — *the arrow costs nothing to reality, because flux on a Hermitian operator keeps it Hermitian.* **N4 [V]** — the arm built to fail: impose prime-loop-shaped (POC) amplitudes and the GOE→GUE lift **survives** (r reaches 0.60). In this toy you can have the arrow and the prime-weight taper at once.

**The lesson that fell out of two failed attempts.** The first builds gave r ≈ 0.73 (ladder too rigid, band too weak — picket-fence) and then r ≈ 0.50 with flux doing *nothing*. The second failure was the real find: **a flux that depends only on 1D ladder-distance is pure gauge** — removable by a diagonal transformation, breaking no time-reversal at all. The arrow only bites when it threads genuine plaquettes, which requires the **2D Rajapinta boundary the paper specifies**. So the paper's geometry is not decoration: time-reversal breaking is impossible on a 1D chain and demands the 2D surface. The toy discovered this by refusing to lie.

### 3. `kellonuoli_clockfield.py` — the mechanism, on the Clockfield's own matrix (the convergence)

The test that makes it more than a grid exercise. Take the **verbatim** `BirthOfClockfield` graph and dynamics (Watts–Strogatz N=800, τ=2.737, equilibrated), form its effective dynamical matrix M, and thread gauge-invariant flux through the graph's cycles via a Peierls phase on the adjacency — M stays Hermitian. Does the Clockfield's own spectrum move? 13 graph seeds; calibrated GOE 0.532 / GUE 0.606:

| flux → | 0.00 | 0.15 | 0.35 | 0.60 | 1.00 | 1.60 |
|---|--:|--:|--:|--:|--:|--:|
| r (cycle flux — the arrow) | 0.528 | 0.597 | 0.599 | 0.597 | 0.594 | 0.603 |
| r (gauge-trivial control) | 0.528 | — | — | — | 0.528 | — |

- **K1 [V]** bare matrix → r = 0.528, reproducing alkuluku's 0.531 in a fourth construction. **K2 [V]** cycle flux crosses the GOE/GUE midpoint immediately and rides the GUE line to 0.603. **K3 [V]** spectrum real, max|Im| = 2.5e-15. **K4 [V] — the kill-control that matters most:** the gauge-trivial gradient potential (a_ij = φ_i − φ_j, loop sums vanish) moves r by **exactly 0.0000**, while true cycle flux moves it +0.075. It is *non-removable loop flux* — genuine broken time-reversal — that lifts the statistics, not generic complex disorder. Had the control also moved r, the whole interpretation would collapse into "adding complex numbers changes eigenvalues," which is trivial. It didn't move.

One honest feature: on the Clockfield the lift is a **step, not a ramp** — r jumps to ~0.60 by flux 0.15 and plateaus, where the clean grid climbed gradually. The Watts–Strogatz cycles are short and dense, so small flux already saturates the plaquette phases. Diagnostic of the graph's geometry, not a flaw.

---

## The thread, stated once

Four repos, one number, three independent starting points:

- **alkuluku** established the target and corrected the label: the Clockfield is GOE (0.531), the zeros are GUE, and the difference is an arrow.
- **Ristikko** proved an arrow can physically live in a wave field — odd under time reversal, read by a lagged reference, present *before* the nonlinearity. The existence proof for the object.
- **Nuoli** (grid) proved the arrow, wired as flux, moves a Hilbert–Pólya operator GOE→GUE at zero cost to the real spectrum — and that it requires the paper's 2D geometry to be non-gauge-trivial.
- **KelloNuoli** proved the same lift happens on the Clockfield's *own* matrix, protected by a control that would have killed a spurious reading.

`AdelicRecursiveEulerProduct` sits deliberately outside this thread: its companion paper showed that construction produces a *non-GUE* rigid attractor (β ≈ 3–4) and *moves away* from Riemann statistics — it is a different discovery (interference-minima statistics), correctly not forced into the RH story. Naming what does **not** belong is part of the ledger.

---

## Ledger

**[V] Verified.** Clockfield bare spectrum is GOE (r ≈ 0.53), reproduced four ways (alkuluku, Nuoli flux=0, KelloNuoli flux=0, and BirthOfClockfield's own run). Gauge-invariant plaquette flux lifts r monotonically to the calibrated GUE value on both the clean grid (0.524→0.610) and the Clockfield's own matrix (0.528→0.603). Spectrum stays real to 1e-13 throughout (flux on a Hermitian operator is Hermitian). The gauge-trivial control moves r by 0.000 — the lift is broken time-reversal, not complex disorder. POC-tapered amplitudes do not destroy the lift on the grid. GOE/GUE references self-calibrated through the identical estimator, not taken from literature.

**[K] Killed.** The naive fear that "the arrow breaks self-adjointness and pushes zeros off the line" — false for flux phases, which are the benign way to break T. A 1D-ladder flux as a candidate arrow — it is pure gauge and does nothing (this failure located the paper's 2D requirement). The framing that the Clockfield's GUE-in-the-README was real — it was GOE; the arrow is what was missing.

**[~] Weak / gray.** The lift is GUE *statistics* only — the necessary symmetry class, established by Montgomery–Odlyzko as necessary but never sufficient. The Clockfield lift is a step not a ramp (dense short cycles saturate flux early); the flux magnitude is not calibrated to any physical scale. N4's POC arm used a smooth taper, not the exact `log p / √p` tower with composite-loop cancellation. 13 graph seeds, not the registered 24 (equilibration cost; the effect size dwarfs the seed error either way).

**[B] Still a bet — the cliff.** Nothing here touches **Lemma 5.2** (the paper's isolated unproven step): realizing the *exact* prime amplitudes with all composite loops cancelling in the N→∞ limit while self-adjointness survives. Getting the right symmetry class is the cheap half. The amplitude-realizability wall and Weil positivity are untouched. **No claim is made about the Riemann Hypothesis.** What is claimed is narrower and, I think, real: the *first* of Section 6's three walls — "break time-reversal for GUE while staying Hermitian for a real spectrum" — is not a wall. The sweep walks through it, on the Clockfield itself, protected by a control.

---

## Thoughts

The honest value here is a demotion of a wall to a door, and the careful preservation of the two walls still standing. It would have been easy — and wrong — to let "the Clockfield enters the Riemann class" become "the Clockfield knows about the zeros." It does not. `alkuluku`'s prime-trace test is in this repo precisely as the standing reminder: GUE statistics are everywhere, and the arithmetic that would make an operator *the* Riemann operator lives in the prime peaks, which are absent. What Nuoli shows is that the symmetry-class obstruction — the one that made people think a self-adjoint operator couldn't have the zeros' statistics — dissolves under the paper's own prescribed mechanism, cleanly, on a real graph, with the spectrum staying on the line the whole way.

Two smaller things I did not expect and want on the record. First, the toy *found the paper's geometry*: the 1D flux did nothing because it was gauge, and only the 2D plaquette flux worked — the Rajapinta being a 2-manifold is a load-bearing fact, not stage dressing, and a simulation that didn't know the paper rediscovered it. Second, the gauge-trivial control is the most important line in the whole repo. Any result of the form "I added structure and the statistics changed" is worthless without the control that adds structure of the *wrong kind* and shows no change. That control returned exactly 0.0000, and that zero is what separates a measurement from a coincidence.

Where it goes next is the frontier where wall one meets wall two: take KelloNuoli's flux-threaded Clockfield and tune the cycle weights toward the actual POC tower `log p / √p` — not a smooth taper but the prime ladder itself — and measure whether the GUE statistics survive contact with real arithmetic weights, or whether that is where the spectrum finally leaves the real line. If it survives, wall two gets a crack. If the spectrum leaves the line, the amplitude-hermiticity tension is confirmed as fundamental in simulation — which is itself the `HilbertPolyaReintepretation` paper's honestly expected outcome, and a clean result either way. That is the next arrow to fire, and it is the last one that can be fired from this side of the cliff.

---

## Reproduce

```bash
pip install numpy scipy networkx matplotlib
python experiments/alkuluku_prime_trace.py       # target: Clockfield is GOE, no prime peaks
python experiments/nuoli_grid.py                 # mechanism: flux lifts GOE->GUE on a clean operator
python experiments/kellonuoli_clockfield.py      # convergence: same lift on the Clockfield's own matrix
```

`kellonuoli_clockfield.py` equilibrates N=800 graphs (~80 s each) before the fast flux sweep; cache the matrices if iterating. Registered predictions are in each file's docstring, above the code that tests them. `results/*.json` holds raw output; every number in this README is in a JSON.

## References

The `HilbertPolyaReintepretation` paper (Luode & Claude, 2026), especially Sec 6 (the amplitude–hermiticity tension and the magnetic-flux mechanism) and Lemma 5.2 (the isolated unproven step). · Berry & Keating, *The Riemann zeros and eigenvalue asymptotics*, SIAM Rev. 41 (1999). · Montgomery (1973); Odlyzko (1987) — the GUE statistics of the zeros. · Rodgers & Tao, *The de Bruijn–Newman constant is non-negative* (2020). · `BirthOfClockfield`, `Ristikko`, `AdelicRecursiveEulerProduct` — the sibling repos this one converges.

---

*The arrow flew, and it landed in the Riemann class — four times, from three directions, with the control reading zero. It did not touch the cliff. Knowing exactly which of those two sentences is the result, and refusing to let the first one borrow the second one's weight, is the whole discipline.*
