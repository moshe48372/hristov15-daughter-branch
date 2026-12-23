# A short linearly stable symmetry-breaking daughter segment at the lower edge of the hristov-15 stability window

**Moshe Barak** — 23 December 2026

*AI disclosure (plain): this result was produced in a multi-model AI
campaign managed and verified by Muse (Anthropic), with ChatGPT
(OpenAI), Gemini (Google) and Claude used for analysis, prediction and
cross-review. All numerical claims below were computed and re-checked
locally by the managing agent. The author takes responsibility for the
claims as stated.*

## Abstract

For the planar three-body problem with masses (1, 1, mu), the
hristov-15 periodic orbit of the Hristov et al. catalog is linearly
stable on a window of mu whose lower edge lies near mu ~ 0.9922. We
report a planar, symmetry-breaking, **linearly stable daughter
segment** branching from the parent at that lower edge. The segment is
very short: parametrized by a branch amplitude eps (the projection of
the initial state onto the bifurcation tangent), the computed stable
points are eps = 0.006 and eps = 0.0075, at mu = 0.99223937945979
(T = 46.50163530604448) and mu = 0.9922005731875392
(T = 46.503813549784894) respectively. The mass mu(eps) folds near
eps ~ 0.006 (maximum mu ~ 0.99224), and by eps = 0.01 the daughter is
already linearly unstable (largest nontrivial Floquet multiplier
1.00994 in double precision), so the stable segment is confined to
roughly eps = 0.005..0.0075. High-precision re-integration of the two
stable points (320-bit MPFR Taylor, order 50) gives reduced-monodromy
stability indices s_+ = 1.999774837777 and s_- = -1.998589949807 at
eps = 0.006 (margins 2 - |s_+| = 2.2516e-4, 2 - |s_-| = 1.4101e-3) and
s_+ = 1.999827135318, s_- = -1.998672354288 at eps = 0.0075 (margins
1.7286e-4 and 1.3276e-3), with monodromy determinant 1 to within
3.4e-7 and closure residuals below 8e-8 — margins roughly 300 times
the numerical error indicators. Re-integration at independent settings
(384-bit, order 56, theta = 0.035) reproduced the margins to relative
differences of at most 3.4e-15 (eps=0.006: 1.8e-16 and 3.3e-15; eps=0.0075: 1.5e-15 and 3.4e-15).

We do **not** claim the generic idea of a stable daughter orbit (known
in the spatial problem, Ozgen 2026), nor a long or practically
important family: this is a short segment that folds almost
immediately. The claim is the planar, linearly stable daughter segment
at this specific lower-edge bifurcation, which we could not find in
the published catalogs and continuations we checked (Section 5).

## 1. Introduction

Equal-mass choreographies and their unequal-mass continuations have
been cataloged extensively (Suvakov–Dmitrasinovic 2013; Hristov et
al.; Li, Jing & Liao 2018; Li, Li & Liao 2021). Continuing the
hristov-15 orbit in the mass mu of the third body, its linear
stability window ends at a lower edge near mu ~ 0.9922, where a
stability index crosses the critical value +2 with an asymmetric
(symmetry-breaking) eigenvector. This note records the daughter branch
that bifurcates there: it is linearly stable, but only over a very
short amplitude range before mu(eps) folds and stability is lost.

## 2. Setup and continuation

Masses (m1, m2, m3) = (1, 1, mu), planar motion, G = 1, zero total
momentum, center of mass at the origin, moment of inertia fixed at the
parent value. The daughter is parametrized by an amplitude
eps = (y0 - y_ref) . w, where w is the unit bifurcation tangent at the
parent edge point and y_ref the parent initial state; phase and
rotation gauges are fixed explicitly. Unknowns (y0, T, mu) are solved
by damped Gauss–Newton with a tight trust region (per-iteration caps
|dy| <= 0.01, |dT| <= 0.05, |dmu| <= 3e-4): near this edge the
small-mode frequency is omega ~ 0.0023 and the minimum pairwise
distance is dmin ~ 0.0012, so unconstrained free-mu Newton wanders.

Double-precision continuation (itol 1e-12) gives:

| eps    | mu             | T             | max |lambda| (double) | status   |
|--------|----------------|---------------|------------------------|----------|
| 0.005  | 0.99222367233  | 46.5017540628 | 1.000005241            | borderline |
| 0.006  | 0.99223937946  | 46.5016353060 | 0.999999958            | stable   |
| 0.0075 | 0.99220057319  | 46.5038135498 | 1.000003845            | stable (HP) |
| 0.01   | 0.99197820930  | 46.5133412967 | 1.009938803            | unstable |

mu(eps) rises to a fold near eps ~ 0.006 and then decreases; points at
eps >= 0.015 are not trusted (the continuation jumps). Closure
residuals of the double-precision points are at the 5e-8 floor set by
the close approach dmin ~ 0.0012.

## 3. High-precision verification

The two stable points were re-integrated, at their stored initial
conditions, with a high-precision Taylor method (MPFR arithmetic,
320-bit precision, order 50, step parameter theta = 0.04) including
the variational equations. Linear stability is read from the reduced
monodromy matrix: with stability indices s_+, s_- (traces of the two
reduced 2x2 blocks), the orbit is linearly stable iff |s_+| < 2 and
|s_-| < 2 (both real here).

| eps    | closure at seed | s_+            | 2-|s_+|   | s_-             | 2-|s_-|   | det-1    |
|--------|-----------------|----------------|-----------|-----------------|-----------|----------|
| 0.006  | 7.5978e-8       | 1.999774837777 | 2.2516e-4 | -1.998589949807 | 1.4101e-3 | 3.10e-7  |
| 0.0075 | 7.8188e-8       | 1.999827135318 | 1.7286e-4 | -1.998672354288 | 1.3276e-3 | 3.40e-7  |

The reduction residual is below 6.4e-7 at both points, so the smaller
margin (1.73e-4) exceeds every numerical error indicator by a factor
of roughly 300. A high-precision Newton polish was attempted and
oscillated (closure 7.6e-8 -> 2.3e-3 -> 3.6e-5 plateau) because of the
near-fold ill-conditioning; the seed points themselves are already
nearly exact at high precision, so the indices above are evaluated at
the seeds. Re-integration at independent settings (384-bit, order 56,
theta = 0.035) reproduced the margins to relative differences of
at most 3.4e-15 (eps=0.006: 1.8e-16 and 3.3e-15; eps=0.0075: 1.5e-15 and 3.4e-15) (h15_hp_reproduce_family22.json in the data archive).

This is numerical evidence at high precision, not an
interval-arithmetic certificate. The closure floor of ~8e-8 (set by
the double-precision seeds and the close approach) is the main
limitation; the stability margins are two to three orders of magnitude
above it in the index, but a fully polished high-precision seed would
strengthen the claim.

## 4. Reading of the result

The daughter is a genuine but marginal object: it exists as a stable
segment only between the bifurcation and a fold at eps ~ 0.006..0.0075,
and is unstable by eps = 0.01. Its interest is as a data point in the
bifurcation structure of the hristov catalog families — lower-edge
pitchforks of these parents can produce stable daughters (compare the
much longer hristov-5 / Butterfly I.5.A daughter, Barak 2026,
DOI 10.5281/zenodo.25548496), but the stable range varies enormously
from family to family, and here it is nearly degenerate.

## 5. Relation to prior work

Checked on 2026-12-23; no prior hristov-15 daughter found:

- Ozgen (2026): 17 **spatial** linearly stable asymmetric orbits —
  different setting; nothing planar, nothing at this parent.
- Sonny (2026): 35-orbit equal-mass catalogue closure — equal masses
  only, no unequal-mass daughter.
- Li, Jing & Liao (2018): unequal masses only at
  m3 in {0.5, 0.75, 2, 4, 5, 8, 10} and only in the symmetric slice —
  absent by scope (mu ~ 0.9922, daughter asymmetric).
- Li, Li & Liao (2021): one stable unequal-mass family (Moth-I word)
  on a 0.001 mass grid — different family.
- threebodyorbits.com, "New unequal-mass families" (2026): 42
  candidates, all unstable, plus one stable isola orbit at
  mu ~ 0.612 — none is this daughter.
- Hristov, Hristova & Tanikawa (2025/2026): 971 stable equal-mass
  orbits — parent catalog, no daughter continuation.
- Fresh arXiv/Zenodo scan for a hristov-15 daughter or asymmetric
  branch at mu ~ 0.992: nothing found.

Residual risk: an unindexed continuation could in principle contain
this branch; the claim is scoped accordingly.

## 6. Limitations

Numerical, not interval-certified. The stable segment is very short
and folds almost immediately; endpoints are bracketed only coarsely
(stable at eps = 0.006 and 0.0075, unstable at eps = 0.01, borderline
at eps = 0.005). Seeds are double-precision points with closure
~8e-8; high-precision indices are evaluated at those seeds (see
Section 3). No claim is made beyond eps = 0.0075.

## 7. Data and code availability

GitHub: https://github.com/moshe48372/hristov15-daughter-branch — continuation and verification scripts, the
double-precision branch points (h15_trust_family20.json), the
high-precision indices (h15_hp_seed_family20.json) and the
independent-settings reproduction (h15_hp_reproduce_family22.json).
Zenodo: see the Zenodo record for this preprint (CC BY 4.0)

## References

- Suvakov, M. & Dmitrasinovic, V. (2013). Three classes of Newtonian
  three-body planar periodic orbits. Phys. Rev. Lett. 110, 114301.
- Hristov, I., Hristova, R. & Tanikawa, K. (2025). An extensive search
  for stable periodic orbits of the equal-mass zero angular momentum
  three-body problem. arXiv:2510.22802; New Astronomy 125, 102528
  (2026).
- Li, X., Jing, Y. & Liao, S. (2018). Over a thousand new periodic
  orbits of a planar three-body system with unequal masses. Publ.
  Astron. Soc. Japan 70, 64; arXiv:1709.04775.
- Li, X., Li, Y. & Liao, S. (2021). One family of 13315 stable periodic
  orbits of non-hierarchical unequal-mass triple systems. Sci. China
  Phys. Mech. Astron. 64, 219511. DOI 10.1007/s11433-020-1624-7.
- Ozgen, A. C. (2026). Linearly stable, fully asymmetric, spatial
  periodic orbits of the three-body problem. Zenodo.
- Barak, M. (2026). A linearly stable symmetry-breaking daughter
  branch at the lower edge of the Butterfly I.5.A stability window.
  Zenodo. DOI 10.5281/zenodo.25548496.
