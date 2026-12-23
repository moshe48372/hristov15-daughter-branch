# A short linearly stable symmetry-breaking daughter segment at the lower edge of the hristov-15 stability window

Moshe Barak, 23 December 2026. See `manuscript.md` for the full text.

Planar three-body problem, masses (1, 1, mu). A planar,
symmetry-breaking, linearly stable daughter segment branches from the
hristov-15 orbit at the lower edge (mu ~ 0.9922) of its stability
window. The segment is very short: stable at branch amplitude
eps = 0.006 (mu = 0.99223937945979, T = 46.50163530604448) and
eps = 0.0075 (mu = 0.9922005731875392, T = 46.503813549784894),
mu(eps) folds near eps ~ 0.006, and the daughter is unstable by
eps = 0.01. High-precision (320-bit MPFR Taylor) stability margins
2 - |s| are 2.2516e-4 / 1.4101e-3 at eps = 0.006 and 1.7286e-4 /
1.3276e-3 at eps = 0.0075, roughly 300x the numerical error
indicators; independent-settings reproduction (384-bit/order56/
theta0.035) matched margins to relative differences at most 3.4e-15.

AI disclosure (plain): produced in a multi-model AI campaign managed
and verified by Muse (Anthropic), with ChatGPT, Gemini and Claude used
for analysis, prediction and cross-review; all numerical claims
computed and re-checked locally.

Files: manuscript.md; h15_trust_family20.json (double-precision branch
points with initial conditions); h15_hp_seed_family20.json
(high-precision indices); h15_hp_reproduce_family22.json/.log
(independent-settings reproduction); branch_h15_trust.py,
h15_hp_seed.py, h15_hp_reproduce.py, hp.py (scripts; the MPFR Taylor
integrator taylor_mpfr is in the companion butterfly-daughter-branch
repository — note its forced mu-derivative column is buggy and unused).
