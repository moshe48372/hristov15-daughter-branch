"""Family20d: HP reduced monodromy AT the double-precision seed points
(no Newton polish: HP Newton oscillated/overshot, clos 7.6e-8 -> 3.6e-5,
while seed itself is nearly exact at HP). eps=0.006 and 0.0075,
prec320/order50/theta0.04. Stable iff s+/s- real, |s|<2, margin >> det err.
"""
import json, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "family4"))
import mpmath as mp
from hp import reduced_monodromy, stability_indices
mp.mp.dps = 80
HERE = os.path.dirname(os.path.abspath(__file__))
recs_in = json.load(open(os.path.join(HERE, "h15_trust_family20.json")))
out = []
for eps_target in [0.006, 0.0075]:
    seed = [r for r in recs_in if r["eps"] == eps_target][0]
    mu = mp.mpf(repr(seed["mu"])); T = mp.mpf(repr(seed["T"]))
    y = [mp.mpf(repr(v)) for v in seed["y0"]]
    t0 = time.time()
    Mred, res, resid, _ = reduced_monodromy(y, mu, T=T, prec=320, order=50, theta="0.04")
    si = stability_indices(Mred)
    clos = mp.sqrt(sum((res["yT"][i]-y[i])**2 for i in range(12)))
    rec = dict(eps=eps_target, mu=mp.nstr(mu, 40), T=mp.nstr(T, 40),
               closure_at_seed=mp.nstr(clos, 10), dmin=res["dmin"],
               red_resid=mp.nstr(resid, 10), s_plus=mp.nstr(si["s_plus"], 30),
               s_minus=mp.nstr(si["s_minus"], 30), disc=mp.nstr(si["disc"], 20),
               det_minus_1=mp.nstr(si["det"]-1, 10),
               margin_plus=mp.nstr(2-abs(si["s_plus"]), 15) if isinstance(si["s_plus"], mp.mpf) else "complex",
               margin_minus=mp.nstr(2-abs(si["s_minus"]), 15) if isinstance(si["s_minus"], mp.mpf) else "complex",
               secs=round(time.time()-t0, 1))
    print(f"eps={eps_target} clos={rec['closure_at_seed']} s+={rec['s_plus']} "
          f"s-={rec['s_minus']} margins {rec['margin_plus']}/{rec['margin_minus']} "
          f"det-1={rec['det_minus_1']} red_resid={rec['red_resid']} {rec['secs']}s", flush=True)
    out.append(rec)
    json.dump(out, open(os.path.join(HERE, "h15_hp_seed_family20.json"), "w"), indent=1)
print("ALL DONE")
