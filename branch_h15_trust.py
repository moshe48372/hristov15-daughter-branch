"""Family20c: h15_lower continuation with tight trust region.

Free-mu Newton wanders (mu 0.9924 -> 0.986 in one step; flat direction,
omega_small~0.0023, dmin~0.0013). Cap per-iteration steps:
|dy|<=0.01, |dT|<=0.05, |dmu|<=3e-4, damping from 1e-7.
Steps eps .006/.0075/.01/.015/.02/.03/.04, secant predictor, itol 1e-12,
floor accepted if closure<1e-6. Seed: family20 eps=0.005 repolish.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); NP = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(NP, "agy1-carbon"))
import branch_h5 as bh, tb2_local as tb

ITOL = 1e-12
A = json.load(open(os.path.join(NP, "family3", "atlas_results.json")))
seed = json.load(open(os.path.join(HERE, "h15_cont_family20.json")))[0]
s = A["hristov-15"]["directions"]["down"]["stable_side"]; mu0 = s["mu"]
u, diag, ok = tb.slice_newton(np.array(s["u"]), mu0, tol=1e-11, itol=ITOL)
prob = bh.BranchProblem(diag["y0"], diag["T"], mu0, itol=ITOL)
w, dT, sv = prob.extract_null_tangent()
print(f"== h15_lower mu_ref={mu0:.11f} T={diag['T']:.8f}", flush=True)

def solve_tr(y, T, mu, eps, maxit=30):
    y = np.array(y, float); T = float(T); mu = float(mu)
    F, J, Phi, yT, dmin, st = prob.equations(y, T, mu, eps)
    lam = 1e-7
    for it in range(maxit):
        WF = prob.W @ F; nF = float(np.linalg.norm(WF))
        clos = float(np.linalg.norm(F[:12]))
        print(f"  eps={eps:g} it{it:02d} clos={clos:.3e} mu={mu:.11f} T={T:.9f} "
              f"dmin={dmin:.5f} lam={lam:.0e}", flush=True)
        if clos < 3e-10 and nF < 5e-10:
            return y, T, mu, Phi, dmin, clos, nF, True
        WJ = prob.W @ J
        col = np.maximum(np.linalg.norm(WJ, axis=0), 1e-8)
        improved = False
        for _ in range(20):
            A_aug = np.vstack([WJ, np.sqrt(lam) * np.diag(col)])
            b_aug = np.concatenate([-WF, np.zeros(14)])
            dz, *_ = np.linalg.lstsq(A_aug, b_aug, rcond=None)
            fac = max(np.linalg.norm(dz[:12]) / 0.01, abs(dz[12]) / 0.05,
                      abs(dz[13]) / 3e-4, 1.0)
            dz = dz / fac
            step = 1.0
            while step > 1e-4:
                yn, Tn, mun = y + step*dz[:12], T + step*dz[12], mu + step*dz[13]
                Fn, Jn, Phin, yTn, dminn, stn = prob.equations(yn, Tn, mun, eps)
                if stn == 0 and float(np.linalg.norm(prob.W @ Fn)) < nF:
                    break
                step *= 0.5
            else:
                lam = max(lam * 10.0, 1e-9); continue
            y, T, mu, F, J, Phi, dmin = yn, Tn, mun, Fn, Jn, Phin, dminn
            lam = max(lam * 0.25, 1e-13); improved = True; break
        if not improved:
            print(f"  floor: clos={clos:.3e}", flush=True)
            return y, T, mu, Phi, dmin, clos, nF, clos < 1e-6
    WF = prob.W @ F; nF = float(np.linalg.norm(WF)); clos = float(np.linalg.norm(F[:12]))
    return y, T, mu, Phi, dmin, clos, nF, clos < 1e-6

recs = [seed]
pts = [(0.0, prob.y_ref.copy(), prob.T_ref, mu0),
       (seed["eps"], np.array(seed["y0"]), seed["T"], seed["mu"])]
for eps in [0.006, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04]:
    (e1, y1, T1, m1), (e2, y2, T2, m2) = pts[-2], pts[-1]
    f = (eps - e2) / (e2 - e1)
    y_seed, T_seed = y2 + f*(y2-y1), T2 + f*(T2-T1)
    mu_pred = mu0 + (m2 - mu0) * (eps/e2)**2
    print(f"\n-- eps={eps:g} mu_pred={mu_pred:.11f}", flush=True)
    t0 = time.time()
    y, T, mu, Phi, dmin, clos, nF, ok2 = solve_tr(y_seed, T_seed, mu_pred, eps)
    rec = bh.analyze_orbit(prob, y, T, mu, Phi, dmin, clos, nF, eps, ok2, "h15_lower")
    rec["seconds"] = round(time.time()-t0, 1); rec["itol"] = ITOL
    rec["mu_pred_quadratic"] = float(mu_pred); rec["trust_region"] = True
    recs.append(rec)
    json.dump(recs, open(os.path.join(HERE, "h15_trust_family20.json"), "w"), indent=2)
    if clos > 1e-6 or abs(mu - mu_pred) > 0.002:
        print(f"STOP eps={eps:g} clos={clos:.2e} mu={mu:.8f} pred={mu_pred:.8f}", flush=True)
        break
    pts.append((eps, y, T, mu))
print("ALL DONE")
