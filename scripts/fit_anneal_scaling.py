"""Within one wafer (Patelli et al. 2026: as grown and annealed at 780, 860, 900 C, same Mg
profile by SIMS), how does the Hall mobility at 24 K and 80 K change with the hole density?
Fit mu ~ p^k. Neutral centres give a mobility independent of density (k = 0, the Erginsoy rate
does not depend on energy); interface roughness gives k of about -2.2 (results/ir_vs_p.json,
g ~ p^-1.18 so mu ~ p^-2.18).
usage: python3 scripts/fit_anneal_scaling.py -> results/anneal_scaling.json"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "..", "data", "samples.json")))["Patelli_SI_hall"]
ir = json.load(open(os.path.join(HERE, "..", "results", "ir_vs_p.json")))
ps = np.array([float(k) for k in ir])
gs = np.array([ir[k]["g_roughness"] for k in ir])
k_ir = np.polyfit(np.log(ps), np.log(gs), 1)[0] - 1.0          # mu ~ g / p
out = {"k_roughness": float(k_ir)}
for T in ("24K", "80K"):
    mu = np.array([S[T][a][0] for a in ("pristine", "780C", "860C", "900C")])
    p = np.array([S[T][a][1] * 1e-5 for a in ("pristine", "780C", "860C", "900C")])   # x 100 nm -> cm^-2
    x, y = np.log(p), np.log(mu)
    A = np.vstack([x, np.ones_like(x)]).T
    coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    k = coef[0]
    resid = y - A @ coef
    se = np.sqrt(np.sum(resid ** 2) / (len(x) - 2) / np.sum((x - x.mean()) ** 2))
    out[T] = {"p_cm2": p.tolist(), "mu": mu.tolist(), "k": float(k), "k_err": float(se),
              "sigma_from_roughness": float((k - k_ir) / se), "sigma_from_neutral": float(k / se)}
    print("%s: p %s, mu %s -> mu ~ p^(%.2f +- %.2f); roughness predicts %.2f (%.1f sigma away), neutral 0 (%.1f sigma)"
          % (T, np.round(p / 1e12, 2), np.round(mu, 1), k, se, k_ir, (k - k_ir) / se, k / se))
json.dump(out, open(os.path.join(HERE, "..", "results", "anneal_scaling.json"), "w"), indent=1)
