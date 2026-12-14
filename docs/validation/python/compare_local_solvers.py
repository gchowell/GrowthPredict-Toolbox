"""SLSQP against L-BFGS-B as the local solver of the Python fit_model (v1.2.0).

Four windows (mpox rows 1-20 and 6-25, curve1 rows 1-30, the simulated GLM series rows 1-60),
GLM and GRM, least squares and negative binomial (method 3), log and linear search scale,
two seeds, 10 start points. The gap of a fit is (objective - best)/|best|, where best is the
lowest objective either solver found for that configuration. Run: python compare_local_solvers.py
Output: ../results/local_solvers_output.txt
"""
import os, sys, time, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "python"))
import growthpredict as gp
from growthpredict import fit_model, initialParams

warnings.simplefilter("ignore")
series = {"mpox": "Most_Recent_Timeseries_US-CDC", "flu": "curve1", "glm_sim": "curve-GLM model-r-0.18-p-0.94-K-10000-M-1-dist1-1-factor1-1"}
cases = []
for name, start, w in [("mpox", 0, 20), ("mpox", 5, 20), ("flu", 0, 30), ("glm_sim", 0, 60)]:
    for flag1 in (1, 2):
        for method1 in (0, 3):
            for logscale in (True, False):
                cases.append((name, start, w, flag1, method1, logscale))

rows = []
for (name, start, w, flag1, method1, logscale) in cases:
    data, _ = gp.load_timeseries(series[name])
    d1 = data[start:start + w, :]
    out = {}
    for alg in ("SLSQP", "L-BFGS-B"):
        fv, tt, ok = [], 0.0, 0
        for seed in (1, 2):
            gp.rng(seed)
            t0 = time.time()
            try:
                r = fit_model(d1, initialParams(d1[:, 1], flag1), 1, 10, 1, flag1, 0,
                              {"logscale": logscale, "optimOptions": {"Algorithm": alg}}, method1=method1)
                fv.append(r.fval); ok += r.flagg > 0
            except Exception as e:
                fv.append(np.inf)
            tt += time.time() - t0
        out[alg] = (np.array(fv), tt / 2, ok)
    best = min(out["SLSQP"][0].min(), out["L-BFGS-B"][0].min())
    rows.append((name, start, w, flag1, method1, logscale,
                 (out["SLSQP"][0] - best) / abs(best), (out["L-BFGS-B"][0] - best) / abs(best), out["SLSQP"][1], out["L-BFGS-B"][1]))
    print("%-8s s%-2d w%-2d flag%d m%d log=%d | SLSQP gap max %.2e  %.2fs | LBFGSB gap max %.2e  %.2fs" % (
        name, start, w, flag1, method1, logscale, rows[-1][6].max(), rows[-1][8], rows[-1][7].max(), rows[-1][9]), flush=True)

gs = np.array([r[6].max() for r in rows]); gl = np.array([r[7].max() for r in rows])
lg = np.array([r[5] for r in rows])
for label, m in (("log scale", lg), ("linear scale", ~lg)):
    print("\n%s (%d configs x 2 seeds), worst-seed gap above the best objective found:" % (label, m.sum()))
    for nm, g in (("SLSQP", gs), ("L-BFGS-B", gl)):
        print("  %-9s within 1e-6: %2d   within 1%%: %2d   above 1%%: %2d   worst %.3g" % (
            nm, (g[m] <= 1e-6).sum(), (g[m] <= 1e-2).sum(), (g[m] > 1e-2).sum(), np.nanmax(g[m])))
print("\nmean time per fit: SLSQP %.2fs, L-BFGS-B %.2fs" % (np.mean([r[8] for r in rows]), np.mean([r[9] for r in rows])))
