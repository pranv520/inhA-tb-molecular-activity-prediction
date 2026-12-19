#!/usr/bin/env python3
"""
Full-output version of the InhA scaffold-grouped CV.

Same data, folds, features, models and tuning as inha_benchmark.py (it imports that file),
but it SAVES everything needed to recompute and audit the metrics:
  oof_rep{r}.csv           out-of-fold prediction for every compound, every model, repeat r,
                           plus the fold id and max Tanimoto similarity to that fold's training set
  fold_metrics_rep{r}.csv  MAE/RMSE/R2/Spearman for each of the 5 test folds, each model, repeat r

Usage:
  python src/inha_cv_full.py run data/processed/inha_ic50_clean.csv out_dir 0 1 2   # repeats to run
  python src/inha_cv_full.py summarise data/processed/inha_ic50_clean.csv out_dir   # combine all repeats

Run repeats one at a time or together; the folds for repeat r do not depend on which others are run.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.svm import SVR
from sklearn.kernel_ridge import KernelRidge
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
from inha_benchmark import featurise, minmax_kernel, make_folds, tune  # noqa: E402

N_REP_TOTAL = 3   # design: 5 folds x 3 repeats (fold assignment for repeat r depends only on r)


def build_models(feats, y):
    morgan, maccs, desc, K = feats["morgan"], feats["maccs"], feats["desc"], feats["K"]
    mm_desc = np.hstack([morgan, desc])

    def rf(X):
        return lambda a, b, p=None: RandomForestRegressor(300, random_state=0, n_jobs=-1).fit(X[a], y[a]).predict(X[b])

    def et(X):
        return lambda a, b, p=None: ExtraTreesRegressor(300, random_state=0, n_jobs=-1).fit(X[a], y[a]).predict(X[b])

    def hgb(X):
        return lambda a, b, p=None: HistGradientBoostingRegressor(max_iter=200, learning_rate=0.05, random_state=0).fit(X[a], y[a]).predict(X[b])

    def mean_base(a, b, p=None):
        return np.full(len(b), y[a].mean())

    def nn1(a, b, p=None):
        return y[a][K[np.ix_(b, a)].argmax(1)]

    def knn(a, b, p=5):
        S = K[np.ix_(b, a)]
        idx = np.argsort(-S, 1)[:, :p]
        w = np.take_along_axis(S, idx, 1) + 1e-6
        return (y[a][idx] * w).sum(1) / w.sum(1)

    def svr_tani(a, b, p):
        C, eps = p
        return SVR(kernel="precomputed", C=C, epsilon=eps).fit(K[np.ix_(a, a)], y[a]).predict(K[np.ix_(b, a)])

    def krr_tani(a, b, p):
        return KernelRidge(alpha=p, kernel="precomputed").fit(K[np.ix_(a, a)], y[a] - y[a].mean()).predict(K[np.ix_(b, a)]) + y[a].mean()

    def svr_desc(a, b, p):
        C, gamma = p
        sc = StandardScaler().fit(desc[a])
        Xa, Xb = np.clip(sc.transform(desc[a]), -5, 5), np.clip(sc.transform(desc[b]), -5, 5)
        return SVR(C=C, gamma=gamma, epsilon=0.1).fit(Xa, y[a]).predict(Xb)

    return {
        "Mean baseline": (mean_base, None),
        "1-NN Tanimoto": (nn1, None),
        "kNN (k tuned) Tanimoto": (knn, [3, 5, 8]),
        "RF  | Morgan counts": (rf(morgan), None),
        "RF  | RDKit descriptors": (rf(desc), None),
        "RF  | Morgan+descriptors": (rf(mm_desc), None),
        "RF  | MACCS": (rf(maccs), None),
        "ExtraTrees | Morgan": (et(morgan), None),
        "HistGB | descriptors": (hgb(desc), None),
        "SVR | Tanimoto kernel (tuned)": (svr_tani, [(c, e) for c in (1, 3, 10) for e in (0.05, 0.2)]),
        "KRR | Tanimoto kernel (tuned)": (krr_tani, [0.03, 0.1, 0.3, 1.0]),
        "SVR | RBF descriptors (tuned)": (svr_desc, [(c, g) for c in (1, 3, 10) for g in (0.0005, 0.002, 0.01)]),
    }


def metrics(yt, yp):
    rho = spearmanr(yt, yp)[0] if np.std(yp) > 0 else np.nan
    return (mean_absolute_error(yt, yp), np.sqrt(mean_squared_error(yt, yp)), r2_score(yt, yp), rho)


def load(path):
    d = pd.read_csv(path)
    y = d["pIC50"].values.astype(float)
    morgan, maccs, desc, scaf = featurise(d["std_smiles"])
    K = minmax_kernel(morgan, morgan)
    folds = make_folds(scaf, N_REP_TOTAL)
    return d, y, scaf, folds, {"morgan": morgan, "maccs": maccs, "desc": desc, "K": K}


def run_reps(path, out, reps):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    d, y, scaf, folds, feats = load(path)
    models = build_models(feats, y)
    K = feats["K"]
    n = len(y)
    for r in reps:
        oof = {m: np.zeros(n) for m in models}
        maxsim = np.zeros(n)
        frows = []
        for f in range(5):
            te = np.where(folds[r] == f)[0]
            tr = np.where(folds[r] != f)[0]
            maxsim[te] = K[np.ix_(te, tr)].max(1)
            for name, (fn, grid) in models.items():
                if grid is None:
                    p_te = fn(tr, te)
                else:
                    p_te = fn(tr, te, tune(fn, grid, tr, scaf, y))
                oof[name][te] = p_te
                frows.append((name, r, f, len(te), *metrics(y[te], p_te)))
            print(f"repeat {r} fold {f} done", flush=True)
        o = pd.DataFrame(oof)
        o.insert(0, "max_sim_to_train", maxsim)
        o.insert(0, "fold", folds[r])
        o.insert(0, "pIC50_true", y)
        o.insert(0, "repeat", r)
        o.insert(0, "conn", d["conn"].values)
        o.round(4).to_csv(out / f"oof_rep{r}.csv", index=False)
        pd.DataFrame(frows, columns=["model", "repeat", "fold", "n_test", "MAE", "RMSE", "R2", "Spearman"]) \
            .round(4).to_csv(out / f"fold_metrics_rep{r}.csv", index=False)


def summarise(path, out, n_boot=2000):
    out = Path(out)
    d = pd.read_csv(path)
    y = d["pIC50"].values.astype(float)
    oofs = [pd.read_csv(f) for f in sorted(out.glob("oof_rep*.csv"))]
    fm = pd.concat([pd.read_csv(f) for f in sorted(out.glob("fold_metrics_rep*.csv"))])
    reps = len(oofs)
    models = [c for c in oofs[0].columns if c not in ("conn", "repeat", "pIC50_true", "fold", "max_sim_to_train")]
    rng = np.random.RandomState(0)
    boot_idx = rng.randint(0, len(y), (n_boot, len(y)))
    rows = []
    for m in models:
        pooled = np.array([metrics(y, o[m].values) for o in oofs])
        fold_mae = fm[fm.model == m].MAE
        err = np.mean([np.abs(y - o[m].values) for o in oofs], axis=0)  # per-compound error averaged over repeats
        bs = err[boot_idx].mean(1)
        rows.append({"model": m, "repeats": reps,
                     "MAE": pooled[:, 0].mean(), "MAE_sd_across_repeats": pooled[:, 0].std(),
                     "MAE_sd_across_folds": fold_mae.std(),
                     "MAE_boot95_lo": np.percentile(bs, 2.5), "MAE_boot95_hi": np.percentile(bs, 97.5),
                     "RMSE": pooled[:, 1].mean(), "R2": pooled[:, 2].mean(), "R2_sd_across_repeats": pooled[:, 2].std(),
                     "Spearman": pooled[:, 3].mean()})
    res = pd.DataFrame(rows).sort_values("MAE").round(3)
    res.to_csv(out / "summary_metrics.csv", index=False)
    print(res.to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("run", "summarise"):
        sys.exit(__doc__)
    if sys.argv[1] == "run":
        run_reps(sys.argv[2], sys.argv[3], [int(x) for x in sys.argv[4:]])
    else:
        summarise(sys.argv[2], sys.argv[3])
