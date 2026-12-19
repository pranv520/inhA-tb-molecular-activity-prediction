#!/usr/bin/env python3
"""
InhA QSAR benchmark: repeated scaffold-grouped 5-fold CV with FROZEN folds.

Usage: python inha_benchmark.py inha_ic50_clean.csv out_dir [n_repeats=5]

Outputs in out_dir:
  folds.csv          frozen fold assignment per compound per repeat (reuse for EVERY model)
  results.csv        mean +/- SD across repeats for each model (MAE, RMSE, R2, Spearman)
  oof_predictions.csv out-of-fold predictions (repeat 0) for every model
  pred_vs_true.png   predicted vs measured, best model
All hyperparameters are tuned INSIDE each training fold (never on the test fold).
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, MACCSkeys, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.svm import SVR
from sklearn.kernel_ridge import KernelRidge
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")
SEED = 42


# ---------------------------------------------------------------- features
def featurise(smiles):
    ms = [Chem.MolFromSmiles(s) for s in smiles]
    g = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    morgan = np.array([g.GetCountFingerprintAsNumPy(m) for m in ms], dtype=float)
    maccs = np.array([list(MACCSkeys.GenMACCSKeys(m)) for m in ms], dtype=float)
    desc = np.array([[f(m) for _, f in Descriptors.descList] for m in ms], dtype=float)
    desc = np.nan_to_num(desc, nan=0.0, posinf=0.0, neginf=0.0)
    desc = np.clip(desc, -1e6, 1e6)
    keep = desc.std(0) > 1e-8
    desc = desc[:, keep]
    scaf = np.array([MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in ms])
    return morgan, maccs, desc, scaf


def minmax_kernel(A, B):
    """Tanimoto/MinMax kernel for count vectors."""
    K = np.zeros((len(A), len(B)))
    for i in range(len(A)):
        mn = np.minimum(A[i], B).sum(1)
        mx = np.maximum(A[i], B).sum(1)
        K[i] = mn / np.maximum(mx, 1e-9)
    return K


# ---------------------------------------------------------------- folds
def make_folds(scaf, n_rep, k=5):
    """Random scaffold->fold assignment, greedy to keep fold sizes balanced."""
    uniq, counts = np.unique(scaf, return_counts=True)
    size = dict(zip(uniq, counts))
    folds = np.zeros((n_rep, len(scaf)), dtype=int)
    for r in range(n_rep):
        rng = np.random.RandomState(SEED + r)
        order = rng.permutation(uniq)
        load = np.zeros(k)
        assign = {}
        for s in order:
            f = int(np.argmin(load + rng.rand(k) * 1e-3))
            assign[s] = f
            load[f] += size[s]
        folds[r] = [assign[s] for s in scaf]
    return folds


# ---------------------------------------------------------------- models
def inner_folds(scaf_tr, k=3, seed=0):
    return make_folds(scaf_tr, 1, k)[0] if len(np.unique(scaf_tr)) >= k else np.arange(len(scaf_tr)) % k


def tune(fit_predict, grid, tr_idx, scaf, y, **data):
    """Pick the grid value with the lowest inner-CV MAE."""
    f_in = inner_folds(scaf[tr_idx], 3)
    best, best_mae = grid[0], 1e9
    for p in grid:
        errs = []
        for f in range(3):
            a, b = tr_idx[f_in != f], tr_idx[f_in == f]
            if len(b) == 0 or len(a) == 0:
                continue
            errs.append(mean_absolute_error(y[b], fit_predict(a, b, p, **data)))
        m = np.mean(errs)
        if m < best_mae:
            best, best_mae = p, m
    return best


def run(feats, y, scaf, folds, n_rep):
    morgan, maccs, desc, K = feats["morgan"], feats["maccs"], feats["desc"], feats["K"]
    mm_desc = np.hstack([morgan, desc])

    def rf(X, **kw):
        return lambda a, b, p=None: RandomForestRegressor(300, random_state=0, n_jobs=-1, **kw).fit(X[a], y[a]).predict(X[b])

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

    models = {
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
    n = len(y)
    rows, oof_store = [], {}
    for name, (fn, grid) in models.items():
        per_rep = []
        for r in range(n_rep):
            oof = np.zeros(n)
            for f in range(5):
                te = np.where(folds[r] == f)[0]
                tr = np.where(folds[r] != f)[0]
                if grid is None:
                    oof[te] = fn(tr, te)
                else:
                    p = tune(fn, grid, tr, scaf, y)
                    oof[te] = fn(tr, te, p)
            per_rep.append((mean_absolute_error(y, oof), np.sqrt(mean_squared_error(y, oof)),
                            r2_score(y, oof), spearmanr(y, oof)[0]))
            if r == 0:
                oof_store[name] = oof
        a = np.array(per_rep)
        rows.append({"model": name,
                     "MAE": a[:, 0].mean(), "MAE_sd": a[:, 0].std(),
                     "RMSE": a[:, 1].mean(), "R2": a[:, 2].mean(), "R2_sd": a[:, 2].std(),
                     "Spearman": a[:, 3].mean()})
        print(f"{name:34s} MAE {a[:,0].mean():.3f}±{a[:,0].std():.3f}  R2 {a[:,2].mean():.3f}±{a[:,2].std():.3f}  rho {a[:,3].mean():.3f}", flush=True)
    return pd.DataFrame(rows), oof_store


def main(path, out, n_rep=5):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(path)
    y = d["pIC50"].values.astype(float)
    morgan, maccs, desc, scaf = featurise(d["std_smiles"])
    print(f"n={len(d)}  scaffolds={len(np.unique(scaf))}  descriptors kept={desc.shape[1]}")
    K = minmax_kernel(morgan, morgan)
    folds = make_folds(scaf, n_rep)
    pd.DataFrame(folds.T, columns=[f"rep{r}" for r in range(n_rep)]).assign(conn=d["conn"].values).to_csv(out / "folds.csv", index=False)
    res, oof = run({"morgan": morgan, "maccs": maccs, "desc": desc, "K": K}, y, scaf, folds, n_rep)
    res = res.sort_values("MAE")
    res.round(3).to_csv(out / "results.csv", index=False)
    o = pd.DataFrame(oof); o.insert(0, "pIC50_true", y); o.insert(0, "conn", d["conn"].values)
    o.round(3).to_csv(out / "oof_predictions.csv", index=False)

    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    best = res[~res.model.isin(["Mean baseline", "1-NN Tanimoto"])].iloc[0].model
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(y, oof[best], s=14, alpha=.6)
    lo, hi = y.min() - .3, y.max() + .3
    ax.plot([lo, hi], [lo, hi], "k--", lw=1); ax.fill_between([lo, hi], [lo - 1, hi - 1], [lo + 1, hi + 1], alpha=.1)
    ax.set_xlabel("Measured pIC50"); ax.set_ylabel("Predicted pIC50 (scaffold-CV, out-of-fold)")
    ax.set_title(best + f"\nMAE {res.iloc[0].MAE:.2f}"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    fig.tight_layout(); fig.savefig(out / "pred_vs_true.png", dpi=200)
    print("\nBest non-trivial model:", best)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 5)
