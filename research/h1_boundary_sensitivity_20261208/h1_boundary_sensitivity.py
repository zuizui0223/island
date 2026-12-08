"""Private, fixed-family H1 conditional active-face sensitivity (not primary replay)."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import yaml
from scipy.optimize import root
from scipy.special import digamma, polygamma

from island_v2.chapter1_all_data_probability import (
    _fit_single_beta_binomial, _prepare, _standardize, build_broad_counts,
)
from island_v2.chapter1_h1_traitwise import cluster_inference
from island_v2.chapter1_wcvp_native_compatibility import build_regional_native_compatible_flora

BOUNDS = (-6.0, 12.0)
BOUND_TOL = 1e-7
SCORE_TOL = 1e-8
KEYS = ["evidence_scope", "flora_scope", "context", "outcome"]
SOURCE_BLOBS = {
    "chapter1_h1_traitwise.py": "2443165673f03c2b3aa447615473f082929692ee",
    "chapter1_all_data_probability.py": "9ce9ad14a275467844c7c997cea5cb4ea914a183",
    "chapter1_wcvp_native_compatibility.py": "956c2e024ae60379ce1acc8ab1ea38942c75b59a",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def smooth_score_hessian(theta, y, n, x):
    """Per-island smooth scores and summed negative Hessian, before clipping."""
    eta = x @ theta[:-1]
    if not np.isfinite(theta).all() or np.max(np.abs(eta)) >= 30:
        raise ValueError("nonfinite state or eta clipping")
    k = np.exp(theta[-1])
    p = 1 / (1 + np.exp(-eta))
    q = 1 - p
    a, b = k*p, k*q
    if not np.isfinite(k) or min(a.min(), b.min()) <= 1e-10:
        raise ValueError("shape clipping or nonfinite concentration")
    A = digamma(y+a) - digamma(a)
    B = digamma(n-y+b) - digamma(b)
    C = digamma(n+k) - digamma(k)
    Ap = polygamma(1, y+a) - polygamma(1, a)
    Bp = polygamma(1, n-y+b) - polygamma(1, b)
    Cp = polygamma(1, n+k) - polygamma(1, k)
    d = p*q
    lp = k*(A-B)
    lk = p*A+q*B-C
    lpp = k*k*(Ap+Bp)
    lpk = A-B+k*(p*Ap-q*Bp)
    lkk = p*p*Ap+q*q*Bp-Cp
    see = lpp*d*d+lp*d*(1-2*p)
    sek = d*k*lpk
    skk = k*lk+k*k*lkk
    score = np.column_stack((x*(lp*d)[:, None], k*lk))
    h = np.empty((x.shape[1]+1, x.shape[1]+1))
    h[:-1, :-1] = -(x.T @ (x*see[:, None]))
    h[:-1, -1] = h[-1, :-1] = -(x.T @ sek)
    h[-1, -1] = -skk.sum()
    return score, (h+h.T)/2


def face_inference(theta, score, h, labels, face):
    free = slice(None) if face == "interior" else slice(None, -1)
    h = h[free, free]
    score = score[:, free]
    np.linalg.cholesky(h)
    slope = len(theta)-2
    direction = np.linalg.solve(h, np.eye(len(h))[slope])
    influences = np.array([direction @ score[labels == g].sum(axis=0) for g in np.unique(labels)])
    return cluster_inference(theta[slope], influences, len(labels), len(h))


def fit(part, cfg):
    base = {"n_islands": int(part.island_id.nunique()), "n_species_trials": int(part.trials.sum())}
    if base["n_islands"] < cfg["minimum_islands_per_outcome"]:
        return dict(base, status="insufficient_islands")
    names = [*cfg["baseline_covariates"], cfg["geography_column"]]
    x = np.column_stack([np.ones(len(part)), *[_standardize(part[c]) for c in names]])
    if np.linalg.matrix_rank(x) != x.shape[1]:
        return dict(base, status="rank_deficient_design")
    y, n = part.successes.to_numpy(float), part.trials.to_numpy(float)
    labels = part[cfg["cluster_column"]].astype(str).to_numpy()
    start = _fit_single_beta_binomial(y, n, x, ["intercept", *names], max_iter=cfg["max_iter"])
    if not start["success"]:
        start = _fit_single_beta_binomial(y, n, x, ["intercept", *names], max_iter=cfg["retry_max_iter"])
    theta0 = start["theta"].copy()
    base.update(initial_optimizer_success=bool(start["success"]), initial_log_kappa=float(theta0[-1]))
    face = "interior"
    if abs(theta0[-1]-BOUNDS[1]) <= BOUND_TOL:
        face = "upper"
    elif abs(theta0[-1]-BOUNDS[0]) <= BOUND_TOL:
        face = "lower"
    base["face"] = face
    fixed = None if face == "interior" else BOUNDS[1 if face == "upper" else 0]
    free = slice(None) if fixed is None else slice(None, -1)
    def expand(z):
        return z if fixed is None else np.r_[z, fixed]
    def fun(z):
        s, _ = smooth_score_hessian(expand(z), y, n, x)
        return s[:, free].sum(axis=0)/len(part)
    def jac(z):
        _, h = smooth_score_hessian(expand(z), y, n, x)
        return -h[free, free]/len(part)
    try:
        rr = root(fun, theta0[free], jac=jac, method="hybr", options={"xtol": 1e-10, "maxfev": 200})
        theta = expand(rr.x)
        score, h = smooth_score_hessian(theta, y, n, x)
        total = score.sum(axis=0)
        if face == "upper":
            total[-1] = min(total[-1], 0.)
        elif face == "lower":
            total[-1] = max(total[-1], 0.)
        residual = float(np.max(np.abs(total))/len(part))
        base.update(root_success=bool(rr.success), root_status=int(rr.status),
                    log_kappa=float(theta[-1]), projected_score_per_island=residual)
        if face == "interior" and not BOUNDS[0] < theta[-1] < BOUNDS[1]:
            return dict(base, status="left_interior")
        if not np.isfinite(residual) or residual > SCORE_TOL:
            return dict(base, status="score_or_kkt_failure")
        active_h = h[free, free]
        base["active_hessian_condition"] = float(np.linalg.cond(active_h))
        result = face_inference(theta, score, h, labels, face)
        return dict(base, **result)
    except (ValueError, np.linalg.LinAlgError, FloatingPointError) as exc:
        return dict(base, status="numeric_or_curvature_failure", reason=str(exc))


def validate_synthetic():
    from island_v2.chapter1_all_data_probability import _beta_binomial_value_score
    x = np.column_stack([np.ones(6), np.linspace(-1, 1, 6)])
    y = np.array([2., 4., 9., 6., 11., 15.])
    n = np.array([11., 15., 20., 14., 19., 21.])
    for logk, face in [(2.3, "interior"), (12., "upper")]:
        theta = np.array([.2, .4, logk])
        score, h = smooth_score_hessian(theta, y, n, x)
        _, ref = _beta_binomial_value_score(theta, y, n, x)
        np.testing.assert_allclose(score, ref, rtol=1e-7, atol=1e-8)
        # Compare against frozen score, only free derivatives at the upper face.
        dim = len(theta) if face == "interior" else len(theta)-1
        for j in range(dim):
            e = np.eye(len(theta))[j]*1e-4
            plus = _beta_binomial_value_score(theta+e, y, n, x)[1].sum(axis=0)
            minus = _beta_binomial_value_score(theta-e, y, n, x)[1].sum(axis=0)
            np.testing.assert_allclose(h[:dim, j], -(plus-minus)[:dim]/2e-4, rtol=1e-4, atol=2e-5)
    labels = np.array(["a","a","b","b","c","c"])
    theta = np.array([.2, .4, 12.])
    score, h = smooth_score_hessian(theta, y, n, x)
    got = face_inference(theta, score, h, labels, "upper")
    bread = np.linalg.inv(h[:-1,:-1])
    cluster_scores = np.array([score[labels==g,:-1].sum(axis=0) for g in np.unique(labels)])
    sandwich = bread @ (cluster_scores.T @ cluster_scores) @ bread
    expected = np.sqrt(sandwich[1,1] * (3/2)*(5/4))
    np.testing.assert_allclose(got["se"], expected, atol=1e-12, rtol=1e-10)


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    assert args.repo.resolve() not in args.output.resolve().parents and not args.output.exists()
    validate_synthetic()
    result_dir = Path("results/h1_final_traitwise_t_20261004")
    manifest = json.loads((args.repo/result_dir/"manifest.json").read_text())
    lock = json.loads((args.repo/"config/chapter1_submission_current.json").read_text())
    versions = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}
    assert all(manifest[k] == v for k,v in versions.items())
    paths = {k: args.inputs/v["name"] for k,v in manifest["inputs"].items()}
    assert len(paths) == 7 and all(sha(p) == manifest["inputs"][k]["sha256"] for k,p in paths.items())
    for p, expected in SOURCE_BLOBS.items():
        b = (args.repo/"src/island_v2"/p).read_bytes()
        assert hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest() == expected
    scopes = [(e,f) for e in ("all","direct") for f in ("broad","wcvp")]
    refs = {}
    for name in [f"{e}_{f}" for e,f in scopes]+["traitwise_results"]:
        p = result_dir/f"{name}.csv"
        assert sha(args.repo/p) == lock["files"][p.as_posix()]
        refs[name] = pd.read_csv(args.repo/p)
    ref = refs["traitwise_results"].set_index(KEYS).sort_index()
    assert len(ref)==112 and ref.index.is_unique
    pd.testing.assert_frame_equal(pd.concat([refs[f"{e}_{f}"] for e,f in scopes]).set_index(KEYS).sort_index(),ref,check_dtype=False)
    cfg = yaml.safe_load(paths["config"].read_text())
    assert cfg["multiplicity"] == "none" and cfg["alpha"]==.05
    flora = pd.read_csv(paths["flora"], dtype={"island_id":str})
    cov = pd.read_csv(paths["covariates"], dtype={"island_id":str})
    native, coverage = build_regional_native_compatible_flora(flora,pd.read_csv(paths["wcvp"]),pd.read_csv(paths["mapping"],dtype={"island_id":str}))
    assert coverage == manifest["wcvp_coverage"]
    rows = []
    for e in ("all","direct"):
        audit = pd.read_csv(paths[f"{e}_audit"])
        for f,source,stratum in [("broad",flora,"all_observed"),("wcvp",native,"all_native")]:
            local = dict(cfg,strata=[stratum])
            prepared = _prepare(build_broad_counts(source,audit,local),cov,local)
            for context in cfg["contexts"]:
                for outcome in cfg["model_outcomes"]:
                    key=(e,f,context,outcome)
                    part=prepared.loc[prepared[cfg["context_column"]].eq(context)&prepared.outcome.eq(outcome)]
                    row=fit(part,cfg)
                    original=ref.loc[key]
                    assert row["n_islands"]==original.n_islands and row["n_species_trials"]==original.n_species_trials
                    row.update(dict(zip(KEYS,key)),frozen_estimate=float(original.estimate),frozen_p=float(original.p_two_sided),frozen_se=float(original.se))
                    rows.append(row)
                    print(e,f,context,outcome,row['status'],row.get('face'),flush=True)
    data=pd.DataFrame(rows)
    assert data.set_index(KEYS).sort_index().index.equals(ref.index)
    ok=data.status.eq('ok')
    data['decision']=np.where(ok,np.where(data.p_two_sided.lt(.05),np.where(data.estimate.gt(0),'positive','negative'),'unsupported'),'failed')
    data['frozen_decision']=np.where(data.frozen_p.lt(.05),np.where(data.frozen_estimate.gt(0),'positive','negative'),'unsupported')
    data['sign_change']=ok & (np.sign(data.estimate)!=np.sign(data.frozen_estimate))
    data['decision_change']=ok & (data.decision!=data.frozen_decision)
    summary={'protocol':'fixed_full_family_conditional_active_face','versions':versions,'pandas':pd.__version__,'platform':platform.platform(),'inputs_verified':7,'reference_csvs_verified':5,'model_code_blobs_verified':3,'wcvp_coverage_exact':True,'all_keys_and_counts_match':True,'synthetic_validation_pass':True,'attempted':len(data),'accepted':int(ok.sum()),'faces':data.face.value_counts().to_dict(),'statuses':data.status.value_counts().to_dict(),'sign_changes':int(data.sign_change.sum()),'nominal_decision_changes':int(data.decision_change.sum()),'max_abs_slope_difference_accepted':float((data.loc[ok,'estimate']-data.loc[ok,'frozen_estimate']).abs().max()),'max_abs_p_difference_accepted':float((data.loc[ok,'p_two_sided']-data.loc[ok,'frozen_p']).abs().max()),'max_relative_se_difference_accepted':float(((data.loc[ok,'se']-data.loc[ok,'frozen_se'])/data.loc[ok,'frozen_se']).abs().max()),'scopes':{},'strict_replay_certified':False,'science_lock_changed':False,'rights_certified':False}
    for e,f in scopes:
        d=data[data.evidence_scope.eq(e)&data.flora_scope.eq(f)]
        summary['scopes'][f'{e}_{f}']={'slots':len(d),'accepted':int(d.status.eq('ok').sum()),'upper':int(d.face.eq('upper').sum()),'lower':int(d.face.eq('lower').sum()),'interior':int(d.face.eq('interior').sum()),'supported':int(d.decision.isin(['positive','negative']).sum()),'frozen_supported':int(d.frozen_decision.isin(['positive','negative']).sum()),'sign_changes':int(d.sign_change.sum()),'nominal_decision_changes':int(d.decision_change.sum())}
    summary['failures']=json.loads(data.loc[~ok,KEYS+['status','face','projected_score_per_island']].to_json(orient='records'))
    summary['changes']=data.loc[data.sign_change|data.decision_change,KEYS+['face','estimate','p_two_sided','frozen_estimate','frozen_p','decision','frozen_decision']].to_dict('records')
    summary['self_compatibility']=json.loads(data.loc[data.outcome.eq('self_compatibility'),KEYS+['status','face','estimate','p_two_sided','frozen_estimate','frozen_p']].to_json(orient='records',double_precision=15))
    args.output.mkdir(mode=0o700)
    data.to_csv(args.output/'boundary_sensitivity.csv',index=False)
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary,indent=2,allow_nan=False))


if __name__ == '__main__':
    main()
