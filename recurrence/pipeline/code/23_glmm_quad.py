"""
23_glmm_quad.py -- deterministic donor-level Poisson-lognormal GLMM by maximum likelihood (load with seqproc._load_module).

    O_d ~ Poisson(E_d * exp(beta + u_d)),   u_d ~ N(0, sigma2)        (donor-level, clone-collapsed counts)

The donor-level marginal likelihood  int Pois(O_d | E_d e^{beta+u}) N(u; 0, sigma2) du  is evaluated by ADAPTIVE
Gauss-Hermite quadrature (Liu & Pierce 1994; N_NODES = 25 >= 20): nodes are centred at each donor's own posterior
mode (Newton) and scaled by its curvature, which is required here because donor counts reach 1e4-1e5 and the
integrand is then far narrower than the plain-GH node spacing. Optimisation over (beta, log sigma) by scipy
L-BFGS-B from several fixed starts (no random numbers anywhere: the fit is deterministic). Marginal = exp(beta + sigma2/2),
conditional = exp(beta). Confidence intervals come from the donor bootstrap (done by the caller), not the Hessian.
self_test(): simulated nulls (sigma2 = 0 and sigma2 > 0) like 19's self-test; run `python 23_glmm_quad.py`.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

N_NODES = 25
_X, _W = np.polynomial.hermite.hermgauss(N_NODES)          # int f(x) e^{-x^2} dx ~ sum w f(x)
LOG_SIG_MIN, LOG_SIG_MAX = -7.0, 1.5


def _donor_modes(O, E, beta, s2, n_iter=25):
    """per-donor posterior mode of  O (beta+u) - E e^{beta+u} - u^2/(2 s2)  (Newton, concave)."""
    u = np.zeros_like(O)
    for _ in range(n_iter):
        mu = E * np.exp(beta + u)
        g = O - mu - u / s2
        h = mu + 1.0 / s2
        step = g / h
        u = u + np.clip(step, -5, 5)
        if np.max(np.abs(step)) < 1e-10:
            break
    return u


def nll(params, O, E):
    beta, logs = params
    s2 = np.exp(2 * logs)
    u0 = _donor_modes(O, E, beta, s2)
    mu0 = E * np.exp(beta + u0)
    h = mu0 + 1.0 / s2
    sc = np.sqrt(2.0 / h)                                   # (D,)
    u = u0[:, None] + sc[:, None] * _X[None, :]             # (D, K)
    lam = E[:, None] * np.exp(beta + u)
    logf = O[:, None] * (beta + u) + O[:, None] * np.log(E[:, None]) - lam - gammaln(O[:, None] + 1) \
        - 0.5 * np.log(2 * np.pi * s2) - u ** 2 / (2 * s2)
    # int f(u) du = sum_k w_k exp(x_k^2) f(u_k) * sc
    terms = logf + _X[None, :] ** 2 + np.log(_W)[None, :] + np.log(sc)[:, None]
    m = terms.max(axis=1, keepdims=True)
    ll = (m[:, 0] + np.log(np.exp(terms - m).sum(axis=1))).sum()
    return -ll


def fit(O, E, starts=((0.0, 0.1), (0.0, 0.5), (0.0, -2.5)), x0=None):
    """returns dict(beta, sigma2, marginal_log, loglik) or None. O, E 1-d float arrays (E > 0 required).
    x0 = (beta, log sigma): a single warm start (used inside the bootstrap)."""
    O = np.asarray(O, float)
    E = np.asarray(E, float)
    ok = E > 0
    O, E = O[ok], E[ok]
    if len(O) < 3 or O.sum() == 0 and E.sum() == 0:
        return None
    b0 = float(np.log((O.sum() + 0.5) / E.sum()))
    best = None
    for db, ls in ([(None, None)] if x0 is not None else starts):
        try:
            start = list(x0) if x0 is not None else [b0 + db, ls]
            r = minimize(nll, x0=start, args=(O, E), method="L-BFGS-B",
                         bounds=[(-20, 20), (LOG_SIG_MIN, LOG_SIG_MAX)])
        except Exception:
            continue
        if best is None or r.fun < best.fun - 1e-9:
            best = r
    if best is None:
        return None
    beta, logs = best.x
    s2 = float(np.exp(2 * logs))
    return {"beta": float(beta), "sigma2": s2, "marginal_log": float(beta + s2 / 2), "loglik": float(-best.fun),
            "boundary": bool(logs <= LOG_SIG_MIN + 1e-3)}


def self_test(n_sim=30, D=60, seed=20261112, verbose=True):
    rng = np.random.default_rng(seed)
    out = {}
    for label, beta, s2 in (("null sigma2=0", 0.0, 0.0), ("sigma2=0.30", 0.5, 0.30), ("sigma2=1.0", -0.3, 1.0)):
        bs, ss, ms = [], [], []
        for _ in range(n_sim):
            E = np.exp(rng.uniform(np.log(0.2), np.log(300), size=D))
            u = rng.normal(0, np.sqrt(s2), size=D) if s2 > 0 else np.zeros(D)
            O = rng.poisson(E * np.exp(beta + u)).astype(float)
            f = fit(O, E)
            bs.append(f["beta"]); ss.append(f["sigma2"]); ms.append(f["marginal_log"])
        out[label] = (np.mean(bs), np.mean(ss), np.mean(ms))
        if verbose:
            print(f"  {label}: true beta={beta:+.2f}, sigma2={s2:.2f} -> mean fitted beta={np.mean(bs):+.3f} "
                  f"(sd {np.std(bs):.3f}), sigma2={np.mean(ss):.3f}, marginal_log={np.mean(ms):+.3f} (true {beta + s2 / 2:+.3f})")
    ok = (abs(out["null sigma2=0"][0]) < 0.1 and out["null sigma2=0"][1] < 0.05 and
          abs(out["sigma2=0.30"][0] - 0.5) < 0.1 and abs(out["sigma2=0.30"][1] - 0.30) < 0.1 and
          abs(out["sigma2=1.0"][0] + 0.3) < 0.3 and abs(out["sigma2=1.0"][1] - 1.0) < 0.35)
    # determinism: same data twice -> identical
    E = np.exp(rng.uniform(0, 5, 40)); O = rng.poisson(E * 1.3).astype(float)
    a, b = fit(O, E), fit(O, E)
    det = a["beta"] == b["beta"] and a["sigma2"] == b["sigma2"]
    if verbose:
        print(f"  deterministic (identical refit): {det}")
        print(f"GLMM QUADRATURE SELF-TEST: {'PASS' if (ok and det) else 'FAIL'}")
    return ok and det


if __name__ == "__main__":
    import time
    t = time.time(); self_test(); print(f"{time.time() - t:.1f}s")
