#!/usr/bin/env python3
"""The target call: a sequential test over the read calls of a run, per panel entry.

At one cutoff t: with c of n reads called for an entry at p <= t, the likelihood ratio of a call rate q against the
null rate t, averaged over q log-uniform on [t, 1], is
    LR_t(c, n) = B(c, n - c + 1) (1 - I_t(c, n - c + 1)) / (ln(1/t) t^c (1 - t)^(n - c))
(B the beta function, I the regularized incomplete beta; 1 - I_t(c, n - c + 1) = P[Bin(n, t) <= c - 1]). If the
entry is absent, a read is called for it at p <= t with chance at most t (the read p-value is a p-value), so LR_t is
a nonnegative supermartingale in n, for every t at once. mixture_calls is this test at one cutoff.

(a) levels_bonferroni: cutoffs t_1 .. t_J; call the entry when max_j LR_{t_j} >= J K / alpha_run.
(b) levels_mixture, the default: no grid. With c_t the calls at p <= t,
        M = (1 / L) int_{t_min}^{alpha_max} LR_t(c_t, n) dt / t,    L = ln(alpha_max / t_min),
    the average of LR_t over t log-uniform on [t_min, alpha_max]; call the entry when M >= K / alpha_run.
An average of supermartingales over a fixed weight is a supermartingale, so by Ville's inequality each test keeps the
chance of any false target call in a run at alpha_run (K entry tests, each at alpha_run / K). A call with p below
t_min counts at every cutoff (as p = t_min). t_min: 1 / (unrelated tests in the chance data), 1e-8, onsight's default. Cutoffs with no call contribute 0 to M instead of their LR (at most
1), so M is a lower bound of the average: still valid.

Both tests check an entry only at reads called for it: on any other read every LR_t falls (each q >= t), so the
first crossing is always at a call.

The integral over ln t is exact piecewise: c_t is constant between the calls' p values, and each piece is cut into
spans of at most 1 / (c + 1) in ln t with 4-point Gauss-Legendre (the integrand varies about like t^-c).

    conda activate squiggle
    python3 target_call.py --out <dir>      # calls needed against reads, single cutoffs and (a), (b); no data needed
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.special import betainc, betaln, logsumexp
import sys
# levels_mixture, the test the analysis uses, needs no other module of the worktree this file came from

T_MAX = 1e-3                       # alpha_max: the loosest per-read cutoff in use
GL_X, GL_W = np.polynomial.legendre.leggauss(4)


def log_lr(c, n, t):
    """log LR_t(c, n), the target call's statistic at cutoff t (c >= 1); arrays broadcast."""
    c, n, t = (np.asarray(v, dtype=np.float64) for v in (c, n, t))
    with np.errstate(divide="ignore"):
        # log P[Bin(n, t) <= c - 1], from whichever tail is small
        keep = np.where(n * t < c, np.log1p(-betainc(c, n - c + 1, t)), np.log(betainc(n - c + 1, c, 1 - t)))
        return betaln(c, n - c + 1) + keep - np.log(-np.log(t)) - c * np.log(t) - (n - c) * np.log1p(-t)


def mixture_calls(calls: np.ndarray, alpha_read: float, alpha_run: float, k: int = None) -> dict:
    """The target call at one cutoff p0 = alpha_read, in closed form. calls: each read's called entry (-1: none);
    k: the panel's entries (default: stream_replay's). Entry -> first read (1-based) at which log LR >= ln(k / alpha_run)."""
    if k is None:
        from stream_replay import K as k
    p0 = alpha_read
    n = np.arange(1, len(calls) + 1, dtype=np.float64)
    threshold = np.log(k / alpha_run)
    first = {}
    for s in range(k):
        c = np.cumsum(calls == s).astype(np.float64)
        ok = c >= 1
        if not ok.any():
            continue
        cc, nn = c[ok], n[ok]
        tail = betainc(nn - cc + 1, cc, 1 - p0)          # I_{1-p0}(n-c+1, c) = 1 - I_{p0}(c, n-c+1)
        with np.errstate(divide="ignore"):
            log_lr = (betaln(cc, nn - cc + 1) + np.log(tail) - np.log(np.log(1 / p0)) - cc * np.log(p0)
                      - (nn - cc) * np.log1p(-p0))
        hit = np.flatnonzero(log_lr >= threshold)
        if len(hit):
            first[s] = int(np.flatnonzero(ok)[hit[0]]) + 1
    return first


def log_mixture(p_calls, n: int, t_min: float, t_max: float = T_MAX) -> float:
    """log M: LR_t(c_t, n) averaged over t log-uniform on [t_min, t_max]; p_calls are the p values of the entry's
    calls so far (each <= t_max)."""
    p = np.sort(np.clip(np.asarray(p_calls, dtype=np.float64), t_min, t_max))
    if not len(p):
        return -np.inf
    edges, first = np.unique(p, return_index=True)
    counts = np.r_[first[1:], len(p)]                            # calls at p <= edges[k]
    bounds = np.log(np.r_[edges, t_max])
    us, ws, cs = [], [], []
    for k, c in enumerate(counts):
        a, b = bounds[k], bounds[k + 1]
        if b <= a:
            continue
        m = int(np.ceil((b - a) * (c + 1)))
        left = a + (b - a) * np.arange(m) / m
        h = (b - a) / m
        us.append((left[:, None] + h * (GL_X[None, :] + 1) / 2).ravel())
        ws.append(np.tile(h * GL_W / 2, m))
        cs.append(np.full(m * len(GL_X), c))
    if not us:
        return -np.inf
    u, w, c = np.concatenate(us), np.concatenate(ws), np.concatenate(cs)
    return float(logsumexp(log_lr(c, n, np.exp(u)), b=w) - np.log(np.log(t_max / t_min)))


def levels_mixture(cand: np.ndarray, p: np.ndarray, k: int, alpha_run: float, t_min: float,
                   t_max: float = T_MAX) -> dict:
    """(b). cand: each read's called entry (-1: none; a dropped call is -1), p: its read p-value. Entry -> first read
    (1-based) at which M >= k / alpha_run."""
    threshold = np.log(k / alpha_run)
    first = {}
    for s in range(k):
        idx = np.flatnonzero((cand == s) & (p <= t_max))
        for j in range(len(idx)):
            if log_mixture(p[idx[:j + 1]], int(idx[j]) + 1, t_min, t_max) >= threshold:
                first[s] = int(idx[j]) + 1
                break
    return first


def levels_bonferroni(cand: np.ndarray, p: np.ndarray, k: int, alpha_run: float, cutoffs) -> dict:
    """(a). Call when max over the cutoffs of LR_t >= len(cutoffs) k / alpha_run."""
    cutoffs = np.asarray(cutoffs, dtype=np.float64)
    threshold = np.log(len(cutoffs) * k / alpha_run)
    first = {}
    for s in range(k):
        idx = np.flatnonzero((cand == s) & (p <= cutoffs.max()))
        for j in range(len(idx)):
            c = (p[idx[:j + 1]][:, None] <= cutoffs[None, :]).sum(axis=0)
            ok = c >= 1
            if ok.any() and log_lr(c[ok], idx[j] + 1, cutoffs[ok]).max() >= threshold:
                first[s] = int(idx[j]) + 1
                break
    return first


def single_level(cand: np.ndarray, p: np.ndarray, k: int, alpha_run: float, alpha: float) -> dict:
    """The target call at one cutoff, through the same code: (a) with one cutoff."""
    return levels_bonferroni(cand, p, k, alpha_run, [alpha])


def calls_needed(n_reads: int, k: int, alpha_run: float, test, p_call: float) -> int:
    """Fewest calls, all with p = p_call and all at the end of n_reads reads, that make the test call."""
    for c in range(1, 200):
        cand = np.full(n_reads, -1)
        cand[n_reads - c:] = 0
        p = np.ones(n_reads)
        p[n_reads - c:] = p_call
        if 0 in test(cand, p):
            return c
    return -1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=11)
    ap.add_argument("--alpha-run", type=float, default=0.01)
    ap.add_argument("--t-min", type=float, nargs="+", default=[1e-7, 1 / 56.6e6, 1e-8, 2.2250738585072014e-308])
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for n_reads in (1_000, 100_000, 1_000_000, 3_667_480):
        for p_call in (1e-7, 1e-10, 1e-20):
            r = dict(reads=n_reads, p_of_calls=p_call)
            for alpha in (1e-3, 1e-5, 1e-7):
                r[f"single_{alpha:g}"] = calls_needed(n_reads, a.k, a.alpha_run,
                                                  lambda c, p: single_level(c, p, a.k, a.alpha_run, alpha), p_call)
            for t_min in a.t_min:
                r[f"mixture_tmin_{t_min:g}"] = calls_needed(
                    n_reads, a.k, a.alpha_run, lambda c, p: levels_mixture(c, p, a.k, a.alpha_run, t_min), p_call)
            rows.append(r)
            print(r, flush=True)
    with open(a.out / "calls_needed.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
