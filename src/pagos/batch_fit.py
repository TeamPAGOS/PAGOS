"""
Batched least-squares fitting: many small, independent fits solved at once.

Throughout, N is the number of problems, P the number of parameters per problem
and M the number of residuals per problem (in PAGOS one problem is one sample in
one Monte Carlo draw, and M is its number of tracers). Parameter arrays have shape
(N, P) and residual arrays (N, M).

NOTE: This module was ENTIRELY written by Claude Opus 5.5. This is, bluntly, because
I lack the skill to re-produce MINPACK and implement the batching. It has proved to
be extremely capable, and tests in test_mc_batched.py show that the results are the
same as the LMFIT library, which PAGOS used to use.
    - Stanley Scott, December 2026
"""

import warnings
from dataclasses import dataclass

import numpy as np


class VectorisedWithFallback:
    """
    Calls a function on arrays, one element per problem; if that raises, warns once
    and from then on calls it one problem at a time, with plain numbers.

    For model functions written like the maths, e.g. with `if S > 0.005:`, which
    cannot take arrays. Arguments that are numpy arrays are split into elements;
    all others (e.g. the gas) are passed unchanged. When calling one problem at a
    time, a ValueError or ArithmeticError (e.g. OverflowError) gives NaN for that
    problem only, as fit_dataframe treats them; any other error is raised.
    """

    def __init__(self, func):
        self.func = func
        self.vectorised = True

    def __call__(self, *args, **kwargs):
        # n is the length of the largest array in the arguments passed to the call
        n = max(len(v) for v in (*args, *kwargs.values()) if isinstance(v, np.ndarray))
        if self.vectorised:
            try:
                return np.broadcast_to(
                    np.asarray(self.func(*args, **kwargs), dtype=float), (n,)
                )
            # any error: arrays fail in many ways (ValueError from `if`, TypeError from
            # math.exp, ...). A real bug is not hidden: the loop below raises it again.
            except Exception as e:  # noqa: BLE001
                self.vectorised = False
                name = getattr(self.func, "__name__", repr(self.func))
                warnings.warn(
                    f"{name} could not be evaluated on arrays ({type(e).__name__}: {e}). "
                    "It is now evaluated one problem at a time, which is slower. To make it "
                    "faster, write it with numpy functions that work on arrays (e.g. np.where "
                    "instead of if on a value).",
                    stacklevel=2,
                )

        def element(v, k):
            return v[k] if isinstance(v, np.ndarray) else v

        out = np.empty(n)
        for k in range(n):
            try:
                out[k] = self.func(
                    *(element(v, k) for v in args),
                    **{key: element(v, k) for key, v in kwargs.items()},
                )
            except (ValueError, ArithmeticError):
                out[k] = np.nan
        return out


def to_external(x: np.ndarray, lower: np.ndarray, upper: np.ndarray) -> np.ndarray:
    """
    Map unbounded internal values x to parameters within [lower, upper].

    Same transforms as lmfit (from MINUIT). lower and upper have shape (P,)
    and may contain -inf and inf for parameters without a bound.
    """
    has_lo, has_hi = np.isfinite(lower), np.isfinite(upper)
    both = has_lo & has_hi
    lo_only = has_lo & ~has_hi
    hi_only = ~has_lo & has_hi

    p = x.copy()
    p[:, both] = (
        lower[both] + (np.sin(x[:, both]) + 1) * (upper[both] - lower[both]) / 2
    )
    p[:, lo_only] = lower[lo_only] - 1 + np.sqrt(x[:, lo_only] ** 2 + 1)
    p[:, hi_only] = upper[hi_only] + 1 - np.sqrt(x[:, hi_only] ** 2 + 1)
    return p


def to_internal(p: np.ndarray, lower: np.ndarray, upper: np.ndarray) -> np.ndarray:
    """Inverse of to_external, for parameters p within [lower, upper]."""
    has_lo, has_hi = np.isfinite(lower), np.isfinite(upper)
    both = has_lo & has_hi
    lo_only = has_lo & ~has_hi
    hi_only = ~has_lo & has_hi

    x = p.copy()
    x[:, both] = np.arcsin(
        2 * (p[:, both] - lower[both]) / (upper[both] - lower[both]) - 1
    )
    x[:, lo_only] = np.sqrt((p[:, lo_only] - lower[lo_only] + 1) ** 2 - 1)
    x[:, hi_only] = np.sqrt((upper[hi_only] - p[:, hi_only] + 1) ** 2 - 1)
    return x


def fdjac2(residuals, x, r, lower, upper, epsfcn=1e-10) -> np.ndarray:
    """
    Forward-difference Jacobian of the residuals with respect to the internal values x.
    Port of MINPACK's fdjac2.

    residuals maps parameters of shape (N, P) to residuals of shape (N, M), and
    r = residuals(to_external(x, lower, upper)) has already been computed.
    Returns J with shape (N, M, P): J[n, m, j] = d r[n, m] / d x[n, j].
    Each column j is one call of residuals on all N problems at once.
    epsfcn is the relative error expected in the residuals; the default 1e-10
    is the value lmfit passes to MINPACK.
    """
    N, M = r.shape
    P = x.shape[1]
    eps = np.sqrt(max(epsfcn, np.finfo(float).eps))
    J = np.empty((N, M, P))
    for j in range(P):
        h = eps * np.abs(x[:, j])
        h[h == 0] = eps
        x_step = x.copy()
        x_step[:, j] += h
        r_step = residuals(to_external(x_step, lower, upper))
        J[:, :, j] = (r_step - r) / h[:, None]
    return J


def qrfac(a):
    """
    QR factorisation with column pivoting, a · P = Q · R, of every problem's matrix.
    Port of MINPACK's qrfac (always pivoting, as lmdif uses it).

    a has shape (N, M, P) and is not changed. Returns, as in MINPACK:
    - qr, shape (N, M, P): above the diagonal, R; on and below it, the vectors u
      of the Householder transformations I - u uᵀ / u[k] that make up Q
    - ipvt, shape (N, P): column j of a · P is column ipvt[j] of a
    - rdiag, shape (N, P): the diagonal of R
    - acnorm, shape (N, P): the norms of the columns of a
    Each problem pivots its own columns, so swaps use per-problem indices.
    """
    a = a.copy()
    N, M, P = a.shape
    n = np.arange(N)
    epsmch = np.finfo(float).eps

    # loop 10: column norms; rdiag holds the norms of the not yet reduced
    # columns, wa the value they were last computed exactly
    acnorm = np.linalg.norm(a, axis=1)
    rdiag = acnorm.copy()
    wa = rdiag.copy()
    ipvt = np.tile(np.arange(P), (N, 1))

    for j in range(min(M, P)):
        # loops 20, 30: swap the remaining column of largest norm into position j
        kmax = j + np.argmax(rdiag[:, j:], axis=1)
        col_j = a[n, :, j].copy()
        a[n, :, j] = a[n, :, kmax]
        a[n, :, kmax] = col_j
        rdiag[n, kmax] = rdiag[:, j]
        wa[n, kmax] = wa[:, j]
        ipvt_j = ipvt[:, j].copy()
        ipvt[:, j] = ipvt[n, kmax]
        ipvt[n, kmax] = ipvt_j

        # label 40: Householder transformation that zeroes column j below the diagonal.
        # Problems where the column is already zero (ok False) skip to label 100.
        ajnorm = np.linalg.norm(a[:, j:, j], axis=1)
        ok = ajnorm != 0
        ajnorm = np.where(a[:, j, j] < 0, -ajnorm, ajnorm)
        a[:, j:, j] /= np.where(ok, ajnorm, 1.0)[:, None]
        a[:, j, j] += ok

        # loop 90: apply the transformation to the remaining columns
        ajj = np.where(ok, a[:, j, j], 1.0)
        for k in range(j + 1, P):
            s = np.einsum("nm,nm->n", a[:, j:, j], a[:, j:, k])
            temp = np.where(ok, s / ajj, 0.0)
            a[:, j:, k] -= temp[:, None] * a[:, j:, j]

            # label 80: update the norm of what remains of column k, and
            # recompute it exactly if the update has lost too much accuracy
            upd = ok & (rdiag[:, k] != 0)
            ratio = np.where(upd, a[:, j, k] / np.where(upd, rdiag[:, k], 1.0), 0.0)
            rdiag[:, k] = np.where(
                upd, rdiag[:, k] * np.sqrt(np.maximum(0.0, 1 - ratio**2)), rdiag[:, k]
            )
            recompute = upd & (
                0.05 * (rdiag[:, k] / np.where(upd, wa[:, k], 1.0)) ** 2 <= epsmch
            )
            rdiag[recompute, k] = np.linalg.norm(a[recompute, j + 1 :, k], axis=1)
            wa[recompute, k] = rdiag[recompute, k]

        # label 100
        rdiag[:, j] = -ajnorm

    return a, ipvt, rdiag, acnorm


def qrsolv(r, ipvt, diag, qtb):
    """
    Least-squares solution x of a · x = b, diag · x = 0 in every problem, given the
    pivoted QR factorisation a · P = Q · R from qrfac. Port of MINPACK's qrsolv.

    r, shape (N, P, P): R in its upper triangle (with the diagonal of R); the lower
    triangle is ignored. ipvt, shape (N, P): from qrfac. diag, shape (N, P): the
    diagonal matrix D. qtb, shape (N, P): the first P elements of Qᵀ · b.
    Returns, as in MINPACK:
    - x, shape (N, P)
    - sdiag, shape (N, P): the diagonal of the upper triangular S with
      Pᵀ (aᵀa + D D) P = Sᵀ S
    - r, a copy with the strict lower triangle replaced by the strict upper
      triangle of S, transposed (the upper triangle is unchanged)
    """
    r = r.copy()
    N, P, _ = r.shape
    n = np.arange(N)

    # loop 20: copy R to the lower triangle, save its diagonal in x, and Qᵀb in wa
    for j in range(P):
        r[:, j:, j] = r[:, j, j:]
    x = np.diagonal(r, axis1=1, axis2=2).copy()
    wa = qtb.copy()
    sdiag = np.zeros((N, P))

    # loop 100: eliminate the diagonal matrix D with Givens rotations
    for j in range(P):
        # prepare the row of D to be eliminated; problems with a zero
        # element of D (act False) skip to label 90
        d_l = diag[n, ipvt[:, j]]
        act = d_l != 0
        sdiag[act, j:] = 0
        sdiag[act, j] = d_l[act]
        qtbpj = np.zeros(N)

        # loop 80: the rotations that eliminate this row of D
        for k in range(j, P):
            rot = act & (sdiag[:, k] != 0)
            rkk, sk = r[:, k, k], sdiag[:, k]
            # labels 40 and 50: two formulas for the rotation, so that no
            # division is by the smaller number
            big = np.abs(rkk) >= np.abs(sk)
            tan = sk / np.where(rot & big, rkk, 1.0)
            cos_a = 0.5 / np.sqrt(0.25 + 0.25 * tan**2)
            cotan = rkk / np.where(rot & ~big, sk, 1.0)
            sin_b = 0.5 / np.sqrt(0.25 + 0.25 * cotan**2)
            # problems that do not rotate get cos = 1, sin = 0: no change
            cos = np.where(rot, np.where(big, cos_a, sin_b * cotan), 1.0)
            sin = np.where(rot, np.where(big, cos_a * tan, sin_b), 0.0)

            # the diagonal element of R and the k-th element of (Qᵀb, 0)
            r[:, k, k] = cos * rkk + sin * sk
            temp = cos * wa[:, k] + sin * qtbpj
            qtbpj = -sin * wa[:, k] + cos * qtbpj
            wa[:, k] = temp

            # loop 60: the rest of column k of the modified R, and of the row of D
            rik, si = r[:, k + 1 :, k].copy(), sdiag[:, k + 1 :].copy()
            r[:, k + 1 :, k] = cos[:, None] * rik + sin[:, None] * si
            sdiag[:, k + 1 :] = -sin[:, None] * rik + cos[:, None] * si

        # label 90: store the diagonal of S and restore that of R
        sdiag[:, j] = r[:, j, j]
        r[:, j, j] = x[:, j]

    # loop 110: if S is singular, solve only up to its first zero diagonal element
    singular = np.logical_or.accumulate(sdiag == 0, axis=1)
    wa[singular] = 0

    # loop 140: back substitution, S z = wa
    for j in range(P - 1, -1, -1):
        s = np.einsum("ni,ni->n", r[:, j + 1 :, j], wa[:, j + 1 :])
        wa[:, j] = np.where(
            singular[:, j],
            0.0,
            (wa[:, j] - s) / np.where(singular[:, j], 1.0, sdiag[:, j]),
        )

    # loop 160: undo the permutation, x = P z
    x = np.empty((N, P))
    x[n[:, None], ipvt] = wa
    return x, sdiag, r


def lmpar(r, ipvt, diag, qtb, delta, par):
    """
    Find the damping par of every problem's Levenberg-Marquardt step. Port of
    MINPACK's lmpar.

    x solves a · x = b, sqrt(par) · diag · x = 0 in the least-squares sense, and
    par is chosen so that either par = 0 and ‖diag · x‖ ≤ 1.1 delta (the undamped
    step is short enough), or par > 0 and ‖diag · x‖ is within 10% of delta
    (the trust region). At most 10 iterations; then par is the best value so far.

    r, ipvt, qtb: as for qrsolv. diag, shape (N, P): the scaling D. delta, shape (N,):
    the trust-region radius. par, shape (N,): initial estimates (not changed).
    Returns x, shape (N, P), and par, shape (N,).
    """
    N, P, _ = r.shape
    n = np.arange(N)
    dwarf = np.finfo(float).tiny
    rdiag = np.diagonal(r, axis1=1, axis2=2)

    def enorm(v):
        return np.linalg.norm(v, axis=1)

    # loops 10-60: the Gauss-Newton direction (par = 0), solving R z = Qᵀb by
    # back substitution, up to the first zero diagonal element of R
    singular = np.logical_or.accumulate(rdiag == 0, axis=1)
    wa1 = np.where(singular, 0.0, qtb)
    for j in range(P - 1, -1, -1):
        wa1[:, j] /= np.where(singular[:, j], 1.0, rdiag[:, j])
        wa1[:, :j] -= r[:, :j, j] * wa1[:, j : j + 1]
    x = np.empty((N, P))
    x[n[:, None], ipvt] = wa1

    # label 70: problems whose Gauss-Newton step is short enough are done, with
    # par = 0 (label 220); the others iterate
    wa2 = diag * x
    dxnorm = enorm(wa2)
    fp = dxnorm - delta
    iterating = fp > 0.1 * delta
    dxnorm_safe = np.where(iterating, dxnorm, 1.0)

    # loops 80-110: lower bound parl of par, from a Newton step; only if R is
    # not singular, otherwise parl = 0
    full_rank = ~singular[:, -1]
    wa1 = diag[n[:, None], ipvt] * (wa2[n[:, None], ipvt] / dxnorm_safe[:, None])
    for j in range(P):
        s = np.einsum("ni,ni->n", r[:, :j, j], wa1[:, :j])
        wa1[:, j] = (wa1[:, j] - s) / np.where(full_rank, rdiag[:, j], 1.0)
    temp = enorm(wa1)
    use_parl = iterating & full_rank
    parl = np.where(
        use_parl,
        ((fp / delta) / np.where(use_parl, temp, 1.0)) / np.where(use_parl, temp, 1.0),
        0.0,
    )

    # loop 140: upper bound paru of par, from the gradient
    for j in range(P):
        wa1[:, j] = (
            np.einsum("ni,ni->n", r[:, : j + 1, j], qtb[:, : j + 1])
            / diag[n, ipvt[:, j]]
        )
    gnorm = enorm(wa1)
    paru = gnorm / delta
    paru = np.where(paru == 0, dwarf / np.minimum(delta, 0.1), paru)

    # start par within [parl, paru]; if that gives 0, use gnorm / dxnorm
    par = np.minimum(np.maximum(par, parl), paru)
    par = np.where(par == 0, gnorm / dxnorm_safe, par)
    par = np.where(iterating, par, 0.0)

    # loop 150: Newton iteration on par, for the problems still iterating
    for it in range(1, 11):
        idx = np.flatnonzero(iterating)
        if idx.size == 0:
            break
        par[idx] = np.where(
            par[idx] == 0, np.maximum(dwarf, 0.001 * paru[idx]), par[idx]
        )

        x_i, sdiag, r_s = qrsolv(
            r[idx], ipvt[idx], np.sqrt(par[idx])[:, None] * diag[idx], qtb[idx]
        )
        x[idx] = x_i
        wa2 = diag[idx] * x_i
        dxn = enorm(wa2)
        fp_old, fp_new = fp[idx], dxn - delta[idx]
        fp[idx] = fp_new

        # label 220 if the step length is within 10% of delta, or if par cannot get
        # any smaller (parl = 0) and the step is short and getting shorter, or after
        # 10 iterations
        stop = (
            (np.abs(fp_new) <= 0.1 * delta[idx])
            | ((parl[idx] == 0) & (fp_new <= fp_old) & (fp_old < 0))
            | (it == 10)
        )
        iterating[idx[stop]] = False

        # loops 180-210: Newton correction parc, using S from qrsolv
        go = ~stop
        g = idx[go]
        if g.size == 0:
            break
        ng = np.arange(g.size)[:, None]
        ipg = ipvt[g]
        wa1 = diag[g][ng, ipg] * (wa2[go][ng, ipg] / dxn[go][:, None])
        sdiag_g, r_g = sdiag[go], r_s[go]
        for j in range(P):
            wa1[:, j] /= sdiag_g[:, j]
            wa1[:, j + 1 :] -= r_g[:, j + 1 :, j] * wa1[:, j : j + 1]
        temp = enorm(wa1)
        parc = ((fp[g] / delta[g]) / temp) / temp

        # narrow the bracket [parl, paru] and take the Newton step
        parl[g] = np.where(fp[g] > 0, np.maximum(parl[g], par[g]), parl[g])
        paru[g] = np.where(fp[g] < 0, np.minimum(paru[g], par[g]), paru[g])
        par[g] = np.maximum(parl[g], par[g] + parc)

    return x, par


@dataclass
class BatchFitResult:
    p: np.ndarray  # fitted parameters, shape (N, P)
    residuals: np.ndarray  # residuals at p, shape (N, M)
    info: np.ndarray  # why each fit stopped, see INFO, shape (N,)
    nfev: np.ndarray  # number of model evaluations of each problem, shape (N,)

    @property
    def success(self) -> np.ndarray:
        """True where a fit converged (info 1-4, as scipy.optimize.leastsq)."""
        return (self.info >= 1) & (self.info <= 4)


# MINPACK's info values (wording from scipy.optimize.leastsq); -1 and -2 are ours
INFO = {
    -2: "The residuals were not finite while computing the Jacobian.",
    -1: "The residuals at the initial guess are not finite.",
    1: "Both actual and predicted relative reductions in the sum of squares are at most ftol.",
    2: "The relative error between two consecutive iterates is at most xtol.",
    3: "Both actual and predicted relative reductions in the sum of squares are at most ftol"
    " and the relative error between two consecutive iterates is at most xtol.",
    4: "The cosine of the angle between the residuals and any column of the Jacobian is at most gtol"
    " in absolute value.",
    5: "Number of calls to function has reached maxfev.",
    6: "ftol is too small. No further reduction in the sum of squares is possible.",
    7: "xtol is too small. No further improvement in the approximate solution x is possible.",
    8: "gtol is too small. The residuals are orthogonal to the columns of the Jacobian to machine precision.",
}


def lmdif(
    residuals,
    p0: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    ftol: float = 1.5e-8,
    xtol: float = 1.5e-8,
    gtol: float = 0.0,
    maxfev: int | None = None,
    epsfcn: float = 1e-10,
    factor: float = 100.0,
) -> BatchFitResult:
    """
    Fit N independent least-squares problems at once with Levenberg-Marquardt.
    Port of MINPACK's lmdif (with mode = 1, i.e. MINPACK's own scaling), with
    lmfit's bounds transform around it. The defaults are the values lmfit uses.

    residuals(p, idx) returns the residuals, shape (len(idx), M), of the problems
    with indices idx for their parameters p, shape (len(idx), P). p0 is the initial
    guess, shape (N, P); lower and upper the bounds, shape (P,), ±inf for none.
    Every problem keeps its own state (trust region, damping, iteration count) and
    stops on its own; only the problems still running are evaluated. maxfev is per
    problem, default 2000 (P + 1) as in lmfit.
    """
    N, P = p0.shape
    if maxfev is None:
        maxfev = 2000 * (P + 1)
    epsmch = np.finfo(float).eps
    n = np.arange(N)

    def enorm(v):
        return np.linalg.norm(v, axis=1)

    def f(x, idx):
        return residuals(to_external(x, lower, upper), idx)

    # initial residuals (before label 30)
    x = to_internal(np.asarray(p0, dtype=float), lower, upper)
    fvec = f(x, n)
    M = fvec.shape[1]
    if M < P:
        raise ValueError(f"Fewer residuals ({M}) than parameters ({P}) per problem.")
    nfev = np.ones(N, dtype=int)
    fnorm = enorm(fvec)
    info = np.where(np.isfinite(fnorm), 0, -1)
    par = np.zeros(N)
    it = np.ones(N, dtype=int)  # MINPACK's iter: counts accepted steps, from 1

    # state carried between iterations (fjac, ipvt, qtf, diag, ... in MINPACK)
    R = np.zeros((N, P, P))  # upper triangle of R, with rdiag on its diagonal
    ipvt = np.tile(np.arange(P), (N, 1))
    qtf = np.zeros((N, P))
    acnorm = np.zeros((N, P))  # column norms of the Jacobian (wa2 in lmdif)
    diag = np.zeros((N, P))
    delta = np.zeros(N)
    xnorm = np.zeros(N)
    gnorm = np.zeros(N)
    need_jac = np.ones(N, dtype=bool)  # True: go to label 30; False: retry at label 200

    while True:
        # label 30: new Jacobian and its QR factorisation, for problems that
        # accepted their last step (or are starting)
        jidx = np.flatnonzero((info == 0) & need_jac)
        if jidx.size:
            fjac = fdjac2(
                lambda p, idx=jidx: residuals(p, idx),
                x[jidx],
                fvec[jidx],
                lower,
                upper,
                epsfcn,
            )
            nfev[jidx] += P
            bad = ~np.all(np.isfinite(fjac), axis=(1, 2))
            info[jidx[bad]] = -2
            jidx, fjac = jidx[~bad], fjac[~bad]

        if jidx.size:
            qr, ipvt[jidx], rdiag, acnorm[jidx] = qrfac(fjac)
            nj = np.arange(jidx.size)

            # loops 50, 70: on the first iteration, scale by the column norms
            # (1 for a zero column), and start the trust region at factor ‖D x‖
            first = it[jidx] == 1
            f_idx = jidx[first]
            diag[f_idx] = np.where(acnorm[f_idx] == 0, 1.0, acnorm[f_idx])
            xnorm[f_idx] = enorm(diag[f_idx] * x[f_idx])
            delta[f_idx] = np.where(xnorm[f_idx] == 0, factor, factor * xnorm[f_idx])

            # loop 130: Qᵀ fvec from the Householder vectors; the first P elements are qtf
            wa4 = fvec[jidx].copy()
            for j in range(P):
                ujj = qr[:, j, j]
                s = np.einsum("nm,nm->n", qr[:, j:, j], wa4[:, j:])
                temp = np.where(ujj != 0, -s / np.where(ujj != 0, ujj, 1.0), 0.0)
                wa4[:, j:] += qr[:, j:, j] * temp[:, None]
            qtf[jidx] = wa4[:, :P]
            Rj = np.triu(qr[:, :P, :])
            Rj[:, np.arange(P), np.arange(P)] = rdiag
            R[jidx] = Rj

            # loop 160: gnorm, the largest |cosine| between fvec and the Jacobian's columns
            fn = fnorm[jidx]
            g = np.zeros(jidx.size)
            for j in range(P):
                acl = acnorm[jidx][nj, ipvt[jidx][:, j]]
                s = np.einsum(
                    "ni,ni->n",
                    Rj[:, : j + 1, j],
                    qtf[jidx][:, : j + 1] / np.where(fn == 0, 1.0, fn)[:, None],
                )
                g = np.maximum(
                    g, np.where(acl != 0, np.abs(s / np.where(acl != 0, acl, 1.0)), 0.0)
                )
            gnorm[jidx] = np.where(fn == 0, 0.0, g)

            # label 170: test for convergence of the gradient norm
            info[jidx[gnorm[jidx] <= gtol]] = 4

            # loop 180: rescale (D is the largest column norm seen so far)
            diag[jidx] = np.maximum(diag[jidx], acnorm[jidx])
            need_jac[jidx] = False

        # label 200: one trial step for every running problem
        idx = np.flatnonzero(info == 0)
        if idx.size == 0:
            break
        ni = np.arange(idx.size)
        Ri, Di, deltai, fnormi = R[idx], diag[idx], delta[idx], fnorm[idx]

        # the Levenberg-Marquardt step for the current trust region
        step, par[idx] = lmpar(Ri, ipvt[idx], Di, qtf[idx], deltai, par[idx])
        step = -step
        x_new = x[idx] + step
        pnorm = enorm(Di * step)
        deltai = np.where(it[idx] == 1, np.minimum(deltai, pnorm), deltai)

        fvec_new = f(x_new, idx)
        nfev[idx] += 1
        fnorm1 = enorm(fvec_new)

        # the actual reduction of the sum of squares; -1 if the norm grew more than
        # 10-fold (or is NaN: then every comparison is False and the step is rejected)
        actred = np.where(0.1 * fnorm1 < fnormi, 1 - (fnorm1 / fnormi) ** 2, -1.0)

        # loop 230: the reduction the linear model predicted, and the directional derivative
        wa3 = np.einsum("nij,nj->ni", Ri, step[ni[:, None], ipvt[idx]])
        temp1 = enorm(wa3) / fnormi
        temp2 = (np.sqrt(par[idx]) * pnorm) / fnormi
        prered = temp1**2 + temp2**2 / 0.5
        dirder = -(temp1**2 + temp2**2)
        ratio = np.where(prered != 0, actred / np.where(prered != 0, prered, 1.0), 0.0)

        # labels 240-260: update the trust region from the ratio of actual to predicted reduction
        shrink = ratio <= 0.25
        temp = np.where(actred >= 0, 0.5, 0.5 * dirder / (dirder + 0.5 * actred))
        temp = np.where((0.1 * fnorm1 >= fnormi) | (temp < 0.1), 0.1, temp)
        grow = ~shrink & ((par[idx] == 0) | (ratio >= 0.75))
        deltai = np.where(
            shrink,
            temp * np.minimum(deltai, pnorm / 0.1),
            np.where(grow, pnorm / 0.5, deltai),
        )
        par[idx] = np.where(
            shrink, par[idx] / temp, np.where(grow, 0.5 * par[idx], par[idx])
        )
        delta[idx] = deltai

        # loops 270, 280: accept the step if it achieved at least 1e-4 of the predicted reduction
        acc = ratio >= 1e-4
        a_idx = idx[acc]
        x[a_idx] = x_new[acc]
        fvec[a_idx] = fvec_new[acc]
        xnorm[a_idx] = enorm(diag[a_idx] * x[a_idx])
        fnorm[a_idx] = fnorm1[acc]
        it[a_idx] += 1

        # label 290: tests for convergence (info 1-3) ...
        small_red = (np.abs(actred) <= ftol) & (prered <= ftol) & (0.5 * ratio <= 1)
        small_delta = deltai <= xtol * xnorm[idx]
        new_info = np.where(
            small_red & small_delta,
            3,
            np.where(small_delta, 2, np.where(small_red, 1, 0)),
        )
        # ... and for termination with tolerances too small (info 5-8)
        tests = [
            (nfev[idx] >= maxfev, 5),
            ((np.abs(actred) <= epsmch) & (prered <= epsmch) & (0.5 * ratio <= 1), 6),
            (deltai <= epsmch * xnorm[idx], 7),
            (gnorm[idx] <= epsmch, 8),
        ]
        for (
            cond,
            value,
        ) in tests:  # in MINPACK's order: a later test overwrites an earlier one
            new_info = np.where(
                (new_info == 0) | (new_info >= 5),
                np.where(cond, value, new_info),
                new_info,
            )
        info[idx] = new_info

        # accepted: new Jacobian (label 30); rejected: new trial step (label 200)
        need_jac[a_idx] = True

    return BatchFitResult(to_external(x, lower, upper), fvec, info, nfev)
