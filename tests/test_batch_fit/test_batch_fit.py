"""
Tests for pagos.batch_fit, the batched port of MINPACK's lmdif.

The pieces are tested against the properties MINPACK documents for them, and
lmdif as a whole against lmfit (which runs MINPACK through scipy.optimize.leastsq):
it must evaluate the model at the same sequence of points.
"""

import warnings
from collections import defaultdict

import numpy as np
import pytest
import scipy.linalg
from lmfit import Parameters, minimize
from scipy.optimize import leastsq

from pagos.batch_fit import (
    VectorisedWithFallback,
    fdjac2,
    lmdif,
    lmpar,
    qrfac,
    qrsolv,
    to_external,
    to_internal,
)
from pagos.gas import calc_Sc

rng = np.random.default_rng(2026)
NO_BOUNDS = (np.full(3, -np.inf), np.full(3, np.inf))


def random_matrices(N, M, P):
    """Random matrices whose columns differ in size by up to four orders of magnitude."""
    return rng.normal(size=(N, M, P)) * rng.uniform(0.01, 100, size=(N, 1, P))


def householder_q(qr):
    """Q of one problem, from the Householder vectors u that qrfac stores (I - u uᵀ / u[j])."""
    M, P = qr.shape
    Q = np.eye(M)
    for j in range(min(M, P)):
        u = np.zeros(M)
        u[j:] = qr[j:, j]
        if u[j] != 0:
            Q = Q @ (np.eye(M) - np.outer(u, u) / u[j])
    return Q[:, :P]


def r_matrix(qr, rdiag):
    """R from qrfac's output: its upper triangle, with rdiag on the diagonal (as lmdif sets it)."""
    P = qr.shape[2]
    R = np.triu(qr[:, :P, :])
    R[:, np.arange(P), np.arange(P)] = rdiag
    return R


def q_transpose_times(qr, b):
    """First P elements of Qᵀ b, computed as in lmdif (loop 130)."""
    P = qr.shape[2]
    qtb = b.copy()
    for j in range(P):
        u, ujj = qr[:, j:, j], qr[:, j, j]
        s = np.einsum("nm,nm->n", u, qtb[:, j:]) / np.where(ujj == 0, 1, ujj)
        qtb[:, j:] -= u * (s * (ujj != 0))[:, None]
    return qtb[:, :P]


# --- bounds transform -------------------------------------------------------------


def test_bounds_transform_round_trip():
    lower = np.array([4.0, 0.0, -np.inf, -np.inf])
    upper = np.array([30.0, np.inf, 1.0, np.inf])
    p = np.array([[10.0, 1e-4, 0.5, -3.0], [29.9, 5.0, -20.0, 7.0]])
    np.testing.assert_allclose(to_external(to_internal(p, lower, upper), lower, upper), p)


def test_bounds_transform_stays_within_bounds():
    lower = np.array([4.0, 0.0, -np.inf, -np.inf])
    upper = np.array([30.0, np.inf, 1.0, np.inf])
    p = to_external(rng.normal(0, 100, (10000, 4)), lower, upper)
    assert np.all((p >= lower) & (p <= upper))


# --- fdjac2 -----------------------------------------------------------------------


def test_fdjac2_evaluates_where_minpack_does():
    t = np.linspace(0, 4, 8)
    y = 3 * np.exp(-0.7 * t) + 0.4
    x0 = np.array([1.0, 0.0, -2.5])  # the zero tests MINPACK's h = eps fallback

    minpack_calls = []

    def f(x):
        minpack_calls.append(x.copy())
        return x[0] * np.exp(-x[1] * t) + x[2] - y

    with pytest.warns(RuntimeWarning):  # stopping after the first Jacobian
        leastsq(f, x0, epsfcn=1e-10, maxfev=5)
    # calls 0-2 are all at x0 (scipy checks the output, then MINPACK starts);
    # calls 3-5 are the first Jacobian
    minpack_points = np.array(minpack_calls[3:6])

    our_calls = []

    def residuals(p):
        our_calls.append(p[0].copy())
        return p[:, 0:1] * np.exp(-p[:, 1:2] * t) + p[:, 2:3] - y

    r0 = residuals(x0[None])
    fdjac2(residuals, x0[None], r0, *NO_BOUNDS)

    np.testing.assert_array_equal(np.array(our_calls[1:4]), minpack_points)


# --- qrfac ------------------------------------------------------------------------


@pytest.mark.parametrize("M", [8, 4])  # more rows than columns, and square
def test_qrfac_factorises_with_pivoting(M):
    a = random_matrices(300, M, 4)
    a_before = a.copy()
    qr, ipvt, rdiag, acnorm = qrfac(a)

    np.testing.assert_array_equal(a, a_before)
    np.testing.assert_allclose(acnorm, np.linalg.norm(a, axis=1))
    R = r_matrix(qr, rdiag)
    for n in range(len(a)):
        # a P = Q R
        np.testing.assert_allclose(householder_q(qr[n]) @ R[n], a[n][:, ipvt[n]], atol=1e-13 * np.abs(a[n]).max())
        # the same pivots and |diag R| as LAPACK's pivoted QR, which uses the same rule
        _, R_lapack, piv = scipy.linalg.qr(a[n], mode="economic", pivoting=True)
        np.testing.assert_array_equal(ipvt[n], piv)
        np.testing.assert_allclose(np.abs(rdiag[n]), np.abs(np.diag(R_lapack)), rtol=1e-12)
    # MINPACK's guarantee: diagonal elements of nonincreasing magnitude
    assert np.all(np.diff(np.abs(rdiag), axis=1) <= 1e-12 * np.abs(rdiag).max(axis=1, keepdims=True))


def test_qrfac_zero_column_goes_last_with_zero_diagonal():
    a = random_matrices(5, 8, 4)
    a[:, :, 1] = 0
    _, ipvt, rdiag, _ = qrfac(a)
    assert np.all(ipvt[:, -1] == 1)
    assert np.all(rdiag[:, -1] == 0)


# --- qrsolv -----------------------------------------------------------------------


def test_qrsolv_solves_the_damped_problem():
    N, M, P = 300, 8, 4
    a = random_matrices(N, M, P)
    b = rng.normal(size=(N, M))
    D = rng.uniform(0, 10, size=(N, P))
    D[:50, 1] = 0  # D zero in one element
    D[50:100] = 0  # no damping at all
    qr, ipvt, rdiag, _ = qrfac(a)
    R = r_matrix(qr, rdiag)

    x, sdiag, r_out = qrsolv(R, ipvt, D, q_transpose_times(qr, b))

    # the least-squares solution of a x = b, D x = 0
    for n in range(N):
        x_ref = np.linalg.lstsq(np.vstack([a[n], np.diag(D[n])]), np.concatenate([b[n], np.zeros(P)]), rcond=None)[0]
        np.testing.assert_allclose(x[n], x_ref, atol=1e-11 * np.abs(x_ref).max())
    # the upper triangle of r is unchanged
    np.testing.assert_array_equal(np.triu(r_out), R)
    # S, from sdiag and the lower triangle of r: Sᵀ S = Pᵀ (aᵀa + D²) P
    S = np.transpose(np.tril(r_out, -1), (0, 2, 1))
    S[:, np.arange(P), np.arange(P)] = sdiag
    rows = np.arange(N)[:, None]
    aP = a[rows, :, ipvt].transpose(0, 2, 1)
    expected = np.einsum("nmi,nmj->nij", aP, aP) + np.einsum("ni,ij->nij", D[rows, ipvt] ** 2, np.eye(P))
    np.testing.assert_allclose(np.einsum("nki,nkj->nij", S, S), expected, atol=1e-13 * np.abs(expected).max())


def test_qrsolv_exactly_singular_gives_a_least_squares_solution():
    N, M, P = 50, 8, 4
    a = random_matrices(N, M, P)
    a[:, :, 3] = 0
    b = rng.normal(size=(N, M))
    qr, ipvt, rdiag, _ = qrfac(a)

    x, sdiag, _ = qrsolv(r_matrix(qr, rdiag), ipvt, np.zeros((N, P)), q_transpose_times(qr, b))

    assert np.all(sdiag[:, -1] == 0)
    # normal equations aᵀ (a x - b) = 0
    gradient = np.einsum("nmp,nm->np", a, np.einsum("nmp,np->nm", a, x) - b)
    scale = np.einsum("nmp,nm->np", np.abs(a), np.abs(b)).max(axis=1, keepdims=True)
    assert np.all(np.abs(gradient) <= 1e-13 * scale)


# --- lmpar ------------------------------------------------------------------------


def lmpar_scalar(r, ipvt, diag, qtb, delta, par):
    """Literal transliteration of MINPACK's lmpar for one problem, loop by loop (0-based)."""
    n = len(qtb)
    dwarf = np.finfo(float).tiny
    nsing = n
    wa1 = np.zeros(n)
    for j in range(n):  # loop 10
        wa1[j] = qtb[j]
        if r[j, j] == 0 and nsing == n:
            nsing = j
        if nsing < n:
            wa1[j] = 0
    for k in range(nsing):  # loop 40
        j = nsing - k - 1
        wa1[j] = wa1[j] / r[j, j]
        temp = wa1[j]
        for i in range(j):
            wa1[i] = wa1[i] - r[i, j] * temp
    x = np.zeros(n)
    for j in range(n):  # loop 60
        x[ipvt[j]] = wa1[j]
    it = 0
    wa2 = diag * x
    dxnorm = np.linalg.norm(wa2)
    fp = dxnorm - delta
    if fp <= 0.1 * delta:
        return x, 0.0
    parl = 0.0
    if nsing >= n:
        for j in range(n):  # loop 80
            wa1[j] = diag[ipvt[j]] * (wa2[ipvt[j]] / dxnorm)
        for j in range(n):  # loop 110
            s = sum(r[i, j] * wa1[i] for i in range(j))
            wa1[j] = (wa1[j] - s) / r[j, j]
        temp = np.linalg.norm(wa1)
        parl = ((fp / delta) / temp) / temp
    for j in range(n):  # loop 140
        s = sum(r[i, j] * qtb[i] for i in range(j + 1))
        wa1[j] = s / diag[ipvt[j]]
    gnorm = np.linalg.norm(wa1)
    paru = gnorm / delta
    if paru == 0:
        paru = dwarf / min(delta, 0.1)
    par = min(max(par, parl), paru)
    if par == 0:
        par = gnorm / dxnorm
    while True:  # loop 150
        it += 1
        if par == 0:
            par = max(dwarf, 0.001 * paru)
        xs, sdiag, rs = qrsolv(r[None], ipvt[None], (np.sqrt(par) * diag)[None], qtb[None])
        x, sdiag, rs = xs[0], sdiag[0], rs[0]
        wa2 = diag * x
        dxnorm = np.linalg.norm(wa2)
        temp = fp
        fp = dxnorm - delta
        if abs(fp) <= 0.1 * delta or (parl == 0 and fp <= temp and temp < 0) or it == 10:
            return x, par
        for j in range(n):  # loop 180
            wa1[j] = diag[ipvt[j]] * (wa2[ipvt[j]] / dxnorm)
        for j in range(n):  # loop 210
            wa1[j] = wa1[j] / sdiag[j]
            temp = wa1[j]
            for i in range(j + 1, n):
                wa1[i] = wa1[i] - rs[i, j] * temp
        temp = np.linalg.norm(wa1)
        parc = ((fp / delta) / temp) / temp
        if fp > 0:
            parl = max(parl, par)
        if fp < 0:
            paru = min(paru, par)
        par = max(parl, par + parc)


@pytest.fixture(scope="module")
def lmpar_case():
    """Problems with trust regions from 0.001 to 10 times the Gauss-Newton step, some rank deficient."""
    N, M, P = 500, 8, 4
    a = random_matrices(N, M, P)
    a[:50, :, 2] = 0
    b = rng.normal(size=(N, M))
    diag = rng.uniform(0.1, 100, size=(N, P))
    qr, ipvt, rdiag, _ = qrfac(a)
    R, qtb = r_matrix(qr, rdiag), q_transpose_times(qr, b)
    gauss_newton, _ = lmpar(R, ipvt, diag, qtb, np.full(N, 1e300), np.zeros(N))
    delta = np.linalg.norm(diag * gauss_newton, axis=1) * 10 ** rng.uniform(-3, 1, N)
    par0 = np.where(rng.random(N) < 0.3, 0.0, 10 ** rng.uniform(-3, 3, N))
    return a, b, R, ipvt, diag, qtb, delta, par0


def test_lmpar_matches_the_scalar_transliteration(lmpar_case):
    _, _, R, ipvt, diag, qtb, delta, par0 = lmpar_case
    x, par = lmpar(R, ipvt, diag, qtb, delta, par0)
    for n in range(len(x)):
        x_ref, par_ref = lmpar_scalar(R[n], ipvt[n], diag[n], qtb[n], delta[n], par0[n])
        np.testing.assert_allclose(x[n], x_ref, rtol=1e-12, atol=1e-15)
        assert (par[n] == 0) == (par_ref == 0)
        np.testing.assert_allclose(par[n], par_ref, rtol=1e-12)


def test_lmpar_step_fits_the_trust_region(lmpar_case):
    a, b, R, ipvt, diag, qtb, delta, par0 = lmpar_case
    x, par = lmpar(R, ipvt, diag, qtb, delta, par0)
    step_length = np.linalg.norm(diag * x, axis=1)
    # MINPACK's promise: par = 0 and a short enough step, or par > 0 and a step within 10% of delta
    assert np.all(step_length[par == 0] <= 1.1 * delta[par == 0])
    assert np.all(np.abs(step_length - delta)[par > 0] <= 0.1 * delta[par > 0])
    # x is the damped least-squares solution for the par found
    for n in np.flatnonzero(par > 0)[:100]:
        A_aug = np.vstack([a[n], np.diag(np.sqrt(par[n]) * diag[n])])
        x_ref = np.linalg.lstsq(A_aug, np.concatenate([b[n], np.zeros(len(x[n]))]), rcond=None)[0]
        np.testing.assert_allclose(x[n], x_ref, atol=1e-11 * np.abs(x_ref).max())


# --- lmdif ------------------------------------------------------------------------

T_EXP = np.linspace(0, 4, 8)


def exponential_problems(N):
    """y = a exp(-b t) + c with noise; b bounded in [0, 10], c in [0, 2]."""
    true = np.column_stack([rng.uniform(1, 5, N), rng.uniform(0.2, 3, N), rng.uniform(0, 1, N)])
    y = true[:, 0:1] * np.exp(-true[:, 1:2] * T_EXP) + true[:, 2:3] + rng.normal(0, 0.02, (N, len(T_EXP)))
    lower, upper = np.array([-np.inf, 0, 0]), np.array([np.inf, 10, 2])
    return y, np.tile([1.0, 1.0, 0.5], (N, 1)), lower, upper


def test_lmdif_follows_lmfit_point_for_point():
    N = 60
    y, p0, lower, upper = exponential_problems(N)

    ours = defaultdict(list)

    def residuals(p, idx):
        for k, pk in zip(idx, p):
            ours[k].append(pk.copy())
        return p[:, 0:1] * np.exp(-p[:, 1:2] * T_EXP) + p[:, 2:3] - y[idx]

    result = lmdif(residuals, p0, lower, upper)
    assert np.all(result.success)

    for k in range(N):
        lmfit_calls = []

        def f(pars, k=k, calls=lmfit_calls):
            v = np.array([pars["a"].value, pars["b"].value, pars["c"].value])
            calls.append(v)
            return v[0] * np.exp(-v[1] * T_EXP) + v[2] - y[k]

        pars = Parameters()
        for name, value, lo, hi in zip("abc", p0[k], lower, upper):
            pars.add(name, value=value, min=lo, max=hi)
        out = minimize(f, pars)

        # lmfit and scipy evaluate p0 several times before MINPACK starts (keep one), and
        # lmfit evaluates the result once more after MINPACK has finished (drop it)
        while np.array_equal(lmfit_calls[1], lmfit_calls[0]):
            lmfit_calls.pop(0)
        lmfit_points = np.array(lmfit_calls[:-1])

        assert len(ours[k]) == len(lmfit_points) == result.nfev[k]
        # Rounding differs between numpy versions and platforms (scipy's compiled MINPACK
        # can fuse a*b+c on ARM), and the finite-difference Jacobian magnifies it along the
        # path: by about 1.2e-8 with numpy 1.26, 2e-6 on macOS ARM. The evaluation count
        # above is what pins down the algorithm.
        np.testing.assert_allclose(np.array(ours[k]), lmfit_points, rtol=1e-5)
        np.testing.assert_allclose(result.p[k], [out.params[c].value for c in "abc"], rtol=1e-5)


def test_lmdif_nonfinite_initial_residuals_stop_only_that_problem():
    y, p0, lower, upper = exponential_problems(10)
    y[3] = np.nan

    def residuals(p, idx):
        return p[:, 0:1] * np.exp(-p[:, 1:2] * T_EXP) + p[:, 2:3] - y[idx]

    result = lmdif(residuals, p0, lower, upper)
    assert result.info[3] == -1
    assert np.all(np.delete(result.success, 3))


def test_lmdif_rejects_fewer_residuals_than_parameters():
    with pytest.raises(ValueError, match="Fewer residuals"):
        lmdif(lambda p, idx: p[:, :2], np.ones((5, 3)), *NO_BOUNDS)


# --- fallback for models that cannot take arrays ----------------------------------

T_SC, S_SC = np.array([10.0, 12.0, 15.0]), np.array([30.0, 0.0, 35.0])


def test_fallback_not_used_for_a_vectorisable_function():
    f = VectorisedWithFallback(calc_Sc.fast)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = f("He", T_SC, S_SC)
    assert f.vectorised
    np.testing.assert_array_equal(out, calc_Sc.fast("He", T_SC, S_SC))


def test_fallback_for_an_if_on_a_value_warns_once():
    # calc_Sc for SF6 uses __calc_Sc_cubic_T, which has `if S > 0.005:`
    f = VectorisedWithFallback(calc_Sc.fast)
    with pytest.warns(UserWarning, match="one problem at a time") as record:
        out = f("SF6", T_SC, S_SC)
        f("SF6", T_SC, S_SC)
    assert len(record) == 1
    assert not f.vectorised
    np.testing.assert_array_equal(out, [calc_Sc.fast("SF6", t, s) for t, s in zip(T_SC, S_SC)])


def test_fallback_value_error_gives_nan_for_that_problem_only():
    f = VectorisedWithFallback(calc_Sc.fast)
    with pytest.warns(UserWarning):
        out = f("SF6", T_SC, np.array([30.0, -1.0, 35.0]))  # __calc_Sc_cubic_T raises for S < 0
    assert np.isnan(out[1])
    assert np.all(np.isfinite(out[[0, 2]]))


def test_fallback_does_not_hide_a_real_error():
    def buggy(T):
        return undefined_name * T  # noqa: F821

    with pytest.warns(UserWarning), pytest.raises(NameError):
        VectorisedWithFallback(buggy)(T_SC)
