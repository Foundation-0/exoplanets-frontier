"""Dip shape, star images and straight-line ephemeris. numpy and scipy only."""
import numpy as np
from scipy.optimize import least_squares

PIX_SUB = (np.arange(3) - 1) / 3


def trapezoid(h, width, ingress, exptime_h):
    """Unit-depth dip averaged over the exposure. h = hours from mid-dip; width = first to last contact."""
    s = (np.arange(9) - 4) / 9 * exptime_h
    return np.clip((width / 2 - np.abs(np.asarray(h)[:, None] + s)) / ingress, 0, 1).mean(1)


def moffat(shape, x, y, p):
    """Unit-sum elliptical star image at (x, y). p = log widths a and b, angle, log(beta - 1)."""
    a, b, th, be = np.exp(p[0]), np.exp(p[1]), p[2], 1 + np.exp(p[3])
    gy, gx = np.mgrid[:shape[0], :shape[1]]
    out = np.zeros(shape)
    for dx in PIX_SUB:
        for dy in PIX_SUB:
            u, v = gx + dx - x, gy + dy - y
            r = ((u * np.cos(th) + v * np.sin(th)) / a) ** 2 + ((-u * np.sin(th) + v * np.cos(th)) / b) ** 2
            out += (1 + r) ** -be
    return out * (be - 1) / (np.pi * a * b) / 9


def plane(shape):
    gy, gx = np.mgrid[:shape[0], :shape[1]]
    return np.stack([np.ones(shape), gx - shape[1] / 2, gy - shape[0] / 2])


def scene(shape, xy, rel, p, shift):
    """Sum of star images with fluxes `rel`; same as adding up moffat() star by star, but all at once."""
    a, b, th, be = np.exp(p[0]), np.exp(p[1]), p[2], 1 + np.exp(p[3])
    gy, gx = np.mgrid[:shape[0], :shape[1]]
    dy, dx = np.meshgrid(PIX_SUB, PIX_SUB)
    u = gx - (np.asarray(xy)[:, 0] + shift[0])[:, None, None, None] + dx.ravel()[:, None, None]
    v = gy - (np.asarray(xy)[:, 1] + shift[1])[:, None, None, None] + dy.ravel()[:, None, None]
    r = ((u * np.cos(th) + v * np.sin(th)) / a) ** 2 + ((-u * np.sin(th) + v * np.cos(th)) / b) ** 2
    return np.einsum("s,skij->ij", rel, np.exp(-be * np.log1p(r))) * (be - 1) / (np.pi * a * b) / 9


def linear(A, y, s):
    """Weighted least squares; returns coefficients, covariance, residual chi2."""
    W = A / s[:, None]
    cov = np.linalg.inv(W.T @ W)
    c = cov @ (W.T @ (y / s))
    return c, cov, float((((y - A @ c) / s) ** 2).sum())


def fit_scene(img, err, xy, rel, free, model_err=0.03):
    """Star-image shape, common shift and fluxes in the direct image. Star 0 is the target. Fluxes of the others are held to
    Gaia's within 15%, or within a factor of a few where `free` is set. Returns shape, shift, and the image of all other stars.

    Weights come from the data and stay fixed: if they followed the model, a fit could lower chi2 by putting light where it
    fits worst."""
    P = plane(img.shape).reshape(3, -1)
    s = np.sqrt(err ** 2 + (model_err * np.maximum(img - np.median(img), 0)) ** 2).ravel()
    big = np.where((rel > 0.02) | free)[0][1:]
    small = np.setdiff1d(np.arange(1, len(rel)), big)
    prior = np.where(free[big], 3, 0.15) * rel[big]

    def parts(q):
        col = [moffat(img.shape, *(xy[i] + q[:2]), q[2:]).ravel() for i in np.r_[0, big]]
        rest = scene(img.shape, xy[small], rel[small], q[2:], q[:2]).ravel() if len(small) else 0
        return np.array(col), rest

    def solve(q, full=False):
        col, rest = parts(q)
        # fluxes relative to the target are linear once the target's flux is known, so iterate that one number
        f = solve.flux
        for _ in range(3):
            A = np.column_stack([col[0] + rest, *col[1:], P.T]) / s[:, None]
            B = np.zeros((len(big), A.shape[1]))
            B[np.arange(len(big)), 1 + np.arange(len(big))] = 1 / (prior * f)
            y = np.r_[img.ravel() / s, rel[big] / prior]
            M = np.vstack([A, B])
            c = np.linalg.lstsq(M, y, rcond=None)[0]
            f = max(c[0], 1e-3)
        if full:
            return c[0], (c[0] * rest + c[1:1 + len(big)] @ col[1:] + c[1 + len(big):] @ P).reshape(img.shape)
        return y - M @ c

    solve.flux = 2 * float(img.max())                      # constant start, so the function has no memory
    best = min((least_squares(solve, [0, 0, 0.3, 0.2, th, 0.8], x_scale=[.1, .1, .1, .1, .3, .3],
                              bounds=([-1.5, -1.5, -1.5, -1.5, -4, -2], [1.5, 1.5, 1.5, 1.5, 4, 3]))
                for th in (-0.8, 0.8)), key=lambda r: r.cost)
    flux, others = solve(best.x, True)
    return best.x[:2], best.x[2:], float(flux), others


def fit_point(img, err, p, start, use):
    """Free position of one star image, on the pixels `use`. Returns x, y, covariance, flux, chi2 per degree of freedom."""
    s = err[use]

    def solve(q, full=False):
        m = moffat(img.shape, q[0], q[1], p)[use]
        c, _, _ = linear(np.column_stack([m, np.ones(m.size)]), img[use], s)
        return c if full else (img[use] - c[0] * m - c[1]) / s

    best = min((least_squares(solve, np.add(start, d), x_scale=0.1) for d in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))), key=lambda r: r.cost)
    c2 = 2 * best.cost / (use.sum() - 4)
    return best.x, np.linalg.inv(best.jac.T @ best.jac) * max(1, c2), solve(best.x, True)[0], c2


def twin_offset(direct, others, lost, lerr, p, start):
    """Where the lost light comes from, relative to the target: both images fitted in the same way. Pixels."""
    gy, gx = np.mgrid[:lost.shape[0], :lost.shape[1]]
    use = np.hypot(gx - start[0], gy - start[1]) < 3.5
    w = np.full(lost.shape, np.median(lerr[use]))           # equal weights, the same for both images
    me, _, f0, _ = fit_point(direct - others, w, p, start, use)
    at, _, f1, _ = fit_point(lost, w, p, start, use)
    # error: noise of the lost light plus what the star image itself leaves behind, scaled to this dip
    left = (direct - others) * f1 / f0
    res = (lost - left)[use]
    c2 = float((((res - res.mean()) / lerr[use]) ** 2).sum() / (use.sum() - 4))
    h = 0.02
    J = np.column_stack([(moffat(lost.shape, at[0] + h * (i == 0), at[1] + h * (i == 1), p) - moffat(lost.shape, *at, p))[use] / h * f1 for i in (0, 1)]
                        + [moffat(lost.shape, *at, p)[use], np.ones(use.sum())])
    G = np.linalg.inv(J.T @ J) @ J.T
    return at - me, (G @ np.diag(lerr[use] ** 2) @ G.T)[:2, :2] * max(1, c2), f1 / f0, c2


def red_noise(res, dt_h, scale_h=1.0):
    """How much larger the scatter of 1-hour means is than white noise predicts. Never below 1."""
    k = max(int(round(scale_h / dt_h)), 1)
    n = len(res) // k
    if k < 2 or n < 6:
        return 1.0
    return max(1.0, float(res[:n * k].reshape(n, k).mean(1).std(ddof=1) / (res.std(ddof=1) / np.sqrt(k))))


class Ephemeris:
    """t = t0 + n P by weighted least squares, with the covariance scaled up when the times scatter too much."""

    def __init__(self, n, t, s):
        n, t, s = (np.asarray(a, float) for a in (n, t, s))
        self.nref, self.tref = round(float(np.average(n, weights=s ** -2))), float(t[0])
        c, cov, chi2 = linear(np.column_stack([np.ones(len(n)), n - self.nref]), t - self.tref, s)
        self.chi2, self.dof = chi2, len(n) - 2
        self.inflate = np.sqrt(max(1.0, chi2 / self.dof)) if self.dof > 0 else 1.0
        self.t0, self.p, self.cov = c[0] + self.tref, c[1], cov * self.inflate ** 2

    def __call__(self, n):
        d = np.asarray(n, float) - self.nref
        return self.t0 + d * self.p, np.sqrt(self.cov[0, 0] + 2 * d * self.cov[0, 1] + d ** 2 * self.cov[1, 1])
