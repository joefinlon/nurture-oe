"""Local estimate, field-of-view test, time of flight and tallies for solver `mc` (appendix C §C.2.7).

At every collision, before redirection, each class j contributes

    Delta_j = W (alpha_j omega_j / alpha) (1 / 4 pi) L(psi2) P_j(Theta_d) L(psi) S
              exp(-tau_z(z) d / z) r_app^2 / d^2  1[sqrt(x^2 + y^2) <= rho_fov z],   r_app = (L + d) / 2,

tallied in the range bin containing r_app, by class, scattering order (1, 2, >= 3) and polarization
(co: (I + Q)/2, cross: (I - Q)/2 with Q referred to the analyzer). Scalar mode tallies I as co-polarized.

Large-angle-event classes (§C.2.7 rule 5): a contribution's path has nl large-angle events before the
collision plus one if the scattering towards the receiver (angle Theta_d) is large. Classes 0, 1 and
>= 2 are tallied per threshold; class 1 is what `pvc` models, class >= 2 is the wide-angle part.

Backscatter class (McConfig.backscatter_class; Joe, 2026-11-20). The class index j above is the class of the
*last* collision. `pvc` books a return under the class of its near-180 event instead, as an HSRL separates
air from particles by the backscattering event. The second split books each contribution under the class of
its last large-angle event (angle > theta_max): the collision class j where Theta_d itself is large or the
packet has had no large-angle event, otherwise the classes carried in the packet's split Stokes vector Sb
(`transport.redirect`), contribution_j' = sum_j Delta_j evaluated with Sb[j'] in place of S. Both splits
have the same per-bin total.
"""
import numpy as np

from . import geometry as geo
from . import tables as tb
from .transport import apply_matrix

N_ORDERS = 3
N_EVENT_CLASSES = 3          # 0, 1, >= 2 large-angle events


def detector_direction(x):
    """d = -x / |x| and d = |x|."""
    dist = geo.norm(x)
    return -x / dist, dist


def fov_weight(x, rho_fov, receiver):
    """Receiver acceptance of light arriving from x: top hat (rho <= rho_fov z) or Gaussian."""
    rho2 = x[0] ** 2 + x[1] ** 2
    lim2 = (rho_fov * x[2]) ** 2
    if receiver == "gaussian":
        return np.exp(-rho2 / lim2)
    return (rho2 <= lim2).astype(float)


def analyzer(d, pol_angle):
    """Analyzer axis p (x-hat projected perpendicular to d) and the double angle (cos 2eta, sin 2eta) of
    the transmitted polarization direction relative to p, about d (eta = 0 for pol_angle = 0)."""
    p = geo.perpendicular_axis(np.array([1.0, 0.0, 0.0]), d)
    if pol_angle == 0.0:
        return p, None
    a = geo.perpendicular_axis(np.array([np.cos(pol_angle), np.sin(pol_angle), 0.0]), d)
    c = geo.dot(p, a)
    s = geo.dot(geo.cross(p, a), d)
    return p, geo.double_angle(c, s)


def local_estimate(p, med, tabs, layer, rho_fov, receiver, polarized=False, pol_angle=0.0, split=None,
                   touch=None):
    """Contributions of the packets at their current collision.

    split : dict, optional. If given and the packets carry Sb, it receives "co" and "cross" (J', n): the
    contributions with S replaced by Sb[j'], summed over the collision classes (backscatter-class split).
    touch : dict, optional. If given and the packets carry St (T13 tally), it receives "co" and "cross"
    (J, n): the contributions with S replaced by St, i.e. the part carried by paths scattered at least once
    by a wide-lobe class before this collision (the collision's own class is the index j).

    Returns
    -------
    d : (3, n) detector direction (also used by DDIS)
    bin_ : (n,) int  range bin of r_app (-1 or N where outside the grid)
    co, cross : (J, n) contributions (cross is None in scalar mode)
    r_app, dist : (n,)
    theta_d : (n,) scattering angle towards the receiver
    """
    x, u, e = p["x"], p["u"], p["e"]
    d, dist = detector_direction(x)
    r_app = 0.5 * (np.maximum(p["L"], dist) + dist)          # L >= |x| (triangle inequality); clip rounding
    bin_ = np.searchsorted(med.r_half, r_app, side="right") - 1
    cos_t, sin_t, c2, s2, l_out = geo.scattering_plane(u, e, d)
    th = np.arctan2(sin_t, cos_t)
    i, f = tb.interp_index(tabs.theta, th)
    z = x[2]
    base = (p["W"] / (4 * np.pi * med.alpha[layer]) * np.exp(-tb.tau_of_z(med, z) * dist / z)
            * (r_app / dist) ** 2 * fov_weight(x, rho_fov, receiver))
    sig = med.sigma[layer]
    J = sig.shape[1]
    co = np.zeros((J, layer.size))
    cross = np.zeros((J, layer.size)) if polarized else None
    if polarized:
        S = geo.rotate_stokes(p["S"], c2, s2)
        pa, eta = analyzer(d, pol_angle)
        a2c, a2s = geo.analyzer_rotation(l_out, d, pa)
    St = p.get("St") if touch is not None else None
    if St is not None:
        tco = np.zeros((J, layer.size))
        tcx = np.zeros((J, layer.size)) if polarized else None
        if polarized:
            Str = geo.rotate_stokes(St, c2, s2)
    for j in range(J):
        sj = sig[:, j]
        if not np.any(sj > 0):
            continue
        if polarized:
            Pj = tb.lookup(tabs.P, med.types[layer, j], i, f)
            out = geo.rotate_stokes(apply_matrix(Pj, S), a2c, a2s)
            q = out[1] if eta is None else eta[0] * out[1] + eta[1] * out[2]
            co[j] = base * sj * 0.5 * (out[0] + q)
            cross[j] = base * sj * 0.5 * (out[0] - q)
            if St is not None:
                out = geo.rotate_stokes(apply_matrix(Pj, Str), a2c, a2s)
                q = out[1] if eta is None else eta[0] * out[1] + eta[1] * out[2]
                tco[j] = base * sj * 0.5 * (out[0] + q)
                tcx[j] = base * sj * 0.5 * (out[0] - q)
        else:
            co[j] = base * sj * tb.lookup(tabs.P[0], med.types[layer, j], i, f)
    if St is not None:
        if not polarized:
            tco = co * St[0][None, :]
        touch["co"], touch["cross"] = tco, tcx
    if split is not None and "Sb" in p:
        Sb = p["Sb"]
        if polarized:
            Pd = sum(sig[:, j] * tb.lookup(tabs.P, med.types[layer, j], i, f)
                     for j in range(J) if np.any(sig[:, j] > 0))
            bco, bcx = np.zeros((Sb.shape[0], layer.size)), np.zeros((Sb.shape[0], layer.size))
            for jb in range(Sb.shape[0]):
                out = geo.rotate_stokes(apply_matrix(Pd, geo.rotate_stokes(Sb[jb], c2, s2)), a2c, a2s)
                q = out[1] if eta is None else eta[0] * out[1] + eta[1] * out[2]
                bco[jb] = base * 0.5 * (out[0] + q)
                bcx[jb] = base * 0.5 * (out[0] - q)
            split["co"], split["cross"] = bco, bcx
        else:
            split["co"], split["cross"] = co.sum(axis=0)[None, :] * Sb[:, 0], None
    return d, bin_, co, cross, r_app, dist, th


def backscatter_contributions(co, cross, split, nl0, theta_d, theta_max):
    """Contributions (J, n) by backscatter class: the collision class where Theta_d > theta_max or nl0 == 0,
    else the carried split."""
    use = (nl0 > 0) & (theta_d <= theta_max)
    bco = np.where(use[None, :], split["co"], co)
    bcx = None if cross is None else np.where(use[None, :], split["cross"], cross)
    return bco, bcx


def event_class(nl, theta_d, thresholds):
    """Large-angle-event class (T, n), clipped to 0, 1, 2 (>= 2), from the counters nl (T, n) and the
    angle towards the receiver."""
    n = nl + (theta_d[None, :] > np.asarray(thresholds, float)[:, None])
    return np.minimum(n, N_EVENT_CLASSES - 1)


def tally_events(ev, bin_, cls, co, cross):
    """Add contributions to ev (N, J, T, 3, 2) by threshold t and event class cls (T, n)."""
    N, J, T = ev.shape[:3]
    ok = (bin_ >= 0) & (bin_ < N)
    if not ok.any():
        return
    k = bin_[ok]
    flat = ev.reshape(-1)
    base = (k * J)[None, :] + np.arange(J)[:, None]          # (J, m)
    for t in range(T):
        idx = ((base * T + t) * N_EVENT_CLASSES + cls[t, ok][None, :]) * 2
        flat += np.bincount(idx.ravel(), weights=co[:, ok].ravel(), minlength=flat.size)
        if cross is not None:
            flat += np.bincount((idx + 1).ravel(), weights=cross[:, ok].ravel(), minlength=flat.size)


def tally(acc, peak, bin_, order, co, cross):
    """Add contributions to acc (N, J, 3, 2) and track the largest single contribution per bin, peak (N,)."""
    N, J = acc.shape[:2]
    ok = (bin_ >= 0) & (bin_ < N)
    if not ok.any():
        return
    k = bin_[ok]
    o = np.minimum(order[ok], N_ORDERS) - 1
    base = (k * J)[None, :] + np.arange(J)[:, None]          # (J, m)
    idx = (base * N_ORDERS + o[None, :]) * 2
    flat = acc.reshape(-1)
    flat += np.bincount(idx.ravel(), weights=co[:, ok].ravel(), minlength=flat.size)
    total = co[:, ok].sum(axis=0)
    if cross is not None:
        flat += np.bincount((idx + 1).ravel(), weights=cross[:, ok].ravel(), minlength=flat.size)
        total = total + cross[:, ok].sum(axis=0)
    np.maximum.at(peak, k, np.abs(total))
