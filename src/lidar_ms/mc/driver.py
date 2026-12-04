"""Solver `mc` driver: batches, seeds, statistics and assembly of `Returns` (appendix C §C.2.7, §C.3.5).

Each batch has its own `SeedSequence.spawn` child, so batches are independent and reproducible on any
number of workers. Within a batch, packets run in chunks to extinction, one generation (scattering
event) at a time, with dead packets compacted away each generation. Standard errors come from the
batch means.
"""
from __future__ import annotations

import warnings
from concurrent.futures import ProcessPoolExecutor
from typing import NamedTuple

import numpy as np

from .. import grid
from ..schema import Instrument, McConfig, PhaseTables
from . import tables as tb
from . import transport as tr
from .estimator import (N_EVENT_CLASSES, N_ORDERS, backscatter_contributions, event_class, local_estimate, tally,
                        tally_events)

BETA_TABLE_TOL = 1e-3          # relative mismatch of beta and alpha omega P11(pi) / 4 pi that warns


class Tables(NamedTuple):
    theta: np.ndarray            # (A,)
    P: np.ndarray                # (6, T, A)
    theta_of_u: np.ndarray       # (T, U)
    ddis_p: np.ndarray           # (A,)
    ddis_theta_of_u: np.ndarray  # (U,)


def build_tables(phase: PhaseTables, types_used) -> Tables:
    P = tb.elements(phase)
    env, env_icdf = tb.ddis_envelope(phase.theta, phase.P11, types_used)
    return Tables(phase.theta, P, tb.inverse_cdf(phase.theta, phase.P11), env, env_icdf)


def run_chunk(n, med, tabs, inst, mc: McConfig, rng, acc, peak, pol_angle=0.0, record=None, events=None,
              thresholds=(), backscatter=None, touched=None):
    """Transport n packets to extinction, adding their local estimates to acc (N, J, 3, 2) and peak (N,).

    events : (N, J, T, 3, 2), optional; receives the contributions by large-angle-event class (0, 1, >= 2)
    for each of the T angles in `thresholds` (§C.2.7 rule 5).
    backscatter : (N, J, 1, 3, 2), optional; receives the contributions by backscatter class (the class of
    the last large-angle event at thresholds[0]) and event class at thresholds[0]. Needs thresholds.
    touched : (N, J, 3, 2), optional (T13); receives the contributions of paths scattered at least once by a
    class in mc.wide_classes before the collision, by collision class, order and polarization.
    `record`, if a list, receives one dict per generation (order, bin, r_app, dist, layer, contribution
    total, event class): a test hook, off in production.
    """
    pol = mc.polarized
    thresholds = np.asarray(thresholds, float)
    split = {} if backscatter is not None else None
    if split is not None and not thresholds.size:
        raise ValueError("the backscatter-class tally needs the large-angle thresholds")
    p = tr.launch(n, inst.rho_tr, rng, polarized=pol, pol_angle=pol_angle, n_thresholds=thresholds.size,
                  n_classes=med.sigma.shape[1] if split is not None else 0, touch=touched is not None)
    touch = {} if touched is not None else None
    sink = np.zeros(acc.shape[0]) if touched is not None else None
    while p["W"].size:
        p = tr.move(p, med, rng)
        if not p["W"].size:
            break
        layer = tb.layer_of_z(med, p["x"][2])
        alive = med.sigma[layer].sum(axis=1) > 0
        if not alive.all():
            p = tr.compact(p, alive)
            layer = layer[alive]
            if not p["W"].size:
                break
        d, bin_, co, cross, r_app, dist, th_d = local_estimate(p, med, tabs, layer, inst.rho_fov, inst.receiver,
                                                               polarized=pol, pol_angle=pol_angle, split=split,
                                                               touch=touch)
        tally(acc, peak, bin_, p["order"], co, cross)
        if touch is not None:
            tally(touched, sink, bin_, p["order"], touch["co"], touch["cross"])
        cls = event_class(p["nl"], th_d, thresholds) if thresholds.size else None
        if events is not None and cls is not None:
            tally_events(events, bin_, cls, co, cross)
        if split is not None:
            bco, bcx = backscatter_contributions(co, cross, split, p["nl"][0], th_d, thresholds[0])
            tally_events(backscatter, bin_, cls[:1], bco, bcx)
        if record is not None:
            record.append(dict(order=p["order"].copy(), bin=bin_, r_app=r_app, dist=dist, layer=layer,
                               total=co.sum(axis=0) + (0 if cross is None else cross.sum(axis=0)),
                               event_class=cls))
        p, _ = tr.redirect(p, med, tabs, layer, d, mc.epsilon_ddis, rng, polarized=pol, thresholds=thresholds,
                           wide=mc.wide_classes)
        p = tr.roulette(p, mc.w_roulette, rng)
        p = tr.compact(p, (p["order"] < mc.max_order) & (p["W"] > 0))


def run_batch(args):
    """One batch: (n_photons, seed sequence, med, tabs, inst, mc, pol_angle, thresholds) ->
    (acc, peak, events, backscatter, touched); backscatter is None unless mc.backscatter_class, touched is
    None unless mc.wide_classes."""
    n, seed, med, tabs, inst, mc, pol_angle, thresholds = args
    rng = np.random.Generator(np.random.PCG64(seed))
    N, J = med.sigma.shape[0] - 1, med.sigma.shape[1]
    acc = np.zeros((N, J, N_ORDERS, 2))
    peak = np.zeros(N)
    events = np.zeros((N, J, len(thresholds), N_EVENT_CLASSES, 2))
    bk = np.zeros((N, J, 1, N_EVENT_CLASSES, 2)) if mc.backscatter_class else None
    tc = np.zeros((N, J, N_ORDERS, 2)) if mc.wide_classes else None
    done = 0
    while done < n:
        m = min(mc.chunk, n - done)
        run_chunk(m, med, tabs, inst, mc, rng, acc, peak, pol_angle=pol_angle, events=events,
                  thresholds=thresholds, backscatter=bk, touched=tc)
        done += m
    return acc, peak, events, (None if bk is None else bk[:, :, 0]), tc


def batch_sizes(n_photons, n_batches):
    base, extra = divmod(int(n_photons), int(n_batches))
    return [base + (1 if b < extra else 0) for b in range(int(n_batches))]


def run_profile(r, alpha, omega, a_eq, kinds, phase: PhaseTables, instrument: Instrument, mc: McConfig,
                theta_max, beta=None, pol_angle=0.0):
    """Monte Carlo for one profile.

    Parameters
    ----------
    r : (N,) bin centres; alpha, omega, a_eq, beta : (N, J)
    pol_angle : float
        Transmitted polarization angle from x-hat [rad]; co- and cross-polarized are referred to it.
        A test hook (P3); 0 in production.

    Returns
    -------
    dict with
      beta : (N, J, 3, 2) apparent backscatter by class, order (1, 2, >=3), polarization (co, cross)
      batches : (n_batches, N, J, 3, 2) the same per batch
      se : (N, J, 3, 2) batch-mean standard errors
      spike : (N,) largest single contribution / bin total
      thresholds : (2,) large-angle thresholds: theta_max and McConfig.theta_wide_check
      events : (N, J, 2, 3, 2) apparent backscatter by threshold, large-angle-event class (0, 1, >= 2)
          and polarization (§C.2.7 rule 5)
      events_batches : (n_batches, N, J, 2, 3, 2) the same per batch
      peak_raw, total_raw : (N,) largest single contribution and sum of contributions (unscaled), so that
          runs with different seeds can be pooled
      backscatter, backscatter_batches : (N, J, 3, 2) and per batch, only if mc.backscatter_class: apparent
          backscatter by backscatter class (class of the last large-angle event at theta_max), event class
          (0, 1, >= 2) at theta_max and polarization; summed over classes it equals beta summed over orders
      touched, touched_batches : (N, J, 3, 2) and per batch, only if mc.wide_classes (T13): the part of beta
          carried by paths scattered at least once by a class in mc.wide_classes before the backscattering
          collision; beta - touched is the narrow-only part. The collision's own class is the index j.
    """
    r = np.asarray(r, dtype=float)
    N, J = alpha.shape
    if mc.wide_classes and max(mc.wide_classes) >= J:
        raise ValueError(f"McConfig.wide_classes {mc.wide_classes} names a class index >= J = {J}")
    tb.check_lobe_resolution(phase.theta, alpha, a_eq, kinds, instrument.wavelength, theta_max)
    if phase.type_index.shape != (N, J):
        raise ValueError(f"PhaseTables.type_index has shape {phase.type_index.shape}, expected {(N, J)}")
    if beta is not None:
        bt = tb.backscatter_from_tables(alpha, omega, phase)
        bad = (alpha > 0) & (np.abs(beta - bt) > BETA_TABLE_TOL * np.maximum(bt, 1e-300))
        if bad.any():
            warnings.warn("OpticalProfile.beta differs from alpha omega P11(pi) / 4 pi of the PhaseTables by more "
                          f"than {BETA_TABLE_TOL:g} in {int(bad.sum())} bin-class entries; the Monte Carlo uses the "
                          "tables", stacklevel=3)
    r_half = grid.half_levels(r[None])[0]
    dr = grid.bin_widths(r[None])[0]
    med = tb.build_medium(r_half, alpha, omega, phase.type_index)
    used = phase.type_index[(alpha * omega) > 0]
    tabs = build_tables(phase, used if used.size else phase.type_index.ravel())
    seeds = np.random.SeedSequence(mc.seed).spawn(mc.n_batches)
    sizes = batch_sizes(mc.n_photons, mc.n_batches)
    thresholds = np.array([theta_max, mc.theta_wide_check], float)
    args = [(n, s, med, tabs, instrument, mc, pol_angle, thresholds) for n, s in zip(sizes, seeds)]
    if mc.workers > 1:
        with ProcessPoolExecutor(max_workers=mc.workers) as ex:
            res = list(ex.map(run_batch, args))
    else:
        res = [run_batch(a) for a in args]
    scale = instrument.kappa / dr[:, None, None, None]
    batches = np.stack([acc * scale / n for (acc, _, _, _, _), n in zip(res, sizes)])
    ev_batches = np.stack([ev * scale[..., None] / n for (_, _, ev, _, _), n in zip(res, sizes)])
    w = np.asarray(sizes, float) / np.sum(sizes)
    beta = np.tensordot(w, batches, axes=1)
    se = batches.std(axis=0, ddof=1) / np.sqrt(len(sizes))
    total = sum(acc.sum(axis=(1, 2, 3)) for acc, _, _, _, _ in res)
    peak = np.max([pk for _, pk, _, _, _ in res], axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        spike = np.where(total > 0, peak / total, 0.0)
    out = dict(beta=beta, batches=batches, se=se, spike=spike, thresholds=thresholds, peak_raw=peak, total_raw=total,
               events=np.tensordot(w, ev_batches, axes=1), events_batches=ev_batches)
    if mc.backscatter_class:
        bk_batches = np.stack([bk * scale / n for (_, _, _, bk, _), n in zip(res, sizes)])
        out.update(backscatter=np.tensordot(w, bk_batches, axes=1), backscatter_batches=bk_batches)
    if mc.wide_classes:
        t_batches = np.stack([tc * scale / n for (_, _, _, _, tc), n in zip(res, sizes)])
        out.update(touched=np.tensordot(w, t_batches, axes=1), touched_batches=t_batches)
    return out


def simulate_mc(r, optics, instrument, config, phase):
    """Solver `mc` for P profiles sharing one PhaseTables; returns the dict `forward.assemble` expects
    plus beta_order and standard errors, bin-major (N, J, P)."""
    if phase is None:
        raise ValueError("solver 'mc' needs PhaseTables (argument `phase`)")
    if not isinstance(phase, PhaseTables):
        raise TypeError("phase must be a PhaseTables")
    if config.n_out is not None and int(config.n_out) > r.shape[1]:
        raise ValueError("solver 'mc' tallies on the input grid only; n_out must be None or <= N")
    if optics.is_complex:
        raise ValueError("solver 'mc' takes real inputs (no jvp)")
    mc = config.mc
    P, N, J = optics.shape
    outs = [run_profile(r[b], optics.alpha[b], optics.omega[b], optics.a_eq[b], optics.kinds, phase, instrument,
                        mc, config.theta_max, beta=optics.beta[b]) for b in range(P)]
    beta = np.stack([o["beta"] for o in outs], axis=-1)          # (N, J, 3, 2, P)
    se = np.stack([np.std(o["batches"].sum(axis=3), axis=0, ddof=1) / np.sqrt(mc.n_batches) for o in outs],
                  axis=-1)                                        # (N, J, 2, P)
    spike = np.stack([o["spike"] for o in outs], axis=-1)        # (N, P)
    wide = np.stack([o["events"][:, :, 0, 2:].sum(axis=(2, 3)) for o in outs], axis=-1)   # (N, J, P) at theta_max
    return dict(beta_par=beta[:, :, :, 0].sum(axis=2), beta_perp=beta[:, :, :, 1].sum(axis=2),
                beta_ss=beta[:, :, 0].sum(axis=2), beta_order=beta.sum(axis=3), beta_wide=wide,
                stderr_par=se[:, :, 0], stderr_perp=se[:, :, 1], spike=spike)
