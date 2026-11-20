"""P5 (appendix C §C.2.7, normative, added 2026-11-16): composition of the polarized kernels of solver `mc`.

Along prescribed non-coplanar paths of orders 3, 4 and 5, the Stokes vector produced by the Monte Carlo's
own rotation (`geometry.scattering_plane`, `rotate_stokes`), phase-matrix (`transport.apply_matrix`) and
analyzer (`geometry.analyzer_rotation`) kernels equals an independent Jones-vector product for one Mie
sphere, with the amplitudes S1, S2 evaluated at the exact scattering angles (no tables), to 1e-10.

The Jones side uses the amplitude-matrix step of `jones_double._scatter` (Bohren & Huffman 1983, §3.2:
E' = S2 (E . l_in) l_out + S1 (E . n) n) and the Stokes parameters of Bohren & Huffman (Eq. 2.84) in the
analyzer frame (p, q = d x p): I = |Ep|^2 + |Eq|^2, Q = |Ep|^2 - |Eq|^2, U = 2 Re(Ep Eq*), V = -2 Im(Ep Eq*).

For spheres P33 = P44, so a swap of the two cannot show in the path test. The table test sends six
distinct constant elements through the production table path (PhaseTables -> build_tables -> lookup and
transport.mixture -> apply_matrix) and checks that each lands in its slot of the Mueller matrix.
"""
import numpy as np
import pytest

import mie_fixture as mf
from jones_double import _scatter
from lidar_ms import PhaseTables
from lidar_ms.mc import driver as dv
from lidar_ms.mc import geometry as geo
from lidar_ms.mc import tables as tb
from lidar_ms.mc import transport as tr

X_HAT = np.array([1.0, 0.0, 0.0])
Z_HAT = np.array([0.0, 0.0, 1.0])
TOL = 1e-10


def sphere(a_eq=2.5e-6, wavelength=532e-9):
    """Exact amplitude function mu -> (S1, S2) of one water sphere (raw, unnormalized)."""
    a, b = mf.coefficients(mf.M_WATER_532, [2 * np.pi / wavelength * a_eq])

    def amp(mu):
        mu = np.atleast_1d(np.asarray(mu, dtype=float))
        s1, s2 = mf.amplitudes(a, b, mu)
        return s1[0], s2[0]
    return amp


def elements_from_amplitudes(s1, s2):
    """(6, n) P11, P12, P22, P33, P34, P44 of a sphere, in the convention of `mie_fixture`."""
    p11 = 0.5 * (np.abs(s1) ** 2 + np.abs(s2) ** 2)
    p33 = np.real(s2 * np.conj(s1))
    return np.stack([p11, 0.5 * (np.abs(s2) ** 2 - np.abs(s1) ** 2), p11, p33, np.imag(s2 * np.conj(s1)), p33])


def random_path(rng, order):
    """Directions u_1 ... u_{order-1} after launch along z, then the direction d to the receiver.
    Scattering angles stay away from 0 and pi so that every scattering plane is defined."""
    dirs = [Z_HAT]
    while len(dirs) < order + 1:
        v = geo.normalize(rng.normal(size=3)[:, None])[:, 0]
        mu = float(np.dot(dirs[-1], v))
        if abs(mu) < 0.995:
            dirs.append(v)
    return np.array(dirs)                                   # (order + 1, 3); last row is d


def mc_chain(dirs, amp):
    """Stokes vector in the analyzer frame after the path, built from the Monte Carlo kernels."""
    u = dirs[0][:, None]
    e = geo.perpendicular_axis(X_HAT, u)
    S = np.array([[1.0], [1.0], [0.0], [0.0]])
    for v in dirs[1:]:
        v = v[:, None]
        cos_t, _, c2, s2, l_out = geo.scattering_plane(u, e, v)
        P = elements_from_amplitudes(*amp(cos_t))
        S = tr.apply_matrix(P, geo.rotate_stokes(S, c2, s2))
        u, e = v, l_out
    d = u
    pa = geo.perpendicular_axis(X_HAT, d)
    a2c, a2s = geo.analyzer_rotation(e, d, pa)
    return geo.rotate_stokes(S, a2c, a2s)[:, 0]


def jones_chain(dirs, amp):
    """The same Stokes vector from a Jones-vector product."""
    E = X_HAT.astype(complex)
    for u, v in zip(dirs[:-1], dirs[1:]):
        E = _scatter(E, u, v, amp)
    d = dirs[-1]
    p = X_HAT - np.dot(X_HAT, d) * d
    p /= np.linalg.norm(p)
    q = np.cross(d, p)
    ep, eq = np.dot(E, p), np.dot(E, q)
    return np.array([abs(ep) ** 2 + abs(eq) ** 2, abs(ep) ** 2 - abs(eq) ** 2,
                     2 * np.real(ep * np.conj(eq)), -2 * np.imag(ep * np.conj(eq))])


@pytest.mark.parametrize("a_eq", [0.5e-6, 2.5e-6])
@pytest.mark.parametrize("order", [3, 4, 5])
def test_p5_jones_product_along_paths(order, a_eq):
    amp = sphere(a_eq)
    rng = np.random.default_rng(100 * order + int(a_eq * 1e7))
    for _ in range(25):
        dirs = random_path(rng, order)
        got, ref = mc_chain(dirs, amp), jones_chain(dirs, amp)
        assert np.all(np.abs(got - ref) <= TOL * ref[0]), (order, got, ref)


def test_p5_paths_exercise_circular_polarization():
    """The paths are informative: V is generated (through P34) and fed back into I, Q, U at order >= 3."""
    amp = sphere(2.5e-6)
    rng = np.random.default_rng(7)
    v3 = [abs(jones_chain(random_path(rng, 3), amp)[3]) for _ in range(25)]
    assert np.median(v3) > 1e-3 * np.median([abs(jones_chain(random_path(rng, 3), amp)[0]) for _ in range(25)])


SIX = dict(P11=1.0, P12=0.11, P22=0.83, P33=0.57, P34=0.29, P44=0.41)


def _expected_mueller(c):
    a, b, cc, d, e, f = (c[k] for k in ("P11", "P12", "P22", "P33", "P34", "P44"))
    return np.array([[a, b, 0, 0], [b, cc, 0, 0], [0, 0, d, e], [0, 0, -e, f]])


def test_p5_six_distinct_elements_in_their_slots():
    th = np.linspace(0.0, np.pi, 721)
    ph = PhaseTables(theta=th, type_index=np.zeros((3, 1), np.int64),
                     **{k: np.full((1, th.size), v) for k, v in SIX.items()})
    tabs = dv.build_tables(ph, [0])
    n = 4
    i, f = tb.interp_index(th, np.array([0.3, 1.1, 2.0, 3.0]))
    eye = np.eye(4)
    rows = tb.lookup(tabs.P, np.zeros(n, np.int64), i, f)       # local-estimate path
    M = np.stack([tr.apply_matrix(rows, np.repeat(eye[:, k:k + 1], n, axis=1)) for k in range(4)], axis=-1)
    for m in np.moveaxis(M, 1, 0):
        np.testing.assert_allclose(m, _expected_mueller(SIX), atol=1e-14)
    med = tb.build_medium(np.array([10.0, 20.0, 30.0, 40.0]), np.full((3, 1), 1e-3), np.ones((3, 1)),
                          ph.type_index)
    layer = tb.layer_of_z(med, np.full(n, 25.0))                 # layer 0 is the clear space above the grid
    Pm, _ = tr.mixture(med, tabs, layer, i, f, polarized=True)   # redirection path
    M = np.stack([tr.apply_matrix(Pm, np.repeat(eye[:, k:k + 1], n, axis=1)) for k in range(4)], axis=-1)
    for m in np.moveaxis(M, 1, 0):
        np.testing.assert_allclose(m, _expected_mueller(SIX), atol=1e-14)
