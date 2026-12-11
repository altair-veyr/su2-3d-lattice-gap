"""Independent double-precision checks (no imports from the reviewed scripts)."""

from itertools import product

import numpy as np
from scipy.special import ive, roots_legendre


ALIASES = np.array(list(product(range(2), repeat=3)))
CHARACTERS = [(0, 0, 1), (0, 1, 1), (1, 1, 1)]
# Axial tree: enter each non-root vertex in its last nonzero direction.
tree = set()
for vertex in ALIASES[1:]:
    direction = np.flatnonzero(vertex)[-1]
    parent = vertex.copy()
    parent[direction] = 0
    tree.add((*parent, direction))
free_links = np.array([(*site, mu) for site in ALIASES for mu in range(3)
                       if (*site, mu) not in tree])
FREE_DIRECTIONS = np.eye(3)[:, free_links[:, 3]]


def symbols(phi, vacuum):
    """Marginal of the fine transverse covariance and axial vacuum factor."""
    p = phi[:, None, :] / 2 + np.pi * ALIASES
    links = np.exp(1j * p)
    gradient = links - 1
    lap = np.sum(abs(gradient) ** 2, axis=-1)
    harmonic = np.all(phi == 0, axis=-1)
    lap[harmonic, 0] = 1  # Omit the zero mode in the fine log determinant.
    alias_log = np.log(lap).sum(axis=1) / 2

    # Q in the orthonormal fine Fourier basis is diagonal in link direction.
    average = np.prod(1 + links, axis=-1) / (8 * np.sqrt(8))
    multiplier = average[..., None] * (1 + links)
    phi_factor = np.zeros(len(phi))
    if vacuum:
        # Fourier transform of the axial coordinate embedding.
        phases = np.exp(-1j * (p @ free_links[:, :3].T)) / np.sqrt(8)
        embedding = phases[:, :, None, :] * FREE_DIRECTIONS
        div = np.einsum("...i,...ij->...j", gradient.conj(), embedding)
        # Recompute the zero-mode contribution with its actual eigenvalue zero.
        lap[harmonic, 0] = 0
        axial_hessian = np.einsum("...ijk,...ijl,...i->...kl",
                                  embedding.conj(), embedding, lap)
        axial_hessian -= np.einsum("...ij,...ik->...jk", div.conj(), div)
        q_axial = np.sum(multiplier[..., None] * embedding, axis=1)
        bordered = np.zeros((len(phi), 20, 20), dtype=complex)
        bordered[:, :17, :17] = axial_hessian
        bordered[:, 17:, :17] = q_axial
        bordered[:, :17, 17:] = q_axial.conj().swapaxes(-1, -2)
        phi_factor = -0.5 * np.linalg.slogdet(bordered)[1]
        lap[harmonic, 0] = 1

    # Var(Qa) projected off the coarse gradient is G_T^{-1}.
    coarse_gradient = np.exp(1j * phi) - 1
    coarse_lap = np.sum(abs(coarse_gradient) ** 2, axis=-1)
    coarse_lap[harmonic] = 1
    qmat, _ = np.linalg.qr(coarse_gradient[..., None], mode="complete")
    transverse = qmat[:, :, 1:]
    projector = (np.eye(3) -
                 gradient[..., :, None] * gradient[..., None, :].conj()
                 / lap[..., None, None])
    covariance = np.sum(multiplier[..., :, None] * projector
                        * multiplier[..., None, :].conj() / lap[..., None, None], axis=1)
    retained = transverse.conj().swapaxes(-1, -2) @ covariance @ transverse
    response = -0.5 * np.linalg.slogdet(retained)[1] - np.log(coarse_lap / 2)
    response[harmonic] = 0  # Zero quadratic action on the retained harmonics.
    return np.array([response, phi_factor, alias_log - np.log(coarse_lap) / 2])


def gaussian_sums(n, chi, vacuum, batch):
    result = np.zeros(3, dtype=np.longdouble)
    for start in range(0, n**3, batch):
        indices = np.arange(start, min(start + batch, n**3))
        points = np.column_stack(np.unravel_index(indices, (n, n, n)))
        phi = np.pi * (2 * points + chi) / n
        result += symbols(phi, vacuum).sum(axis=1, dtype=np.longdouble)
    return result


def check_gaussian():
    print("[N] 3D: alias covariance and independent axial bordered determinant")
    print(" n    n^2 R(single)      R(single)          DeltaPhi(single)   "
          "max |c+log(2)| per character    max batch discrepancy (R, Phi, c)")
    for n in (4, 8, 16, 32, 64):
        vacuum = n <= 32
        differences = []
        for batch in (1024, 1531):
            periodic = gaussian_sums(n, (0, 0, 0), vacuum, batch)
            values = np.array([gaussian_sums(n, chi, vacuum, batch) - periodic
                               for chi in CHARACTERS])
            values[:, 2] += values[:, 1] - values[:, 0]
            differences.append(values)
        values, repeat = differences
        r, phi, _ = 2 * values[0] + values[1]
        batch_error = np.max(np.abs(values - repeat), axis=0)
        detail = (f"{phi:+.9e}   {max(abs(values[:, 2] + np.log(2))):.2e}   "
                  f"{batch_error[0]:.1e}, {batch_error[1]:.1e}, {batch_error[2]:.1e}"
                  if vacuum else f"omit             omit       {batch_error[0]:.1e} (R only)")
        print(f"{n:2d}   {n*n*r:+.9f}     {r:+.9e}   {detail}", flush=True)


def twist_free_energy(coeff, area):
    powers = (coeff / coeff[0]) ** area
    return -np.log1p(-2 * powers[1::2].sum() / powers.sum())


def su2_step(n, beta, angle_order, s_order, cutoff):
    area = n * n
    m = np.arange(256)
    cw = ive(m + 1, beta) / ive(1, beta)
    cf = ive(m + 1, 4 * beta) / ive(1, 4 * beta)
    endpoint = twist_free_energy(cf, 4 * area) - twist_free_energy(cw, area)

    z, w = roots_legendre(angle_order)
    psi = (z + 1) * (np.pi / 2)
    sine = np.sin(psi)
    characters = np.sin(np.outer(m + 1, psi)) / sine
    measure = characters * (w * sine**2) / (m + 1)[:, None]
    wilson = np.exp(beta * (np.cos(psi) - 1)) / (2 * ive(1, beta) / beta)
    effective = ((m + 1) * cf**4) @ characters
    keep = (wilson / wilson.max() > cutoff) & (effective / effective.max() > cutoff)
    measure = measure[:, keep]
    wlog, elog = np.log(wilson[keep]), np.log(effective[keep])

    def derivative(s):
        density = np.exp((1 - s) * wlog + s * elog)
        c = measure @ density
        moment = (measure @ (density * (wlog - elog))) / c[0]
        scaled = c / c[0]
        powers = scaled**area
        marked = scaled**(area - 1) * moment
        total, odd = powers.sum(), powers[1::2].sum()
        marked_total, marked_odd = marked.sum(), marked[1::2].sum()
        return 2 * area * (marked_total * odd - marked_odd * total) / (total * (total - 2 * odd))

    nodes, weights = roots_legendre(s_order)
    integral = sum(wt * derivative((x + 1) / 2) for x, wt in zip(nodes, weights)) / 2
    return endpoint, integral


def check_su2():
    print("\n[N] 2D SU(2): Gauss–Legendre class and interpolation quadratures")
    print(" n   beta    endpoint change   integral          |difference|   "
          "angle-order change   s-order change   cutoff change")
    for n0, beta0 in ((2, 2), (2, 4), (2, 1), (3, 3)):
        for j in range(5):
            n, beta = n0 * 2**j, beta0 * 4**j
            if 4 * beta > 2100:
                break
            endpoint, integral = su2_step(n, beta, 720, 24, 1e-13)
            _, angle = su2_step(n, beta, 360, 24, 1e-13)
            _, s_order = su2_step(n, beta, 720, 12, 1e-13)
            _, mask = su2_step(n, beta, 720, 24, 1e-11)
            print(f"{n:2d}  {beta:4d}   {endpoint:+.10e}  {integral:+.10e}   "
                  f"{abs(endpoint-integral):.2e}   {abs(angle-integral):.2e}   "
                  f"{abs(s_order-integral):.2e}   {abs(mask-integral):.2e}", flush=True)


if __name__ == "__main__":
    check_gaussian()
    check_su2()
