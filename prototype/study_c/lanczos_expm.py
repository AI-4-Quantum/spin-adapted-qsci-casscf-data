"""exp(-i tau G) v for a Hermitian linear operator G by Lanczos (full reorthogonalisation).

For the drawn SqDRIFT groups (2-4 excitation terms) G has only a few distinct eigenvalues, so the Krylov space of any
vector closes after 3-4 products and the result at breakdown is exact; scipy's expm_multiply (used by
SqDRIFTSampler.simulate_ffsim) needs ~140 products for the tau ~ 20 of these circuits (lanczos_expm_test.py).
"""

import numpy as np
import scipy.linalg as la


def lanczos_expm(lin, v, tau, tol=1e-14, m_max=40):
    """Returns (exp(-i tau G) v, number of products). Stops at breakdown (beta < tol * scale: the Krylov space is
    closed, exact) or when the error estimate |c_m| beta of the small exponential falls below tol * scale."""
    nv = np.linalg.norm(v)
    basis = [v / nv]
    alphas, betas = [], []
    scale = 1.0
    for _ in range(m_max):
        w = lin @ basis[-1]
        alphas.append(np.vdot(basis[-1], w).real)
        for _ in range(2):  # full reorthogonalisation, twice
            for b in basis:
                w -= np.vdot(b, w) * b
        beta = np.linalg.norm(w)
        scale = max(scale, abs(alphas[-1]), beta)
        t = np.diag(alphas) + np.diag(betas, 1) + np.diag(betas, -1)
        c = la.expm(-1j * tau * t)[:, 0]
        if beta < tol * scale or abs(c[-1]) * beta * tau < tol * scale:
            break
        betas.append(beta)
        basis.append(w / beta)
    else:
        raise RuntimeError(f"lanczos_expm: no convergence in {m_max} products")
    out = c[0] * basis[0]
    for ci, b in zip(c[1:], basis[1:]):
        out += ci * b
    return nv * out, len(alphas)
