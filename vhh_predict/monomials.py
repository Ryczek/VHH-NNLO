"""HEFT monomial vectors for W±HH (6 terms) and ZHH (6 LO / 25 NNLO terms).

ZHH κ = (κ_λ, κ_Z, κ_2Z, κ_t, κ_tt). κ_tt multiplies the t̄thh contact interaction
(L ⊃ −m_t κ_tt h²/v² t̄t, SM value 0); it enters only gg → ZHH, i.e. the NNLO
monomials A19–A25. A 4-tuple means κ_tt = 0.
"""

from __future__ import annotations

import numpy as np

N_COEFF_W = 6
N_COEFF_Z_LO = 6
N_COEFF_Z_NNLO = 25


def monomial_vector_w(kl: float, kv: float, k2v: float) -> np.ndarray:
    return np.array(
        [
            kv**4,
            kv**3 * kl,
            kv**2 * k2v,
            kv**2 * kl**2,
            kv * kl * k2v,
            k2v**2,
        ],
        dtype=float,
    )


def monomial_vector_z_nnlo(
    kl: float, kv: float, k2v: float, kt: float, ktt: float = 0.0
) -> np.ndarray:
    """25 monomials — paper eq. (46), σ_HHZ / NNLO total (A19–A25 contain κ_tt)."""
    return np.array(
        [
            kv**4,
            kv**3 * kl,
            kv**2 * k2v,
            kv**2 * kl**2,
            kv * kl * k2v,
            k2v**2,
            k2v * kt * kl,
            k2v * kv * kt,
            k2v * kt**2,
            kv**3 * kt,
            kv**2 * kt**2,
            kv**2 * kl * kt,
            kv * kl**2 * kt,
            kv * kl * kt**2,
            kt**2 * kl**2,
            kl * kt**3,
            kv * kt**3,
            kt**4,
            ktt * kv * kl,
            ktt * k2v,
            ktt * kv**2,
            ktt * kt * kl,
            ktt * kt * kv,
            ktt * kt**2,
            ktt**2,
        ],
        dtype=float,
    )


def monomial_vector_z_lo(
    kl: float, kv: float, k2v: float, kt: float = 0.0, ktt: float = 0.0
) -> np.ndarray:
    """LO ZHH: first six terms only (no κ_t or κ_tt dependence)."""
    return monomial_vector_z_nnlo(kl, kv, k2v, kt)[:N_COEFF_Z_LO]


def monomial_vector(process: str, kappa: tuple[float, ...], order: str) -> np.ndarray:
    order_u = order.upper()
    if process == "ZHH":
        if len(kappa) not in (4, 5):
            raise ValueError("ZHH needs 4 or 5 kappa values (kl, kZ, k2Z, kt[, ktt])")
        kl, kv, k2v, kt = kappa[:4]
        ktt = kappa[4] if len(kappa) == 5 else 0.0
        if order_u == "LO":
            return monomial_vector_z_lo(kl, kv, k2v, kt, ktt)
        return monomial_vector_z_nnlo(kl, kv, k2v, kt, ktt)
    if process in ("WplusHH", "WminusHH"):
        kl, kv, k2v = kappa[:3]
        return monomial_vector_w(kl, kv, k2v)
    raise ValueError(f"Unknown process: {process}")
