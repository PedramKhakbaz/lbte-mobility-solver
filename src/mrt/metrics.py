"""Valley-weighted mobility and sheet-transport postprocessing.

Injection velocity is defined only for the K+QA subset. Negative mobility
contributions are clipped only when forming the mean-free-path proxy.
"""

import numpy as np
from .bands import angular_factors
from .constants import Q
from .statistics import occupation
from .transport import mobility_contributions


def assemble_metrics(bands, config, ef_eV, populations, response):
    nK, nQA, nQB = (populations[name] for name in ("K", "QA", "QB"))
    n0 = nK + nQA + nQB
    if min(nK, nQA, nQB) <= 0:
        raise ValueError("Valley mobility normalization needs positive populations")
    ca, sa, cb, sb = angular_factors(bands)
    weights = {}
    for name, grid, n, deg, iv in (
        ("K", bands.K, nK, 2, 0),
        ("QA", bands.Q, nQA, 4, 1),
        ("QB", bands.Q, nQB, 2, 1),
    ):
        for direction in ("l",) if name == "K" else ("l", "t"):
            weights[name + direction] = mobility_contributions(
                grid, n / deg, response[direction][iv], direction, config, ef_eV * Q
            )
    ck, ca_n, cb_n = nK / n0, nQA / 4 / n0, nQB / 2 / n0

    def combine(values, zigzag=False):
        a, b, c, d = (sa, ca, sb, cb) if zigzag else (ca, sa, cb, sb)
        return (
            ck * values["Kl"]
            + ca_n * (a * values["QAl"] + b * values["QAt"])
            + cb_n * (c * values["QBl"] + d * values["QBt"])
        )

    sums = {k: float(np.sum(v)) for k, v in weights.items()}
    mu_a, mu_z = combine(sums), combine(sums, True)
    if not all(np.isfinite(x) and x > 0 for x in (mu_a, mu_z)):
        raise FloatingPointError("Total mobility must be finite and positive")
    lam = {
        "Kl": np.pi / 2 * np.abs(bands.K.velocity_l) * response["l"][0],
        "QAl": np.pi / 2 * np.abs(bands.Q.velocity_l) * response["l"][1],
        "QAt": np.pi / 2 * np.abs(bands.Q.velocity_t) * response["t"][1],
    }
    lam["QBl"], lam["QBt"] = lam["QAl"], lam["QAt"]
    positive = {k: np.maximum(v, 0) for k, v in weights.items()}
    den = {k: float(np.sum(v)) for k, v in positive.items()}
    num = {k: float(np.sum(lam[k] * v)) for k, v in positive.items()}
    negative = {k: float(np.sum(v[v < 0])) for k, v in weights.items()}

    def ratio(a, b):
        return float(a / b) if b > 0 else None

    result = {
        "meta": {
            "driver": "mrt.solve",
            "temperature_K": config.temperature_K,
            "T_K": config.temperature_K,
            "DItop": list(config.top_dielectric),
            "DIback": list(config.bottom_dielectric),
            "ND_cm2": config.impurity_density_cm2,
            "Ef_J": ef_eV * Q,
            "case_label": config.label,
            "ResK": config.energy_points,
            "ResQ": config.energy_points,
            "thetanum": config.angles,
            "muAT_g": mu_a,
            "muZT_g": mu_z,
            "n0": n0,
            "n0K": nK,
            "n0QA": nQA,
            "n0QB": nQB,
        }
    }
    for direction, zig in (("armchair", False), ("zigzag", True)):
        a, b, c, d = (sa, ca, sb, cb) if zig else (ca, sa, cb, sb)
        result[direction] = {
            "lambda_eff": {
                "K": ratio(num["Kl"], den["Kl"]),
                "QA": ratio(
                    a * num["QAl"] + b * num["QAt"], a * den["QAl"] + b * den["QAt"]
                ),
                "QB": ratio(
                    c * num["QBl"] + d * num["QBt"], c * den["QBl"] + d * den["QBt"]
                ),
                "total": ratio(combine(num, zig), combine(den, zig)),
            }
        }
    # Partial K+QA injection velocity from positive-velocity phase-space integrals.
    phase = {}
    for label, grid in (("K", bands.K), ("Q", bands.Q)):
        occ = occupation(
            grid.ne * config.energy_step_eV * Q, ef_eV * Q, config.temperature_K
        )
        phase[label] = (
            np.tile(occ, config.angles)
            * grid.dk
            * grid.k_mid
            * (2 * np.pi / config.angles)
            * 2
            / (4 * np.pi**2)
        )

    def positive_integral(velocity, weight):
        mask = velocity > 0
        return float(np.sum(velocity[mask] * weight[mask])), float(np.sum(weight[mask]))

    qa_angles = bands.theta_QA + np.array([0, 1, 3, 4]) * np.pi / 3
    for direction, zig in (("armchair", False), ("zigzag", True)):
        vk = bands.K.velocity_t if zig else bands.K.velocity_l
        kn, kd = positive_integral(vk, phase["K"])
        an, ad = 0.0, 0.0
        for angle in qa_angles:
            v = (
                (
                    bands.Q.velocity_l * np.sin(angle)
                    + bands.Q.velocity_t * np.cos(angle)
                )
                if zig
                else (
                    bands.Q.velocity_l * np.cos(angle)
                    - bands.Q.velocity_t * np.sin(angle)
                )
            )
            vn, vd = positive_integral(v, phase["Q"])
            an += vn
            ad += vd
        result[direction]["v_inj_ch"] = {
            "K": ratio(kn, kd),
            "QA": ratio(an, ad),
            "QB": None,
            "total": None,
            "K_QA_only": ratio(kn + an, kd + ad),
        }
    result["debug"] = {
        "cosfactorQA": ca,
        "sinfactorQA": sa,
        "cosfactorQB": cb,
        "sinfactorQB": sb,
        "QB_angle_status": "ambiguous_not_used_for_vinj",
        "den_AT": combine(den),
        "den_ZT": combine(den, True),
        "muAT_g": mu_a,
        "muZT_g": mu_z,
        "negative_mobility_contributions": negative,
    }
    result["sheet_transport"] = {}
    for direction, mu in (("armchair", mu_a), ("zigzag", mu_z)):
        conductance = Q * n0 * mu
        result["sheet_transport"][direction] = {
            "mobility_cm2_V_s": mu,
            "conductivity_S": conductance,
            "resistance_ohm_square": 1 / conductance,
        }
    return result


def bridge(metrics, lengths_nm=(10, 20, 50)):
    """Mean-free-path proxies for transmission and ballisticity at given lengths."""
    if not isinstance(metrics, dict) or not {"armchair", "zigzag"} <= metrics.keys():
        raise ValueError("bridge requires a K/Q result with mean-free-path diagnostics")
    rows = []
    for length in lengths_nm:
        if not np.isfinite(length) or length <= 0:
            raise ValueError("Bridge lengths must be finite and positive")
        row = {"length_nm": float(length)}
        for direction in ("armchair", "zigzag"):
            lam = metrics[direction]["lambda_eff"]["total"]
            velocity = metrics[direction]["v_inj_ch"]["K_QA_only"]
            if lam is None or not np.isfinite(lam) or lam <= 0:
                raise ValueError("Bridge needs a finite positive MFP proxy")
            tr = lam / (lam + length * 1e-9)
            ballisticity = tr / (2 - tr)
            row[direction] = {
                "transmission_proxy": tr,
                "ballisticity_proxy": ballisticity,
                "partial_effective_velocity_m_s": (
                    None if velocity is None else velocity * ballisticity
                ),
            }
        rows.append(row)
    return rows
