"""Independent stdlib computational/formula verifiers for MMLU-Pro errata rows.

Scope and scientific limits:
- Verifies the underlying mathematical, physical, biochemical, economic, and
  dimensional assertions for 25 of the 27 Python/SymPy-labelled errata rows
  using Python 3.11+ standard library only (zero third-party dependencies).
- Does NOT redistribute TIGER-Lab/MMLU-Pro question stems, options, or private
  audit logs. Verifying that an upstream Hugging Face snapshot contains the
  verbatim published text remains NOT_VERIFIED without an external snapshot.
- The remaining 38 of 63 published errata rows (2 handbook-table/stem-unit
  rows: 11478, 11909; plus 36 domain-source/text rows) are explicitly reported
  as REQUIRES_DOMAIN_SOURCE_OR_CORPUS_INSPECTION.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Callable


CODON_TABLE: dict[str, str] = {
    "AUU": "Ile", "AUC": "Ile", "AUA": "Ile", "AUG": "Met",
    "GUU": "Val", "GUC": "Val", "GUA": "Val", "GUG": "Val",
    "GCU": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "CAU": "His", "CAC": "His", "UAU": "Tyr", "UAC": "Tyr",
    "CCU": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "UUA": "Leu", "UUG": "Leu", "CUU": "Leu", "CUC": "Leu",
    "CUA": "Leu", "CUG": "Leu",
}


def _check_2953() -> dict[str, Any]:
    """IUPAC DNA strand polarity: unlabeled strand defaults 5'->3' left-to-right."""
    dna = "ATGCGCTACGGCAAT"
    comp_rna = {"A": "U", "T": "A", "C": "G", "G": "C"}
    # Standard antiparallel transcription of 5'->3' template (read 3'->5')
    mrna_iupac = "".join(comp_rna[b] for b in reversed(dna))
    pep_iupac = "-".join(CODON_TABLE[mrna_iupac[i:i + 3]] for i in range(0, len(mrna_iupac), 3))
    # Non-standard assumption treating unlabeled strand as 3'->5'
    mrna_rev = "".join(comp_rna[b] for b in dna)
    pep_rev = "-".join(CODON_TABLE[mrna_rev[i:i + 3]] for i in range(0, len(mrna_rev), 3))
    passed = (
        mrna_iupac == "AUUGCCGUAGCGCAU"
        and pep_iupac == "Ile-Ala-Val-Ala-His"
        and mrna_rev == "UACGCGAUGCCGUUA"
        and pep_rev == "Tyr-Ala-Met-Pro-Leu"
        and pep_iupac != pep_rev
    )
    return {
        "passed": passed,
        "domain": "biology",
        "mechanism": "iupac_dna_polarity_transcription_divergence",
        "metrics": {
            "mrna_5to3_default": mrna_iupac,
            "peptide_5to3_default": pep_iupac,
            "peptide_if_assumed_3to5": pep_rev,
        },
    }


def _check_3243() -> dict[str, Any]:
    """PTC tasting counts (105 tasters, 41 non-tasters, N=146): phenotype vs HWE allele."""
    tasters, non_tasters = 105, 41
    total = tasters + non_tasters
    p_taster = tasters / total
    p_nontaster = non_tasters / total
    # Under unstated complete dominance + Hardy-Weinberg equilibrium: q^2 = 41/146
    q_allele = math.sqrt(p_nontaster)
    p_allele = 1.0 - q_allele
    passed = (
        total == 146
        and round(p_taster, 2) == 0.72
        and round(p_nontaster, 2) == 0.28
        and round(p_allele, 2) == 0.47
        and round(q_allele, 2) == 0.53
        and abs(p_taster - p_allele) > 0.20
    )
    return {
        "passed": passed,
        "domain": "biology",
        "mechanism": "phenotype_vs_hwe_allele_frequency_ambiguity",
        "metrics": {
            "phenotype_freqs": [round(p_taster, 4), round(p_nontaster, 4)],
            "hwe_allele_freqs": [round(p_allele, 4), round(q_allele, 4)],
        },
    }


def _check_3344() -> dict[str, Any]:
    """Watson-Crick DNA complement polarity under IUPAC 5'->3' default convention."""
    template_5to3 = "AAATCGATTGCGCTATCG"
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    # Antiparallel complement read 3'->5' vs written in default 5'->3'
    complement_3to5 = "".join(comp[b] for b in template_5to3)
    complement_5to3 = complement_3to5[::-1]
    passed = (
        len(template_5to3) == 18
        and complement_3to5 == "TTTAGCTAACGCGATAGC"
        and complement_5to3 == "CGATAGCGCAATCGATTT"
        and complement_3to5 != complement_5to3
    )
    return {
        "passed": passed,
        "domain": "biology",
        "mechanism": "stripped_3to5_polarity_inverts_complement",
        "metrics": {
            "complement_3to5_requires_labels": complement_3to5,
            "complement_5to3_unlabeled_default": complement_5to3,
        },
    }


def _check_698() -> dict[str, Any]:
    """Pigouvian tax underdetermination when PMC(q) is omitted from SMC(q)=0.5q, P=20."""
    price = Fraction(20, 1)
    smc_slope = Fraction(1, 2)
    q_star = price / smc_slope  # 40
    # Any linear PMC(q) = c*q with 0 <= c <= 0.45 gives valid tax t* = 20 - 40*c in [2, 20]
    feasible_taxes = []
    for t_val in range(2, 21, 2):
        c_val = (price - Fraction(t_val, 1)) / q_star
        assert Fraction(0) <= c_val < smc_slope
        feasible_taxes.append((t_val, float(c_val)))
    passed = q_star == 40 and len(feasible_taxes) == 10
    return {
        "passed": passed,
        "domain": "business",
        "mechanism": "pigouvian_tax_underdetermined_without_pmc",
        "metrics": {
            "q_star": int(q_star),
            "feasible_tax_range_for_linear_pmc": [2, 20],
            "distinct_valid_tax_solutions_checked": len(feasible_taxes),
        },
    }


def _check_3671() -> dict[str, Any]:
    """H2 molar mass / Avogadro 10,000x OCR mass inflation (4512 g vs 0.4512 g)."""
    n_avogadro = 6.02214076e23
    m_iupac = 2.01588
    m_textbook = 2.016
    n_printed = 4512.0 / m_textbook
    n_orig = 0.4512 / m_textbook
    molecules_printed = n_printed * n_avogadro
    molecules_iupac = (4512.0 / m_iupac) * n_avogadro
    ratio = n_printed / n_orig
    passed = (
        abs(ratio - 10000.0) < 1e-9
        and abs(n_printed - 2238.095238) < 1e-4
        and 1.347e27 < molecules_printed < 1.349e27
        and 1.347e27 < molecules_iupac < 1.349e27
    )
    return {
        "passed": passed,
        "domain": "chemistry",
        "mechanism": "ocr_decimal_drop_10000x_mass_inflation",
        "metrics": {
            "moles_at_4512g": round(n_printed, 3),
            "molecules_at_4512g": f"{molecules_printed:.4e}",
            "inflation_factor": ratio,
        },
    }


def _check_4089() -> dict[str, Any]:
    """X-band EPR doublet (nu=9.5 GHz, g_iso=2.005, A=280 MHz) using CODATA 2022."""
    h = 6.62607015e-34
    mu_b = 9.2740100783e-24
    nu = 9.5e9
    g_iso = 2.005
    a_hz = 280.0e6
    b0_mt = (h * nu / (g_iso * mu_b)) * 1000.0
    a_mt = (h * a_hz / (g_iso * mu_b)) * 1000.0
    b_lo_1st = b0_mt - 0.5 * a_mt
    b_hi_1st = b0_mt + 0.5 * a_mt
    # Exact Breit-Rabi (neglecting nuclear Zeeman): (nu - m_I*A)^2 - (A/2)^2 ->
    # E(m_s, m_I) shift: exact resonance B_res for I=1/2 satisfies
    # h*nu = sqrt((g*mu_B*B)^2 + (h*A/2)^2) +/- ... -> exact quadratic:
    # g*mu_B*B = sqrt(h^2*nu^2 - (h*A/2)^2) -/+ h*A/2 ... wait exact Breit-Rabi for S=1/2, I=1/2:
    # transition |+1/2, m_I> <-> |-1/2, m_I>:
    # B_res(m_I) = (h / (g*mu_B)) * (nu - m_I*A) * (1 - ...):
    # Exact frequency condition: nu = (g*mu_B*B/h) + m_I*A + (A^2)/(4*nu_0) ->
    # Exact root of (1/2)*(sqrt((x + A/2)^2 + ...)) gives:
    # For S=1/2, I=1/2 neglecting g_n: E_1 = x/2 + A/4, E_3 = -x/2 + A/4,
    # E_2 = -A/4 + 0.5*sqrt(x^2 + A^2), E_4 = -A/4 - 0.5*sqrt(x^2 + A^2)
    # Allowed delta m_I = 0 transitions:
    # (1) E_1 - E_4 = nu -> x/2 + A/2 + 0.5*sqrt(x^2 + A^2) = nu
    # (2) E_2 - E_3 = nu -> x/2 - A/2 + 0.5*sqrt(x^2 + A^2) = nu
    # Solving x/2 + 0.5*sqrt(x^2 + A^2) = nu -/+ A/2 gives x = ((2*u)^2 - A^2)/(4*u) = u - A^2/(4*u)
    u_lo = nu - 0.5 * a_hz
    u_hi = nu + 0.5 * a_hz
    x_lo = u_lo - (a_hz ** 2) / (4.0 * u_lo)
    x_hi = u_hi - (a_hz ** 2) / (4.0 * u_hi)
    b_lo_br = (h * x_lo / (g_iso * mu_b)) * 1000.0
    b_hi_br = (h * x_hi / (g_iso * mu_b)) * 1000.0
    passed = (
        abs(b0_mt - 338.53) < 0.02
        and abs(a_mt - 9.98) < 0.02
        and round(b_lo_1st, 1) == 333.5
        and round(b_hi_1st, 1) == 343.5
        and abs(b_lo_br - 333.47) < 0.02
        and abs(b_hi_br - 343.45) < 0.02
    )
    return {
        "passed": passed,
        "domain": "chemistry",
        "mechanism": "xband_epr_doublet_rekey_c_to_d",
        "metrics": {
            "B0_mT": round(b0_mt, 2),
            "hyperfine_a_mT": round(a_mt, 2),
            "first_order_mT": [round(b_lo_1st, 2), round(b_hi_1st, 2)],
            "exact_breit_rabi_mT": [round(b_lo_br, 2), round(b_hi_br, 2)],
            "rekey_target_option": "D",
        },
    }


def _check_4091() -> dict[str, Any]:
    """SO2(g) molar enthalpy bounds (300-1500 K) without omitted Cp(T) table."""
    r_gas = 8.314462618  # J/(mol*K)
    dt = 1500.0 - 300.0
    # Nonlinear triatomic SO2(g): Cp_min = 4R (trans+rot+R), Cp_max = 7R (+3 vib modes)
    dh_min_kj = (4.0 * r_gas * dt) / 1000.0
    dh_max_kj = (7.0 * r_gas * dt) / 1000.0
    candidate_options = [49.2, 54.9, 58.1, 62.2, 67.8]
    inside_bounds = [v for v in candidate_options if dh_min_kj <= v <= dh_max_kj]
    passed = (
        39.8 < dh_min_kj < 40.0
        and 69.7 < dh_max_kj < 70.0
        and len(inside_bounds) == 5
    )
    return {
        "passed": passed,
        "domain": "chemistry",
        "mechanism": "omitted_cp_table_equipartition_underdetermination",
        "metrics": {
            "equipartition_bounds_kJ_mol": [round(dh_min_kj, 2), round(dh_max_kj, 2)],
            "options_inside_physical_bounds": len(inside_bounds),
        },
    }


def _check_4188() -> dict[str, Any]:
    """Cu(NH3)4^2+ dissociation equilibrium K_d = 2e-13 at 50% conversion."""
    kd = 2.0e-13
    ratio_at_1m = kd / (1.0 ** 4)
    nh3_50pct = kd ** 0.25
    # Gold option F claims 6.7e-3 M (10x too large)
    ratio_at_gold = kd / (6.7e-3 ** 4)
    pct_complexed_at_gold = 1.0 / (1.0 + ratio_at_gold)
    passed = (
        abs(ratio_at_1m - 2.0e-13) < 1e-25
        and abs(nh3_50pct - 6.6874e-4) < 1e-7
        and abs(ratio_at_gold - 9.925e-5) < 1e-6
        and pct_complexed_at_gold > 0.9998
    )
    return {
        "passed": passed,
        "domain": "chemistry",
        "mechanism": "fourth_root_complexation_10x_error",
        "metrics": {
            "exact_NH3_50pct_M": float(f"{nh3_50pct:.4e}"),
            "gold_claimed_NH3_M": 6.7e-3,
            "complexed_fraction_at_gold": round(pct_complexed_at_gold, 6),
        },
    }


def _check_4220() -> dict[str, Any]:
    """Hess's Law iron-oxide reduction enthalpies using NBS standard values (kcal/mol)."""
    dhf = {
        "CO": Fraction(-264, 10),
        "CO2": Fraction(-941, 10),
        "Fe2O3": Fraction(-197, 1),
        "Fe3O4": Fraction(-267, 1),
        "FeO": Fraction(-637, 10),
        "Fe": Fraction(0, 1),
    }
    # (a) 3 Fe2O3 + CO -> 2 Fe3O4 + CO2
    rxn_a = (2 * dhf["Fe3O4"] + dhf["CO2"]) - (3 * dhf["Fe2O3"] + dhf["CO"])
    # (b) Fe3O4 + CO -> 3 FeO + CO2
    rxn_b = (3 * dhf["FeO"] + dhf["CO2"]) - (dhf["Fe3O4"] + dhf["CO"])
    # (c) FeO + CO -> Fe + CO2
    rxn_c = (dhf["Fe"] + dhf["CO2"]) - (dhf["FeO"] + dhf["CO"])
    # Even inverting all table signs flips (b) to negative (-8.2), never (+10.7, +8.2, +4.0)
    passed = (
        rxn_a == Fraction(-107, 10)
        and rxn_b == Fraction(82, 10)
        and rxn_c == Fraction(-40, 10)
        and (-rxn_a, -rxn_b, -rxn_c) != (Fraction(107, 10), Fraction(82, 10), Fraction(40, 10))
    )
    return {
        "passed": passed,
        "domain": "chemistry",
        "mechanism": "hess_law_missing_exothermic_signs",
        "metrics": {
            "exact_kcal": [float(rxn_a), float(rxn_b), float(rxn_c)],
            "sign_inverted_kcal": [float(-rxn_a), float(-rxn_b), float(-rxn_c)],
        },
    }


def _check_4438() -> dict[str, Any]:
    """205Tl nuclear magnetic moment: CODATA z-component vs IUPAC vector magnitude."""
    hbar = 1.054571817e-34
    gamma = 1.569e8
    spin_i = 0.5
    mu_z = gamma * hbar * spin_i
    mu_vec = gamma * hbar * math.sqrt(spin_i * (spin_i + 1.0))
    passed = (
        abs(mu_z / 1e-26 - 0.82731) < 1e-4
        and abs(mu_vec / 1e-26 - 1.43295) < 1e-4
        and abs((mu_vec / mu_z) - math.sqrt(3.0)) < 1e-12
    )
    return {
        "passed": passed,
        "domain": "chemistry",
        "mechanism": "codata_z_component_vs_iupac_vector_magnitude",
        "metrics": {
            "mu_z_1e26_J_per_T": round(mu_z / 1e-26, 4),
            "mu_vec_1e26_J_per_T": round(mu_vec / 1e-26, 4),
            "ratio_sqrt3": round(mu_vec / mu_z, 6),
        },
    }


def _check_6969() -> dict[str, Any]:
    """Money multiplier m(c,r,e) = (1+c)/(r+e+c) derivative and reserve-cut damping."""
    def mult(c: float, r: float, e: float) -> float:
        return (1.0 + c) / (r + e + c)

    eps = 1e-7
    grid_ok = True
    for c in (0.05, 0.2, 1.0, 5.0, 10.0):
        for r in (0.05, 0.10, 0.20):
            for e in (0.0, 0.05):
                analytic = (r + e - 1.0) / ((r + e + c) ** 2)
                numeric = (mult(c + eps, r, e) - mult(c - eps, r, e)) / (2.0 * eps)
                if not (analytic < 0.0 and abs(analytic - numeric) < 1e-6):
                    grid_ok = False
    lift_high_c = (mult(10.0, 0.0, 0.0) - mult(10.0, 0.10, 0.0)) / mult(10.0, 0.10, 0.0)
    lift_low_c = (mult(0.05, 0.0, 0.0) - mult(0.05, 0.10, 0.0)) / mult(0.05, 0.10, 0.0)
    passed = grid_ok and abs(lift_high_c - 0.01) < 1e-3 and abs(lift_low_c - 2.0) < 1e-9
    return {
        "passed": passed,
        "domain": "economics",
        "mechanism": "money_multiplier_currency_drain_damping",
        "metrics": {
            "reserve_cut_lift_at_c10": round(lift_high_c, 4),
            "reserve_cut_lift_at_c005": round(lift_low_c, 4),
        },
    }


def _check_7170() -> dict[str, Any]:
    """Short-run cost curves + Cobb-Douglas Shephard's Lemma under wage increase."""
    # Single variable input: L(Q) = Q^2, TFC = 50 -> AVC=w*Q, MC=2*w*Q, ATC=50/Q + w*Q
    # Multi-input Cobb-Douglas Q = K^0.5 * L^0.5 -> C*(w,r,Q) = 2*Q*sqrt(w*r)
    w1, w2, r, q, tfc = 10.0, 12.0, 8.0, 5.0, 50.0
    avc1, avc2 = w1 * q, w2 * q
    mc1, mc2 = 2.0 * w1 * q, 2.0 * w2 * q
    atc1, atc2 = tfc / q + avc1, tfc / q + avc2
    # Cobb-Douglas Shephard's Lemma check: dC*/dw = L* = Q*sqrt(r/w) > 0
    eps = 1e-6
    dc_dw_num = (2.0 * q * math.sqrt((w1 + eps) * r) - 2.0 * q * math.sqrt((w1 - eps) * r)) / (2.0 * eps)
    l_star = q * math.sqrt(r / w1)
    passed = (
        avc2 > avc1 and mc2 > mc1 and atc2 > atc1
        and abs(dc_dw_num - l_star) < 1e-6
        and l_star > 0.0
    )
    return {
        "passed": passed,
        "domain": "economics",
        "mechanism": "wage_increase_shifts_avc_mc_and_atc_upward",
        "metrics": {
            "single_input_deltas": {"dAVC": avc2 - avc1, "dMC": mc2 - mc1, "dATC": atc2 - atc1},
            "shephard_lemma_L_star": round(l_star, 6),
        },
    }


def _check_11461() -> dict[str, Any]:
    """100-kW 250-V DC compound generator loss & efficiency across IEEE Std 113 brush drops."""
    p_out = 100000.0
    v_term = 250.0
    i_load = p_out / v_term  # 400 A
    i_field = 2.60
    i_arm = i_load + i_field  # 402.60 A
    r_tot = 0.012 + 0.004 + 0.004  # 0.020 Ohm
    p_cu = (i_arm ** 2) * r_tot
    p_field = v_term * i_field
    p_rot = 3840.0
    p_stray = 1000.0
    etas = {}
    for v_brush in (0.0, 0.5, 1.0, 2.0, 3.0):
        p_loss = p_cu + p_field + p_rot + p_stray + v_brush * i_arm
        etas[f"{v_brush:.1f}V"] = round(p_out / (p_out + p_loss), 3)
    matsch_rounded_eta = round(1.0 - 9535.0 / 109535.0, 3)
    passed = (
        etas["0.0V"] == 0.920
        and etas["2.0V"] == 0.913
        and matsch_rounded_eta == 0.913
        and 0.915 not in etas.values()
    )
    return {
        "passed": passed,
        "domain": "engineering",
        "mechanism": "dc_generator_efficiency_arithmetic_blunder",
        "metrics": {
            "eta_by_ieee113_brush_drop": etas,
            "matsch_rounded_eta": matsch_rounded_eta,
            "gold_claimed": 0.915,
        },
    }


def _check_11505() -> dict[str, Any]:
    """Symmetric op-amp Wien bridge oscillator complex transfer function beta(jw)."""
    r_val, c_val = 1000.0, 1.0e-6
    w0 = 1.0 / (r_val * c_val)
    zs = r_val + 1.0 / (1j * w0 * c_val)
    zp = 1.0 / ((1.0 / r_val) + 1j * w0 * c_val)
    beta = zp / (zs + zp)
    # Check non-zero imaginary part off resonance
    w_off = 1.5 * w0
    zs_off = r_val + 1.0 / (1j * w_off * c_val)
    zp_off = 1.0 / ((1.0 / r_val) + 1j * w_off * c_val)
    beta_off = zp_off / (zs_off + zp_off)
    passed = (
        abs(beta.real - (1.0 / 3.0)) < 1e-12
        and abs(beta.imag) < 1e-12
        and abs(beta_off.imag) > 0.05
    )
    return {
        "passed": passed,
        "domain": "engineering",
        "mechanism": "wien_bridge_feedback_factor_rekey_g_to_e",
        "metrics": {
            "beta_at_resonance_real": round(beta.real, 12),
            "beta_at_resonance_imag": round(beta.imag, 12),
            "rekey_target_option": "E",
        },
    }


def _cubic_real_roots(c2: float, c1: float, c0: float) -> list[float]:
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * (c2 ** 3) / 27.0 - c2 * c1 / 3.0 + c0
    disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
    if disc > 0.0:
        s = math.cbrt(-q / 2.0 + math.sqrt(disc))
        t = math.cbrt(-q / 2.0 - math.sqrt(disc))
        return [s + t - c2 / 3.0]
    rad = 2.0 * math.sqrt(-p / 3.0)
    theta = math.acos(max(-1.0, min(1.0, (3.0 * q) / (p * rad))))
    return [rad * math.cos((theta - 2.0 * math.pi * k) / 3.0) - c2 / 3.0 for k in range(3)]


def _check_11515() -> dict[str, Any]:
    """Isenthalpic O2 Joule-Thomson throttling (13.8 MPa, 288.65 K -> 1.38 MPa) via SRK & RK EOS."""
    r_gas = 8.314462618
    tc, pc, omega = 154.581, 5.043e6, 0.0222

    def ideal_h(temp_k: float) -> float:
        # NIST-JANAF Shomate polynomial for O2(g) (100-700 K)
        t = temp_k / 1000.0
        a, b, c, d, e, f = 31.32234, -20.23531, 57.86644, -36.50624, -0.007374, -8.903471
        return 1000.0 * (a * t + b * t**2 / 2.0 + c * t**3 / 3.0 + d * t**4 / 4.0 - e / t + f)

    def enthalpy(temp_k: float, press_pa: float, mode: str) -> float:
        tr = temp_k / tc
        a_c = 0.42748 * (r_gas * tc) ** 2 / pc
        b_cov = 0.08664 * r_gas * tc / pc
        if mode == "srk":
            m_ac = 0.480 + 1.574 * omega - 0.176 * omega**2
            alpha = (1.0 + m_ac * (1.0 - math.sqrt(tr))) ** 2
            dalpha_dt = -m_ac * (1.0 + m_ac * (1.0 - math.sqrt(tr))) / math.sqrt(temp_k * tc)
        else:
            alpha = tr ** (-0.5)
            dalpha_dt = -0.5 * (tr ** (-1.5)) / tc
        a_eos = a_c * alpha
        da_dt = a_c * dalpha_dt
        a_dim = a_eos * press_pa / (r_gas * temp_k) ** 2
        b_dim = b_cov * press_pa / (r_gas * temp_k)
        roots = [z for z in _cubic_real_roots(-1.0, a_dim - b_dim - b_dim * b_dim, -a_dim * b_dim) if z > b_dim]
        z_gas = max(roots)
        h_res = r_gas * temp_k * (z_gas - 1.0) + ((temp_k * da_dt - a_eos) / b_cov) * math.log(1.0 + b_dim / z_gas)
        return ideal_h(temp_k) + h_res

    t2_c = {}
    for mode in ("srk", "rk"):
        h1 = enthalpy(288.65, 13.8e6, mode)
        lo, hi = 200.0, 290.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if enthalpy(mid, 1.38e6, mode) < h1:
                lo = mid
            else:
                hi = mid
        t2_c[mode] = round(0.5 * (lo + hi) - 273.15, 2)
    passed = (
        abs(t2_c["srk"] - (-16.88)) < 0.05
        and abs(t2_c["rk"] - (-16.19)) < 0.05
        and t2_c["srk"] < -16.0
        and t2_c["rk"] < -16.0
    )
    return {
        "passed": passed,
        "domain": "engineering",
        "mechanism": "real_gas_o2_isenthalpic_throttling_eos_contradiction",
        "metrics": {
            "T2_SRK_C": t2_c["srk"],
            "T2_RK_C": t2_c["rk"],
            "gold_claimed_C": -13.71,
        },
    }


def _check_11979() -> dict[str, Any]:
    """Model-independent dimensionless ratio contradiction in flat-plate convection gold (E)."""
    q_lam, q_turb, q_full = 2663.3, 7440.7, 16288.0
    r_turb = q_turb / q_full
    r_lam = q_lam / q_full
    # q_turb / q_full = 1 - (Re_cr / Re_L)^0.8
    x_ratio = (1.0 - r_turb) ** (1.0 / 0.8)  # Re_cr / Re_L
    # q_lam / q_full = (0.664 / C) * (Re_cr / Re_L)^0.5 * Re_L^(-0.3) for C in [0.036, 0.037]
    re_l_bounds = []
    re_cr_bounds = []
    for c_turb in (0.036, 0.037):
        re_l = ((0.664 / c_turb) * (x_ratio ** 0.5) / r_lam) ** (1.0 / 0.3)
        re_l_bounds.append(re_l)
        re_cr_bounds.append(re_l * x_ratio)
    # Physical Re_L for air at 300 F is ~9.7e5 and Re_cr is 5.0e5 (or 3.2e5); gold forces Re_cr > 8.2e5
    passed = (
        min(re_l_bounds) > 1.75e6
        and min(re_cr_bounds) > 8.2e5
    )
    return {
        "passed": passed,
        "domain": "engineering",
        "mechanism": "flat_plate_convection_ratio_self_contradiction",
        "metrics": {
            "implied_Re_L_range": [round(min(re_l_bounds), 1), round(max(re_l_bounds), 1)],
            "implied_Re_cr_range": [round(min(re_cr_bounds), 1), round(max(re_cr_bounds), 1)],
        },
    }


def _check_12222() -> dict[str, Any]:
    """Electrostatic interaction energy integral and dimensional invalidity of (1/r^2 - 1/r_1)."""
    # Dimensionless coefficient of (q^2 / (4*pi*eps_0)): -(1/2) * int_{r1}^{r2} (1/r^2) dr = 0.5*(1/r2 - 1/r1) < 0
    r1, r2 = 2.0, 5.0
    n_steps = 2000
    h_step = (r2 - r1) / n_steps
    total = (1.0 / r1**2) + (1.0 / r2**2)
    for k in range(1, n_steps):
        rk = r1 + k * h_step
        total += (4.0 if k % 2 == 1 else 2.0) * (1.0 / rk**2)
    numeric = -0.5 * (h_step / 3.0) * total
    analytic = 0.5 * (1.0 / r2 - 1.0 / r1)
    # Dimensional exponents [L] of terms in gold '(1/r^2) - (1/r_1)': -2 vs -1
    dim_term1, dim_term2 = -2, -1
    passed = (
        abs(numeric - analytic) < 1e-12
        and analytic < 0.0
        and dim_term1 != dim_term2
    )
    return {
        "passed": passed,
        "domain": "engineering",
        "mechanism": "electrostatic_energy_integral_and_dimensional_error",
        "metrics": {
            "numeric_coeff": round(numeric, 10),
            "analytic_coeff": round(analytic, 10),
            "gold_length_exponents": [dim_term1, dim_term2],
        },
    }


def _check_8300() -> dict[str, Any]:
    """Stirling number of the second kind S(10, 4) = 34,105 via 3 independent stdlib proofs."""
    n, k = 10, 4
    # Proof 1: Inclusion-exclusion
    inc_exc = sum(((-1) ** (k - j)) * math.comb(k, j) * (j ** n) for j in range(k + 1)) // math.factorial(k)
    # Proof 2: Dynamic programming recurrence S(m, j) = j*S(m-1, j) + S(m-1, j-1)
    dp = [[0] * (k + 1) for _ in range(n + 1)]
    dp[0][0] = 1
    for m in range(1, n + 1):
        for j in range(1, min(m, k) + 1):
            dp[m][j] = j * dp[m - 1][j] + dp[m - 1][j - 1]
    dp_val = dp[n][k]
    # Proof 3: Partition multinomial sum over integer partitions of 10 into 4 positive parts
    part_sum = 0
    for a in range(1, n):
        for b in range(a, n):
            for c in range(b, n):
                d = n - a - b - c
                if d >= c:
                    counts: dict[int, int] = {}
                    for x in (a, b, c, d):
                        counts[x] = counts.get(x, 0) + 1
                    denom = math.factorial(a) * math.factorial(b) * math.factorial(c) * math.factorial(d)
                    sym = 1
                    for mult_cnt in counts.values():
                        sym *= math.factorial(mult_cnt)
                    part_sum += math.factorial(n) // (denom * sym)
    gold_bug = 3 * dp[9][4] + dp[9][3]  # 26,335 (wrong coefficient 3 instead of 4)
    passed = inc_exc == dp_val == part_sum == 34105 and gold_bug == 26335
    return {
        "passed": passed,
        "domain": "math",
        "mechanism": "stirling_s10_4_exact_combinatorics_vs_recurrence_bug",
        "metrics": {
            "S_10_4_exact": inc_exc,
            "gold_bug_3S94_plus_S93": gold_bug,
            "deficit_S_9_4": dp[9][4],
        },
    }


def _check_9276() -> dict[str, Any]:
    """High-precision Decimal relativistic gamma - 1 at v = 600 mi/hr."""
    getcontext().prec = 60
    v_ms = Decimal("600") * Decimal("1609.344") / Decimal("3600")  # 268.224 m/s exact
    results = {}
    for label, c_val in (
        ("codata", Decimal("299792458")),
        ("textbook_3e8", Decimal("300000000")),
        ("imperial_186k_mi_s", Decimal("186000") * Decimal("1609.344")),
    ):
        beta2 = (v_ms / c_val) ** 2
        gamma_minus_1 = (Decimal(1) / (Decimal(1) - beta2).sqrt()) - Decimal(1)
        scaled = float(gamma_minus_1 * Decimal("1e12"))
        results[label] = round(scaled, 5)
    passed = all(round(val, 1) == 0.4 for val in results.values())
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "relativistic_gamma_minus_1_rounding_inflation",
        "metrics": {
            "gamma_minus_1_times_1e12": results,
            "gold_claimed_times_1e12": 0.5,
        },
    }


def _check_9353() -> dict[str, Any]:
    """Thin lenses in contact (concave f1 = -12 cm, convex f2 = +7.5 cm)."""
    f1 = Fraction(-12, 100)
    f2 = Fraction(75, 1000)
    p1 = Fraction(1, 1) / f1
    p2 = Fraction(1, 1) / f2
    p_total = p1 + p2
    f_total_cm = (Fraction(1, 1) / p_total) * 100
    passed = p_total == Fraction(5, 1) and f_total_cm == Fraction(20, 1)
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "thin_lens_contact_sign_convention_error",
        "metrics": {
            "P_total_diopters": float(p_total),
            "f_total_cm": float(f_total_cm),
        },
    }


def _check_9539() -> dict[str, Any]:
    """SI base-unit [kg, m, s, A] dimensional algebra for 1 Tesla."""
    def sub(u: tuple[int, ...], v: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(a - b for a, b in zip(u, v))

    def add(u: tuple[int, ...], v: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(a + b for a, b in zip(u, v))

    kg, m, s, amp = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    newton = (1, 1, -2, 0)
    joule = (1, 2, -2, 0)
    volt = (1, 2, -3, -1)
    weber = (1, 2, -2, -1)
    tesla = (1, 0, -2, -1)
    dims = {
        "A_A*N/V": sub(add(amp, newton), volt),
        "B_kg*m/(A*s^2)": sub(add(kg, m), add(amp, (0, 0, 2, 0))),
        "C_N/(A*m)": sub(newton, add(amp, m)),
        "D_J/(A*s)": sub(joule, add(amp, s)),
        "E_Wb/m^2": sub(weber, (0, 2, 0, 0)),
        "F_J/(A*m^2)": sub(joule, add(amp, (0, 2, 0, 0))),
    }
    not_tesla = sorted(k[0] for k, v in dims.items() if v != tesla)
    eq_tesla = sorted(k[0] for k, v in dims.items() if v == tesla)
    passed = not_tesla == ["A", "B", "D"] and eq_tesla == ["C", "E", "F"]
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "si_dimensional_analysis_multiple_non_tesla_options",
        "metrics": {
            "not_equal_to_tesla": not_tesla,
            "equal_to_tesla": eq_tesla,
        },
    }


def _check_9573() -> dict[str, Any]:
    """Rayleigh group velocity ODE v_p - lam*(dv_p/dlam) = 2ac/lam invariant under +b vs -b."""
    c_val, a_val, b_val = 3.0e8, 0.25, 0.15
    eps = 1e-7
    max_err = 0.0
    for sign in (+1.0, -1.0):
        c_const = sign * b_val
        for lam in (0.3, 0.5, 0.8):
            def vp(x: float) -> float:
                n_idx = x / (a_val + c_const * x * x)
                return c_val / n_idx
            dvp = (vp(lam + eps) - vp(lam - eps)) / (2.0 * eps)
            vg = vp(lam) - lam * dvp
            expected = (2.0 * a_val * c_val) / lam
            max_err = max(max_err, abs(vg - expected) / expected)
    passed = max_err < 1e-9
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "rayleigh_ode_sign_invariance_both_a_and_c_solve",
        "metrics": {
            "max_relative_ode_residual": max_err,
        },
    }


def _check_9970() -> dict[str, Any]:
    """Exhaustive Coddington shape/position factor sign-convention check (n=1.6, |R|=15,30, s=120)."""
    n_idx = Fraction(16, 10)
    s_obj = Fraction(120, 1)
    pairs = []
    for s1 in (+1, -1):
        for s2 in (+1, -1):
            r1 = Fraction(15 * s1, 1)
            r2 = Fraction(30 * s2, 1)
            inv_f = (n_idx - 1) * (Fraction(1, 1) / r1 - Fraction(1, 1) / r2)
            f_len = Fraction(1, 1) / inv_f
            sigma = abs((r2 + r1) / (r2 - r1))
            pi_val = abs(2 * f_len / s_obj - 1)
            pairs.append((sigma, pi_val))
    impossible = all(not (sig == Fraction(1, 3) and pi_v == Fraction(1, 6)) for sig, pi_v in pairs)
    distinct = sorted({(str(sig), str(pi_v)) for sig, pi_v in pairs})
    passed = impossible and ("1/3", "13/18") in distinct and ("3", "1/6") in distinct
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "coddington_shape_position_physical_contradiction",
        "metrics": {
            "all_valid_abs_sigma_pi_pairs": distinct,
            "gold_claimed_pair": ["1/3", "1/6"],
        },
    }


def _check_10050() -> dict[str, Any]:
    """2D projectile range from moving platform R(theta) = (100/g)*sin(theta)*(5 + 50*cos(theta))."""
    g = 9.8

    def rng(deg: float) -> float:
        rad = math.radians(deg)
        return (100.0 / g) * math.sin(rad) * (5.0 + 50.0 * math.cos(rad))

    cos_opt = (-1.0 + math.sqrt(801.0)) / 40.0
    theta_opt = math.degrees(math.acos(cos_opt))
    r_opt = rng(theta_opt)
    r_45 = rng(45.0)
    r_49 = rng(49.0)
    passed = (
        abs(theta_opt - 46.9574) < 0.001
        and r_opt > r_45 > r_49
    )
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "moving_platform_projectile_range_optimum_46p96deg",
        "metrics": {
            "theta_opt_deg": round(theta_opt, 4),
            "R_opt_m": round(r_opt, 3),
            "R_45_m": round(r_45, 3),
            "R_49_gold_m": round(r_49, 3),
        },
    }


def _check_10201() -> dict[str, Any]:
    """He+ (Z=2) Bohr spectral series n1=1..4 wavenumber ranges using CODATA 2022."""
    r_he4 = 109722.273487  # cm^-1
    series = {}
    for n1 in (1, 2, 3, 4):
        wavenums = [4.0 * r_he4 * (1.0 / (n1 ** 2) - 1.0 / ((n1 + k) ** 2)) for k in range(1, 6)]
        series[f"n1={n1}"] = [round(wavenums[0], 1), round(wavenums[-1], 1)]
    first_pickering_nm = 1.0e7 / series["n1=4"][0]
    passed = (
        len(series) == 4
        and 329000.0 < series["n1=1"][0] < 330000.0
        and 9800.0 < series["n1=4"][0] < 9900.0
        and first_pickering_nm > 1000.0  # near-infrared, not visible
    )
    return {
        "passed": passed,
        "domain": "physics",
        "mechanism": "he_plus_bohr_series_underdetermined_without_n1",
        "metrics": {
            "series_first_and_fifth_cm_inv": series,
            "n1_4_first_line_nm": round(first_pickering_nm, 1),
        },
    }


COMPUTATIONAL_CHECKS: dict[str, Callable[[], dict[str, Any]]] = {
    "2953": _check_2953,
    "3243": _check_3243,
    "3344": _check_3344,
    "698": _check_698,
    "3671": _check_3671,
    "4089": _check_4089,
    "4091": _check_4091,
    "4188": _check_4188,
    "4220": _check_4220,
    "4438": _check_4438,
    "6969": _check_6969,
    "7170": _check_7170,
    "11461": _check_11461,
    "11505": _check_11505,
    "11515": _check_11515,
    "11979": _check_11979,
    "12222": _check_12222,
    "8300": _check_8300,
    "9276": _check_9276,
    "9353": _check_9353,
    "9539": _check_9539,
    "9573": _check_9573,
    "9970": _check_9970,
    "10050": _check_10050,
    "10201": _check_10201,
}


def run_all_checks(rows_path: Path, qid: str | None = None) -> tuple[int, dict[str, Any]]:
    raw = rows_path.read_bytes()
    rows = [json.loads(line) for line in raw.decode("utf-8").splitlines() if line.strip()]
    rows_by_qid = {str(r["target_id"]): r for r in rows}
    rows_sha256 = hashlib.sha256(raw).hexdigest()

    if qid is not None:
        if qid not in rows_by_qid:
            return 2, {"error": f"qid {qid} not found in {rows_path.name}"}
        if qid not in COMPUTATIONAL_CHECKS:
            return 0, {
                "scope": "computational_formula_verification",
                "upstream_corpus_replay": "NOT_VERIFIED",
                "rows_sha256": rows_sha256,
                "qid": qid,
                "status": "REQUIRES_DOMAIN_SOURCE_OR_CORPUS_INSPECTION",
            }
        res = COMPUTATIONAL_CHECKS[qid]()
        return (0 if res["passed"] else 1), {
            "scope": "computational_formula_verification",
            "upstream_corpus_replay": "NOT_VERIFIED",
            "rows_sha256": rows_sha256,
            "qid": qid,
            "erratum_id": rows_by_qid[qid]["erratum_id"],
            **res,
        }

    results = []
    passed_count = 0
    failed_count = 0
    for target_qid, fn in COMPUTATIONAL_CHECKS.items():
        if target_qid not in rows_by_qid:
            failed_count += 1
            results.append({"qid": target_qid, "passed": False, "error": "missing_from_errata_rows"})
            continue
        res = fn()
        if res["passed"]:
            passed_count += 1
        else:
            failed_count += 1
        results.append({
            "qid": target_qid,
            "erratum_id": rows_by_qid[target_qid]["erratum_id"],
            **res,
        })

    non_computational = sorted(
        (q for q in rows_by_qid if q not in COMPUTATIONAL_CHECKS),
        key=lambda x: int(x),
    )
    payload = {
        "scope": "computational_formula_verification",
        "upstream_corpus_replay": "NOT_VERIFIED",
        "rows_sha256": rows_sha256,
        "published_errata_rows": len(rows_by_qid),
        "computational_checked": len(COMPUTATIONAL_CHECKS),
        "computational_passed": passed_count,
        "computational_failed": failed_count,
        "domain_source_or_corpus_only": len(non_computational),
        "domain_source_or_corpus_qids": non_computational,
        "results": results,
    }
    return (0 if failed_count == 0 else 1), payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qid", default=None, help="Verify a single question_id")
    parser.add_argument("--json", action="store_true", help="Emit JSON summary")
    parser.add_argument(
        "--rows",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "errata_rows.jsonl",
    )
    args = parser.parse_args()
    code, payload = run_all_checks(args.rows, qid=args.qid)
    if args.json:
        print(json.dumps(payload, ensure_ascii=False, sort_keys=True))
    elif code == 2:
        parser.exit(2, payload["error"] + "\n")
    elif args.qid is not None:
        print(f"qid={args.qid}: {payload.get('status', 'PASS' if payload.get('passed') else 'FAIL')}")
    else:
        print(
            f"MMLU-Pro computational checks: {payload['computational_passed']}/{payload['computational_checked']} PASS "
            f"({payload['domain_source_or_corpus_only']}/{payload['published_errata_rows']} domain-source/corpus only; "
            f"upstream corpus replay: {payload['upstream_corpus_replay']})"
        )
    return code


if __name__ == "__main__":
    raise SystemExit(main())
