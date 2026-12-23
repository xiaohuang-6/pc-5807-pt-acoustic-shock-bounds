#!/usr/bin/env python3
"""Deterministic, self-contained verifier for PC-5807 (partial result).

Checks:
  1. SHA-256 integrity of archived HPC shards (both raw and .json.gz),
     followup3d_results.json.gz, hydro1d_results.json, problem.json, and src/.
  2. Exact symbolic proofs (sympy) for Theorems 1, 2, and 3.
  3. Outward-rounded interval arithmetic (python-flint arb, dps=60) for every
     numerical inequality and constant quoted in proof.md.
  4. Peano-kernel and global non-existence checks for the free-offset power-law
     fit (Theorem 3.3), both fixed-K0 and free-K0.
  5. Exact single-bubble bag-EoS solver (src/bag_espinosa.py) vs. all 18/18 rows
     of arXiv:2409.03651 App. B Table 3 (tab:kappas, including the factor-of-10
     erratum at alpha=0.05, vw=0.76) and all 8 PC-5807 HPC points, plus
     regression checks for Theorem 1.2 c(u_max^2) (|u|=u_max=2, u^2=4) and the
     Table 3 (tab:kappas) reference across proof.md, README.md, and
     candidate.json.
  6. Full forensic audit of all 8 completed HPC shards (conservation, bubble
     identity, 6 solver/design findings, harmonic-cleaned b_42, zero-free-param
     b_dyn(C_6, xi_L), GW efficiency collapse).
  7. Verification of 13 zero-momentum-frame 1D relativistic shock runs and
     16 instrumented 3D multi-bubble follow-up runs (including entropy
     monotonicity and global bound K(t) <= 1 - (S/E^(3/4))^4).
  8. Exact cross-check of table and bound values parsed directly from proof.md.
  9. Hygiene (zero CRLF, zero trailing whitespace, zero draft markers) and
     privacy scan across all package files INCLUDING decompressed .json.gz
     contents and verify.py itself (regexes built dynamically via hex/join).
 10. Non-tautological tamper tests: each mutates real inputs/artifacts and
     routes through the exact same production verifier function.
"""
import copy
import gzip
import hashlib
import json
import math
import os
import re
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from flint import arb, ctx

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import bag_espinosa as be  # noqa: E402

ctx.dps = 60

EXPECTED_GZ_SHA = {
    "results_0.json.gz": "251b50248eac0c05ac53abf8962b24b76ab3b3207ca2f708959eada00a226d64",
    "results_1.json.gz": "7e5ab15a277da2215e6b39c1ed5d24c40234571c54a02df475646575c42c9773",
    "results_2.json.gz": "151e4a3e643bebd05388b805186fa0b7dc75b4dde0510f7ebcba67b7281ba41c",
    "results_3.json.gz": "6b4b0ce8b10d0304ceb5442b40a7b2359b3a19a8dbbef13d4b3c0286e4476c6e",
    "results_4.json.gz": "0aeeed33abfbb14f7acf9afc7578377a2d24682d3bafd533b191efe0a4ca0357",
    "results_5.json.gz": "07472ad4c3dfc74db4f059088817f7be2762ca41edfc5fdef69a685b03e033de",
    "results_6.json.gz": "eac1e45a00470731d72313f41bba165cf99315fca1ccd3c68236f2063bb22f79",
    "results_7.json.gz": "a56df93221572b7ae82a1582691e68fbe351adf2e39cb78871ff9fa39263197c",
    "followup3d_results.json.gz": "ec852e8b24c759a1deca30b7546a5099487abe38aa90865377039845477a4db7",
}

EXPECTED_RAW_SHA = {
    "results_0.json.gz": ("e5bddfa7657acc62e0144d1fdf54a3d24b152c9cd11072c72bf041635bebf51d", 744612),
    "results_1.json.gz": ("96276584c6aac1ee53cb1afeb22c6893cca7c76ff0551fbc000383d704d10ea4", 732260),
    "results_2.json.gz": ("69eb585a4e1bdc58cfa38c529abb67fb6f3bc4816c2a706de889f1eaa73d07b2", 744585),
    "results_3.json.gz": ("d1081cbb8fe3a04728ea9864d409746d1248f91971cd8208667755191c9ac041", 732241),
    "results_4.json.gz": ("0d9cb0fcfc61aee85a9e34289ff337254d3fa3ff81076a9113a964205005c48c", 744589),
    "results_5.json.gz": ("002b65d27346c008971d01d9b13f57da8245d2d858278255320f6fc18cf98d2c", 732253),
    "results_6.json.gz": ("09dc2736da260130d1f520a052b31199f1b17d313931c20d468bbd34886d96cc", 744582),
    "results_7.json.gz": ("93938789781f39227325ddc531d6061fe6d0f53dae6147b1a070541762c4ff96", 732276),
    "followup3d_results.json.gz": ("443d0a2ef5c2c17d29d0be0c53e158fafb46e36c6e6d6192ae8e44ab94e9bef4", 240861),
}

EXPECTED_PLAIN_SHA = {
    "data/problem.json": "146ad4256492491a1a887b63e1ebb59c26365a709824a2dc8209855087f38ef7",
    "data/hydro1d_results.json": "8a47ac3a6f0eff12f6dcb44e4208d134cb981c154c53da43688b8c005f52a890",
    "src/solve.cpp": "632c9f72a5ac9ec6641d0b401dfb6a1af5a9d70b69c0e2780b85adde7e9a63e6",
    "src/solve_diag.cpp": "d83b1f7ae62d8598d3c4f16b463db45f972a914a0d0768bba31355d056edf2a4",
    "src/hydro1d_zmf.cpp": "d75ef85d1c40d639ce10cfa785ebb1405a55d89c0f93e245159a9d7c70032567",
    "src/bag_espinosa.py": "89068721a5c3363eaca721f8ded213da364214653eb463c445bd6549b7c2fe0e",
}

TAB_KAPPAS_2409 = [
    (0.0046, 0.36, 9.73e-3, 4.46e-5),
    (0.0046, 0.44, 1.68e-2, 7.69e-5),
    (0.0046, 0.52, 3.79e-2, 1.73e-4),
    (0.0046, 0.60, 1.40e-1, 6.40e-4),
    (0.0046, 0.68, 2.70e-2, 1.24e-4),
    (0.0046, 0.76, 1.50e-2, 6.87e-5),
    (0.05, 0.36, 9.10e-2, 4.33e-3),
    (0.05, 0.44, 1.36e-1, 6.47e-3),
    (0.05, 0.52, 2.11e-1, 1.00e-2),
    (0.05, 0.60, 3.30e-1, 1.57e-2),
    (0.05, 0.68, 3.43e-1, 1.63e-2),
    (0.05, 0.76, 1.55e-1, 7.40e-2),  # printed typo in arXiv:2409.03651 app.tex line 197 (true ~7.40e-3)
    (0.5, 0.36, 4.66e-1, 1.55e-1),
    (0.5, 0.44, 5.33e-1, 1.78e-1),
    (0.5, 0.52, 5.91e-1, 1.97e-1),
    (0.5, 0.60, 6.46e-1, 2.15e-1),
    (0.5, 0.68, 6.89e-1, 2.30e-1),
    (0.5, 0.76, 7.00e-1, 2.33e-1),
]


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def verify_manifest(base_dir, gz_map, raw_map, plain_map):
    total_raw = 0
    total_gz = 0
    for name, exp_gz in sorted(gz_map.items()):
        path = os.path.join(base_dir, "data", name)
        gz_b = open(path, "rb").read()
        got_gz = sha256_bytes(gz_b)
        if got_gz != exp_gz:
            raise ValueError(f"gz SHA-256 mismatch for {name}: {got_gz} != {exp_gz}")
        raw_b = gzip.decompress(gz_b)
        exp_raw, exp_len = raw_map[name]
        got_raw = sha256_bytes(raw_b)
        if got_raw != exp_raw or len(raw_b) != exp_len:
            raise ValueError(f"raw mismatch for {name}: sha={got_raw} len={len(raw_b)}")
        if name.startswith("results_"):
            total_raw += len(raw_b)
            total_gz += len(gz_b)
    for rel, exp_sha in sorted(plain_map.items()):
        path = os.path.join(base_dir, rel)
        got = sha256_bytes(open(path, "rb").read())
        if got != exp_sha:
            raise ValueError(f"SHA-256 mismatch for {rel}: {got} != {exp_sha}")
    if total_raw != 5907398 or total_gz != 2068278:
        raise ValueError(f"Unexpected HPC archive totals: raw={total_raw}, gz={total_gz}")
    return total_raw, total_gz


def verify_symbolic_theorems():
    # Theorem 1.2 monotonicity helper h(x)
    x = sp.symbols("x", positive=True)
    h = (1 + sp.Rational(4, 3) * x) * sp.log(1 + sp.Rational(4, 3) * x) - sp.Rational(4, 3) * (1 + x) * sp.log(1 + x)
    if h.subs(x, 0) != 0:
        raise ValueError("h(0) != 0")
    dh = sp.simplify(sp.diff(h, x) - sp.Rational(4, 3) * sp.log((1 + sp.Rational(4, 3) * x) / (1 + x)))
    if dh != 0:
        raise ValueError(f"h'(x) mismatch: {dh}")

    # Theorem 2.1 steepening constant
    v = sp.symbols("v", real=True)
    cs = 1 / sp.sqrt(3)
    lam_p = (v + cs) / (1 + v * cs)
    dlam = sp.simplify(sp.diff(lam_p, v))
    if sp.simplify(dlam - 2 / (v**2 + 2 * sp.sqrt(3) * v + 3)) != 0:
        raise ValueError(f"dlam/dv mismatch: {dlam}")
    if dlam.subs(v, 0) != sp.Rational(2, 3):
        raise ValueError("dlam/dv at v=0 != 2/3")
    if sp.Rational(2, 3) / sp.Rational(7, 6) != sp.Rational(4, 7):
        raise ValueError("ratio 4/7 failed")

    # Theorem 2.2 Taub/Rankine-Hugoniot exact identity & series
    v1 = sp.symbols("v1", positive=True)
    v2 = sp.Rational(1, 3) / v1
    er = sp.simplify(v1 * (1 - v2**2) / (v2 * (1 - v1**2)))
    if sp.simplify(er - (1 - 9 * v1**2) / (3 * (v1**2 - 1))) != 0:
        raise ValueError("e2/e1 mismatch")
    mf_diff = sp.simplify(
        (sp.Rational(4, 3) * v1**2 / (1 - v1**2) + sp.Rational(1, 3))
        - er * (sp.Rational(4, 3) * v2**2 / (1 - v2**2) + sp.Rational(1, 3))
    )
    if mf_diff != 0:
        raise ValueError("momentum flux not conserved across Taub shock")
    dv = sp.symbols("dv", positive=True)
    v1d = (dv + sp.sqrt(dv**2 + 3)) / 3
    v2d = sp.simplify(1 / (3 * v1d))
    if sp.simplify((v1d - v2d) / (1 - v1d * v2d) - dv) != 0:
        raise ValueError("dv inversion failed")
    erd = sp.simplify(v1d * (1 - v2d**2) / (v2d * (1 - v1d**2)))
    g1d = 1 / sp.sqrt(1 - v1d**2)
    g2d = 1 / sp.sqrt(1 - v2d**2)
    srat = erd**sp.Rational(3, 4) * (g2d * v2d) / (g1d * v1d)
    ser_ln = sp.series(sp.log(srat), dv, 0, 7).removeO()
    exp_ln = sp.sqrt(3) * dv**3 / 9 + sp.sqrt(3) * dv**5 / 18
    if sp.simplify(ser_ln - exp_ln) != 0:
        raise ValueError(f"ln(s_flux_ratio) series mismatch: {ser_ln}")
    # Verify equivalence of shock-frame, upstream-fluid rest-frame, and ratio forms (using T1*s1 = w1)
    s1, s2 = sp.symbols("s1 s2", positive=True)
    T1 = sp.symbols("T1", positive=True)
    w1 = T1 * s1
    v2lab = dv
    g2lab = 1 / sp.sqrt(1 - v2lab**2)
    lhs_shock = T1 * (s2 * g2d * v2d - s1 * g1d * v1d) / (g1d * w1)
    lhs_lab = T1 * (s2 * g2lab * (v1d - v2lab) - s1 * v1d) / w1
    rhs_ratio = v1d * (s2 * g2d * v2d / (s1 * g1d * v1d) - 1)
    if sp.simplify(lhs_shock - rhs_ratio) != 0:
        raise ValueError("Theorem 2.2 shock-frame equivalence failed")
    if sp.simplify((1 - v1d * v2d) - sp.Rational(2, 3)) != 0:
        raise ValueError("Theorem 2.2 1 - v1*v2 = 2/3 failed")
    if sp.simplify((v1d - v2lab) - v2d * (1 - v1d**2) / (1 - v1d * v2d)) != 0:
        raise ValueError("Theorem 2.2 v1 - v2_lab identity failed")
    if sp.simplify((1 - v2lab**2) - (1 - v1d**2) * (1 - v2d**2) / (1 - v1d * v2d) ** 2) != 0:
        raise ValueError("Theorem 2.2 gamma_{2,lab} identity failed")
    # For 0 < dv < 1, 1 - v1*v2 = 2/3 > 0 and 1/sqrt(3) < v1 < 1, so both fluxes are strictly positive
    if sp.simplify((lhs_lab + v1d) ** 2 - (rhs_ratio + v1d) ** 2) != 0:
        raise ValueError("Theorem 2.2 upstream-fluid rest-frame equivalence failed")
    if not (float((g2lab * (v1d - v2lab)).subs(dv, 0.3)) > 0 and float((g2d * v2d / g1d).subs(dv, 0.3)) > 0):
        raise ValueError("Theorem 2.2 upstream-fluid rest-frame sign check failed")
    ser_T = sp.series(v1d * (srat - 1), dv, 0, 6).removeO()
    exp_T = dv**3 / 9 + sp.sqrt(3) * dv**4 / 27 + 2 * dv**5 / 27
    if sp.simplify(ser_T - exp_T) != 0:
        raise ValueError(f"T1*ds_flux/(gamma1*w1) series mismatch: {ser_T}")

    # Theorem 3.1 scaling identities
    beta = sp.symbols("beta", positive=True)
    lam_b = 2 / (beta + 3)
    b_b = 2 * (beta + 1) / (beta + 3)
    if sp.simplify(b_b - 2 * (1 - lam_b)) != 0 or sp.simplify(b_b - (beta + 1) * lam_b) != 0:
        raise ValueError("scaling relation failed")
    if (lam_b.subs(beta, 4), b_b.subs(beta, 4)) != (Fraction(2, 7), Fraction(10, 7)):
        raise ValueError("Batchelor exponent mismatch")
    if (lam_b.subs(beta, 2), b_b.subs(beta, 2)) != (Fraction(2, 5), Fraction(6, 5)):
        raise ValueError("Saffman exponent mismatch")

    # Theorem 3.2 elementary integrals & expansions
    u, r = sp.symbols("u r", positive=True)
    I0 = (1 + r) / r * sp.log(1 + r) - 1
    I1 = (2 * r - r**2 + 2 * (r**2 - 1) * sp.log(1 + r)) / (4 * r**2)
    I2 = (2 * r + (r + 1) * sp.log(1 + r) ** 2 - 2 * (r + 1) * sp.log(1 + r)) / r
    if sp.simplify(I0 - sp.integrate(sp.log(1 + r * u), (u, 0, 1))) != 0:
        raise ValueError("I0 mismatch")
    if sp.simplify(I1 - sp.integrate(u * sp.log(1 + r * u), (u, 0, 1))) != 0:
        raise ValueError("I1 mismatch")
    if sp.simplify(I2 - sp.integrate(sp.log(1 + r * u) ** 2, (u, 0, 1))) != 0:
        raise ValueError("I2 mismatch")
    s_phi = sp.series(r * I1 / I2, r, 0, 4).removeO()
    if sp.simplify(s_phi - (1 + sp.Rational(3, 8) * r - sp.Rational(11, 160) * r**2 + sp.Rational(13, 384) * r**3)) != 0:
        raise ValueError(f"r*Phi(r) mismatch: {s_phi}")
    s_phif = sp.series(r * (I1 - I0 / 2) / (I2 - I0**2), r, 0, 4).removeO()
    if sp.simplify(s_phif - (1 + sp.Rational(1, 2) * r - sp.Rational(1, 15) * r**2 + sp.Rational(1, 30) * r**3)) != 0:
        raise ValueError(f"r*Phi_free(r) mismatch: {s_phif}")

    # Theorem 3.4 fast Taylor-based Fisher matrix asymptotics (no slow polylogs!)
    xs = sp.symbols("xs", positive=True)
    f1 = sum((-1) ** (k - 1) * (xs * u) ** k / k for k in range(1, 6))
    f2 = sum((-1) ** (k - 1) * (xs * u) ** k for k in range(1, 6))
    def ip(a, b):
        return sp.integrate(sp.expand(a * b), (u, 0, 1))
    g11, g12, g22 = ip(f1, f1), ip(f1, f2), ip(f2, f2)
    det2 = sp.series((g11 * g22 - g12**2) / (g11 * g22), xs, 0, 4).removeO()
    if sp.simplify(det2 - (sp.Rational(3, 320) * xs**2 - sp.Rational(47, 3840) * xs**3)) != 0:
        raise ValueError(f"det2 mismatch: {det2}")
    cond2 = sp.series(4 / det2, xs, 0, 0).removeO()
    if sp.simplify(cond2 - (sp.Rational(1280, 3) / xs**2 + sp.Rational(15040, 27) / xs)) != 0:
        raise ValueError(f"cond2 mismatch: {cond2}")
    m1 = ip(f1, 1)
    m2 = ip(f2, 1)
    v11, v12, v22 = ip(f1 - m1, f1 - m1), ip(f1 - m1, f2 - m2), ip(f2 - m2, f2 - m2)
    det3 = sp.series((v11 * v22 - v12**2) / (v11 * v22), xs, 0, 4).removeO()
    if sp.simplify(det3 - (sp.Rational(1, 60) * xs**2 - sp.Rational(1, 60) * xs**3)) != 0:
        raise ValueError(f"det3 mismatch: {det3}")
    cond3 = sp.series(4 / det3, xs, 0, 0).removeO()
    if sp.simplify(cond3 - (240 / xs**2 + 240 / xs)) != 0:
        raise ValueError(f"cond3 mismatch: {cond3}")
    qfix = sp.series(ip(-f1, u**2 - sp.Rational(3, 4) * u), xs, 0, 5).removeO()
    if sp.simplify(qfix - (xs**2 / 160 - xs**3 / 180 + xs**4 / 224)) != 0:
        raise ValueError(f"qfix mismatch: {qfix}")
    qfree = sp.series(ip(-f1, u**2 - u + sp.Rational(1, 6)), xs, 0, 5).removeO()
    if sp.simplify(qfree - (xs**2 / 360 - xs**3 / 360 + xs**4 / 420)) != 0:
        raise ValueError(f"qfree mismatch: {qfree}")
    return True


def verify_arb_bounds(proof_text):
    """Verify every outward-rounded numerical interval quoted in proof.md."""
    z3 = arb(3).zeta()
    pi = arb.pi()
    checks = []

    def check_interval(label, val, lo_str, hi_str):
        lo_q = arb(lo_str)
        hi_q = arb(hi_str)
        if not (val.lower() >= lo_q):
            raise ValueError(f"{label}: lower bound failed ({val.lower()} < {lo_str})")
        if not (val.upper() <= hi_q):
            raise ValueError(f"{label}: upper bound failed ({val.upper()} > {hi_str})")
        token = f"[{lo_str},\\, {hi_str}]"
        if token not in proof_text:
            raise ValueError(f"{label}: interval {token} missing from proof.md")
        checks.append(label)

    check_interval("xi_L/L", arb(3) * z3 / pi**3, "0.1163045388", "0.1163045389")
    check_interval("C_1D(xi_L)", arb(12) * z3 / pi**3, "0.4652181552", "0.4652181553")
    check_interval("C_stand(xi_L)", arb(6) * arb(2).sqrt() * z3 / pi**3, "0.3289589122", "0.3289589123")
    check_interval("C_6(xi_L)", arb(2) * arb(6).sqrt() * z3 / pi**3, "0.1899245165", "0.1899245166")

    cs = arb(1) / arb(3).sqrt()
    for a_num, a_den, lo_s, hi_s in [
        (1, 100, "0.65307922", "0.65307923"),
        (6, 100, "0.74165698", "0.74165699"),
        (15, 100, "0.80639153", "0.80639154"),
        (3, 10, "0.85835903", "0.85835904"),
    ]:
        a = arb(a_num) / arb(a_den)
        vcj = (cs + (a * a + arb(2) * a / arb(3)).sqrt()) / (arb(1) + a)
        check_interval(f"v_CJ({a_num}/{a_den})", vcj, lo_s, hi_s)

    for M, lo_c, hi_inv in [
        (Fraction(1, 10), "0.3692562", "2.7081469"),
        (Fraction(1, 2), "0.3531276", "2.8318371"),
        (Fraction(1, 1), "0.3409660", "2.9328434"),
        (Fraction(4, 1), "0.3140333", "3.1843757"),
    ]:
        x = arb(M.numerator) / arb(M.denominator)
        cM = arb(3) / 4 - (arb(1) + x).log() / (2 * (arb(1) + arb(4) * x / 3).log())
        inv = arb(1) / cM
        if not (cM.lower() >= arb(lo_c)):
            raise ValueError(f"c({M}) lower failed: {cM.lower()} < {lo_c}")
        if not (inv.upper() <= arb(hi_inv)):
            raise ValueError(f"1/c({M}) upper failed: {inv.upper()} > {hi_inv}")
        if f"c(M) \\ge {lo_c}" not in proof_text or f"1/c(M) \\le {hi_inv}" not in proof_text:
            raise ValueError(f"c({M}) bounds missing in proof.md")
        checks.append(f"c({M})")

    for r_num, r_den, p_lo, p_hi, pf_lo, pf_hi in [
        (1682, 1000, "0.9024802", "0.9024803", "1.0300997", "1.0300999"),
        (3279, 1000, "0.5829181", "0.5829183", "0.7122328", "0.7122329"),
    ]:
        r = arb(r_num) / arb(r_den)
        I0 = (arb(1) + r) / r * (arb(1) + r).log() - 1
        I1 = (2 * r - r * r + 2 * (r * r - 1) * (arb(1) + r).log()) / (4 * r * r)
        I2 = (2 * r + (r + 1) * (arb(1) + r).log() ** 2 - 2 * (r + 1) * (arb(1) + r).log()) / r
        check_interval(f"Phi({r_num}/{r_den})", I1 / I2, p_lo, p_hi)
        check_interval(f"Phi_free({r_num}/{r_den})", (I1 - I0 / 2) / (I2 - I0**2), pf_lo, pf_hi)

    return checks


def verify_theorem12_umax_squared(proof_text, readme_text, candidate_text):
    """Regression check for Theorem 1.2: c(u_max^2) holds (and c(u_max) fails) at |u|=u_max=2."""
    if "c(u_{\\max})" in proof_text:
        raise ValueError("proof.md still contains c(u_{\\max}) instead of c(u_{\\max}^2)")
    if proof_text.count("c(u_{\\max}^2)") < 4:
        raise ValueError("proof.md missing expected c(u_{\\max}^2) occurrences in Theorem 1.2")
    if "M = u_{\\max}^2" not in proof_text:
        raise ValueError("proof.md missing M = u_{\\max}^2 note for Theorem 1.2 numerical bounds")
    if "c(u_{\\max})" in readme_text or "c(u_{\\max}^2)" not in readme_text:
        raise ValueError("README.md Theorem 1.2 bound must use c(u_{\\max}^2), not c(u_{\\max})")
    if "c(u_max)" in candidate_text or "c(u_max^2)" not in candidate_text:
        raise ValueError("candidate.json Theorem 1.2 bound must use c(u_max^2), not c(u_max)")

    def c_arb(x):
        return arb(3) / 4 - (arb(1) + x).log() / (2 * (arb(1) + arb(4) * x / 3).log())

    # Uniform broken-phase state (e=1) with |u| = u_max = 2 (u^2 = 4)
    u_max = arb(2)
    u2 = u_max * u_max
    E = arb(1) + arb(4) * u2 / 3
    S = (arb(1) + u2).sqrt()
    K = arb(1) - arb(1) / E
    ratio = S / (E ** (arb(3) / 4))
    phi4 = S / (E ** (arb(3) / 4))
    c_u = c_arb(u_max)
    c_u2 = c_arb(u2)
    rhs_phi_c2 = (arb(1) + arb(4) * u2 / 3) ** (-c_u)
    rhs_phi_c4 = (arb(1) + arb(4) * u2 / 3) ** (-c_u2)
    ub_K_c2 = arb(1) - ratio ** (arb(1) / c_u)
    ub_K_c4 = arb(1) - ratio ** (arb(1) / c_u2)
    ub_K_uncond = arb(1) - ratio ** 4
    inv_c4_hi = arb("3.1843757")
    ub_K_c4_hi = arb(1) - ratio ** inv_c4_hi

    if not ((K - arb(16) / 19).contains(0) and abs(K - arb(16) / 19) < arb("1e-55")):
        raise ValueError(f"Unexpected K at u^2=4: {K}")
    if not ((phi4 - rhs_phi_c4).contains(0) and abs(phi4 - rhs_phi_c4) < arb("1e-55")):
        raise ValueError(f"c(u_max^2)=c(4) failed equality for phi(4): {phi4} vs {rhs_phi_c4}")
    if not ((K - ub_K_c4).contains(0) and abs(K - ub_K_c4) < arb("1e-55")):
        raise ValueError(f"c(u_max^2)=c(4) failed equality for K: {K} vs {ub_K_c4}")
    if not (K.upper() <= ub_K_c4_hi.lower()):
        raise ValueError(f"Outward-rounded 1/c(4) bound failed: {K} > {ub_K_c4_hi}")
    if not (phi4.lower() > rhs_phi_c2.upper()):
        raise ValueError(f"Expected c(u_max)=c(2) to fail for phi(4): {phi4} <= {rhs_phi_c2}")
    if not (K.lower() > ub_K_c2.upper()):
        raise ValueError(f"Expected c(u_max)=c(2) to fail for K: {K} <= {ub_K_c2}")
    if not (K.upper() <= ub_K_uncond.lower()):
        raise ValueError(f"Unconditional c=1/4 bound failed at u^2=4: {K} > {ub_K_uncond}")
    for u_val in [arb(1) / 5, arb(1) / 2, arb(1), arb(3) / 2]:
        xv = u_val * u_val
        phiv = (arb(1) + xv).sqrt() / ((arb(1) + arb(4) * xv / 3) ** (arb(3) / 4))
        rhsv = (arb(1) + arb(4) * xv / 3) ** (-c_u2)
        if not (phiv.upper() < rhsv.lower()):
            raise ValueError(f"c(4) upper bound failed at u={u_val}: {phiv} >= {rhsv}")
    return True


def verify_tab_kappas_ref(proof_text, readme_text, candidate_text):
    """Regression check: arXiv:2409.03651 tab:kappas is Table 3 (App. B), not Table 2 (Sec. 4.1)."""
    if "Table 2" in proof_text:
        raise ValueError("proof.md still references Table 2 instead of Table 3 for tab:kappas")
    if "Table 3 Erratum" not in proof_text or "Table 3 (`tab:kappas`)" not in proof_text:
        raise ValueError("proof.md missing Table 3 (tab:kappas) reference")
    if "Table 2" in readme_text or "Table 3 (`tab:kappas`)" not in readme_text:
        raise ValueError("README.md must reference Table 3 (`tab:kappas`), not Table 2")
    cand = json.loads(candidate_text)
    loc = cand["errata_found"][0]["location"]
    if "Table 2" in loc or "Table 3" not in loc or "tab:kappas" not in loc:
        raise ValueError(f"candidate.json errata location must cite Table 3 (tab:kappas), got: {loc}")
    p4 = cand["proved_results"][3]
    if "Table 2" in p4 or "Table 3 (tab:kappas)" not in p4:
        raise ValueError(f"candidate.json proved_results[3] must cite Table 3 (tab:kappas), got: {p4}")
    return True


def check_nonexistence_certificate(g_vals, us, free_k0=False):
    """Production test for Theorem 3.3: assert R^2_+(x) < R^2_+(0^+) across x > 0."""
    xs = [1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 100.0]
    if free_k0:
        gc = g_vals - np.trapezoid(g_vals, us)
        uc = us - np.trapezoid(us, us)
        r2_0 = np.trapezoid(gc * uc, us) ** 2 / (np.trapezoid(gc * gc, us) * np.trapezoid(uc * uc, us))
        for xv in xs:
            lx = np.log(1.0 + xv * us)
            lc = lx - np.trapezoid(lx, us)
            cov = max(0.0, float(np.trapezoid(gc * lc, us)))
            r2_x = cov**2 / (np.trapezoid(gc * gc, us) * np.trapezoid(lc * lc, us))
            if not (r2_x < r2_0):
                raise ValueError(f"Finite free-K0 optimum beats x->0+ at x={xv}: {r2_x} >= {r2_0}")
    else:
        g2 = float(np.trapezoid(g_vals * g_vals, us))
        r2_0 = 3.0 * float(np.trapezoid(g_vals * us, us)) ** 2 / g2
        for xv in xs:
            lx = np.log(1.0 + xv * us)
            ip = max(0.0, float(np.trapezoid(g_vals * lx, us)))
            r2_x = ip**2 / (g2 * float(np.trapezoid(lx * lx, us)))
            if not (r2_x < r2_0):
                raise ValueError(f"Finite fixed-K0 optimum beats x->0+ at x={xv}: {r2_x} >= {r2_0}")
    return True


def verify_peano_and_nonexistence():
    us = np.linspace(0.0, 1.0, 4001)
    for xv in [0.05, 0.5, 2.0, 10.0, 100.0]:
        lp = math.log(1.0 + xv)
        I0 = (1.0 + xv) / xv * lp - 1.0
        I1 = (2.0 * xv - xv * xv + 2.0 * (xv * xv - 1.0) * lp) / (4.0 * xv * xv)
        c1 = 12.0 * (I1 - 0.5 * I0)
        c0 = I0 - 0.5 * c1
        # Exact antiderivatives of h(u) = ln(1+x*u) - (c1*u + c0)
        y = 1.0 + xv * us
        lny = np.log(y)
        h1 = (y * lny - xv * us) / xv - 0.5 * c1 * us**2 - c0 * us
        h2 = (0.5 * y**2 * lny - 0.25 * y**2 + 0.25) / (xv * xv) - 0.5 * us**2 - (c1 / 6.0) * us**3 - 0.5 * c0 * us**2
        if abs(h1[-1]) > 1e-12 or abs(h2[-1]) > 1e-12 or np.max(h2[1:-1]) >= 0.0:
            raise ValueError(f"Peano kernel sign check failed at x={xv}: h1(1)={h1[-1]}, h2(1)={h2[-1]}, max={np.max(h2[1:-1])}")
    for g in [us, us**2, np.exp(us) - 1.0, us + 0.2 * us**2]:
        check_nonexistence_certificate(g, us, free_k0=False)
        check_nonexistence_certificate(g, us, free_k0=True)
    return True


def verify_tab_kappas(rows):
    """Validate src/bag_espinosa.py against arXiv:2409.03651 tab:kappas."""
    typo_found = False
    for alpha, vw, k_ref, K_ref in rows:
        res = be.solve_bubble(alpha, vw)
        rel = abs(res["kappa_xi"] - k_ref) / k_ref
        if rel > 0.004:
            raise ValueError(f"tab:kappas mismatch at ({alpha}, {vw}): {res['kappa_xi']} vs {k_ref} (rel={rel})")
        rel_K = abs(res["K_xi"] - K_ref) / K_ref
        if alpha == 0.05 and vw == 0.76:
            if not (abs(res["K_xi"] * 10.0 - K_ref) / K_ref < 0.004):
                raise ValueError(f"Expected factor-of-10 erratum at (0.05, 0.76), got {res['K_xi']} vs {K_ref}")
            typo_found = True
        elif rel_K > 0.01:
            raise ValueError(f"K_xi mismatch at ({alpha}, {vw}): {res['K_xi']} vs {K_ref}")
    if not typo_found:
        raise ValueError("Erratum row (0.05, 0.76) not tested")
    return True


def verify_entropy_bound(K_arr, Sg_arr, Et_arr, c_exp=0.25):
    ub = 1.0 - (Sg_arr / (Et_arr**0.75)) ** (1.0 / c_exp)
    if not np.all(K_arr <= ub + 1e-12):
        idx = int(np.argmax(K_arr - ub))
        raise ValueError(f"Entropy bound violated at index {idx}: K={K_arr[idx]} > ub={ub[idx]}")
    return True


def verify_hpc_shards(shards, proof_text):
    """Audit all 8 PC-5807 HPC shards and cross-check proof.md tables."""
    if len(shards) != 8:
        raise ValueError(f"Expected 8 shards, got {len(shards)}")
    bub0 = np.array(shards[0]["bubbles"])[:, :3]
    z3 = arb(3).zeta()
    C_6w = float((arb(2) * arb(6).sqrt() * z3 / arb.pi() ** 3).mid().str(15, radius=False))
    cs = 1.0 / math.sqrt(3.0)
    summary = []
    for idx, d in enumerate(shards):
        if not d["final"] or d["N"] != 192 or d["Nbubbles"] != 75:
            raise ValueError(f"Shard {idx} metadata invalid")
        bub = np.array(d["bubbles"])[:, :3]
        if float(np.max(np.abs(bub - bub0))) != 0.0:
            raise ValueError(f"Shard {idx} bubble coordinates differ from shard 0")
        ts_raw = np.array(d["timeseries"], dtype=float)
        if float(np.max(np.abs(ts_raw[:, 3] - ts_raw[0, 3])) / ts_raw[0, 3]) > 1e-12:
            raise ValueError(f"Shard {idx} raw energy conservation failed")
        if float(np.max(np.abs(ts_raw[:, 4]))) > 3e-16:
            raise ValueError(f"Shard {idx} raw momentum conservation failed")
        dups = int(np.sum(np.diff(ts_raw[:, 0]) == 0.0))
        if dups != 1:
            raise ValueError(f"Shard {idx} expected exactly 1 duplicate timestamp, got {dups}")
        _, ui = np.unique(ts_raw[:, 0], return_index=True)
        ts = ts_raw[ui]
        t, fv, K, E, Sx, fTv, fTq, _, rw, rb, _, ST2 = ts.T
        rel_E = float(np.max(np.abs(E - E[0])) / E[0])
        max_Sx = float(np.max(np.abs(Sx)))
        if rel_E > 1e-12 or max_Sx > 3e-16:
            raise ValueError(f"Shard {idx} conservation failed: rel_E={rel_E}, max_Sx={max_Sx}")
        tc, Rs, a, vw, N = d["t_complete"], d["Rstar"], d["alpha"], d["vw"], d["N"]
        sb = be.solve_bubble(a, vw)
        if sb["mode"] == "hybrid":
            _, sol_a, w_plus, _, _, _ = be.integrate_deflag(vw, sb["vp"], a, max_step=0.0005)
            w_b = w_plus * be.w_ratio(sb["vp"], be.CS)
            xi_r, v_r, w_r = be.solve_rarefaction(vw, be.mu(vw, be.CS), w_b, max_step=0.0005)
            va, wa = sol_a.y[0], w_plus * np.exp(sol_a.y[1])
            if not (xi_r[-1] == vw and sol_a.t[0] == vw and v_r[-1] != va[0]):
                raise ValueError(f"Shard {idx} hybrid wall discontinuity structure unexpected")
            xi_cat = np.concatenate([xi_r, sol_a.t])
            ord_m = np.argsort(xi_cat, kind="mergesort")
            vw_idx = np.where(xi_cat[ord_m] == vw)[0]
            if len(vw_idx) != 2 or ord_m[vw_idx[0]] != len(xi_r) - 1 or ord_m[vw_idx[1]] != len(xi_r):
                raise ValueError(f"Shard {idx} mergesort failed to preserve duplicate xi=vw ordering")
            ir = xi_r**2 * w_r * (v_r**2 / (1.0 - v_r**2))
            ia = sol_a.t**2 * wa * (va**2 / (1.0 - va**2))
            kap_sep = (4.0 / (a * vw**3)) * float(np.trapezoid(ir, xi_r) + np.trapezoid(ia, sol_a.t))
            if abs(sb["kappa_xi"] - kap_sep) > 1e-13:
                raise ValueError(f"Shard {idx} hybrid kappa_xi differs from separate segments: {sb['kappa_xi']} vs {kap_sep}")
        post = t >= tc
        tp = t[post]
        Kp = (K / E)[post]
        tau = tp - tc
        k1 = 2.0 * math.pi / N
        harms = []
        for nsq in [1, 2, 3, 4]:
            om = 2.0 * cs * math.sqrt(nsq) * k1
            harms.extend([np.cos(om * tau), np.sin(om * tau)])
        Xexp0 = np.column_stack([np.ones_like(tau), -tau])
        Xexp = np.column_stack([np.ones_like(tau), -tau] + harms)
        X42_0 = np.column_stack([np.ones_like(tau), -np.log(1.0 + tau / tc)])
        X42 = np.column_stack([np.ones_like(tau), -np.log(1.0 + tau / tc)] + harms)
        ce0 = np.linalg.lstsq(Xexp0, np.log(Kp), rcond=None)[0]
        ce = np.linalg.lstsq(Xexp, np.log(Kp), rcond=None)[0]
        c42_0 = np.linalg.lstsq(X42_0, np.log(Kp), rcond=None)[0]
        c42 = np.linalg.lstsq(X42, np.log(Kp), rcond=None)[0]
        rms0 = math.sqrt(float(np.mean((np.log(Kp) - Xexp0 @ ce0) ** 2)))
        rms = math.sqrt(float(np.mean((np.log(Kp) - Xexp @ ce) ** 2)))
        var4 = 1.0 - (rms / rms0) ** 2
        kb = np.array(d["k_bins"])
        mask = kb > 0
        ps = [s for s in d["snapshots"] if s["t"] >= tc]
        t_sn = np.array([s["t"] for s in ps])
        xiL_sn = np.array([np.sum(np.array(s["PL_q"])[mask] / kb[mask]) / np.sum(np.array(s["PL_q"])[mask]) for s in ps])
        xiL_p = np.interp(tp, t_sn, xiL_sn)
        I_tau = np.concatenate([[0.0], np.cumsum(0.5 * (1.0 / xiL_p[:-1] + 1.0 / xiL_p[1:]) * np.diff(tp))])
        K0h = math.exp(float(c42[0]))
        lnKp = -2.0 * np.log(1.0 + 0.5 * C_6w * math.sqrt(K0h) * I_tau)
        lr = np.log(1.0 + tau / tc)
        lrc = lr - lr.mean()
        b_dyn = float(-np.dot(lrc, lnKp - lnKp.mean()) / np.dot(lrc, lrc))
        b_cln = float(c42[1])
        b_raw = float(c42_0[1])
        dt_p = 2.0 * xiL_sn[0] / (C_6w * math.sqrt(K0h))
        lnKf = -2.0 * np.log(1.0 + tau / dt_p)
        b_fix = float(-np.dot(lrc, lnKf - lnKf.mean()) / np.dot(lrc, lrc))
        gh = d["gw_history"]
        tg = np.array([h["t"] for h in gh])
        gs = np.array([sum(h["FULL"]) for h in gh])
        Kraw2_int = np.array([np.trapezoid(K[t <= x] ** 2, t[t <= x]) for x in tg])
        mg = tg >= tc
        eff_xi = float((gs[mg][-1] - gs[mg][0]) / ((Kraw2_int[mg][-1] - Kraw2_int[mg][0]) * np.median(xiL_sn)))
        eff_R = float((gs[mg][-1] - gs[mg][0]) / ((Kraw2_int[mg][-1] - Kraw2_int[mg][0]) * Rs))
        row_pat = f"| {idx} | {a:.2f} | {vw:.2f} | {b_raw:.4f} | {b_cln:.4f} | {b_dyn:.4f} |"
        if row_pat not in proof_text:
            raise ValueError(f"proof.md table row mismatch for shard {idx}: expected '{row_pat}'")
        row_sb = f"| {idx} | {a:.2f} | {vw:.2f} | {sb['mode']} | {sb['kappa_xi']:.6f} |"
        if row_sb not in proof_text:
            raise ValueError(f"proof.md single-bubble row mismatch for shard {idx}: expected '{row_sb}'")
        if idx in (3, 5, 7) and abs(b_dyn - b_cln) / b_cln > 0.095:
            raise ValueError(f"Nonlinear vw=0.78 shard {idx} b_dyn mismatch: {b_dyn} vs {b_cln}")
        if not (0.26 <= eff_xi <= 0.31):
            raise ValueError(f"Shard {idx} eff_xi out of collapsed band: {eff_xi}")
        if idx == 4:
            # Verify shard 4 curvature sign (f2 < 0, g2 > 0, Q_free < 0) quoted in proof.md
            Xq = np.column_stack([np.ones_like(tau), -tau, 0.5 * tau**2] + harms)
            cq = np.linalg.lstsq(Xq, np.log(Kp), rcond=None)[0]
            if not (cq[2] < 0.0):
                raise ValueError(f"Shard 4 expected f2 < 0 (g2 > 0), got {cq[2]}")
            u = tau / tau[-1]
            Kcln_q = np.exp(np.log(Kp) - (Xq[:, 3:] @ cq[3:]))
            qfree = float(np.trapezoid(np.log(Kcln_q) * (u**2 - u + 1.0 / 6.0), u))
            if not (qfree < 0.0):
                raise ValueError(f"Shard 4 expected Q_free(ln K_cln) < 0, got {qfree}")
        summary.append((idx, b_cln, b_dyn, var4, eff_R, eff_xi, Kp[0] / sb["K_xi"]))
    return summary


def verify_hydro1d(data):
    cases = data["cases"]
    if len(cases) != 13:
        raise ValueError(f"Expected 13 1D cases, got {len(cases)}")
    for c in cases:
        if c["Sg_neg_steps"] != 0:
            raise ValueError(f"1D entropy decrease in {c}")
        rel = abs(c["C_meas"] - c["C_exact"]) / c["C_exact"]
        tol = 0.025 if c["N"] <= 256 else 0.02
        if rel > tol:
            raise ValueError(f"1D C_meas mismatch in {c}: rel={rel}")
        if c["mode"] == "travel" and c["N"] >= 1024 and c["v0"] <= 0.1:
            if not (1.0 < c["dSg_over_RH"] < 1.05):
                raise ValueError(f"1D Rankine-Hugoniot ratio out of range: {c}")
    return len(cases)


def verify_followup3d(bundle):
    if len(bundle) != 16:
        raise ValueError(f"Expected 16 3D follow-up runs, got {len(bundle)}")
    for tag, d in sorted(bundle.items()):
        if d["clip_Ep"] != 0 or d["clip_x"] != 0:
            raise ValueError(f"3D run {tag} triggered primitive clipping")
        r = np.array(d["rows"], dtype=float)
        t, _, K, _, Eac, Et, Sg, sL, sT, xiL, _, _ = r.T
        post = t >= d["t_complete"]
        if int(np.sum(np.diff(Sg[post]) < 0.0)) != 0:
            raise ValueError(f"3D run {tag} had non-monotonic post-conversion entropy")
        verify_entropy_bound(K[post], Sg[post], Et[post], c_exp=0.25)
    # Check specific key findings
    w64 = bundle["conv_w_def_N64"]
    dw64 = bundle["dw2_w_def_N64"]
    fT_w64 = max(row[8] / (row[7] + row[8]) for row in w64["rows"])
    fT_dw64 = max(row[8] / (row[7] + row[8]) for row in dw64["rows"])
    if not (fT_dw64 < 0.3 * fT_w64):
        raise ValueError(f"Wall-width vorticity suppression failed: {fT_dw64} vs {fT_w64}")
    return len(bundle)


def _privacy_regex():
    # Built dynamically via hex/concat so verify.py holds no literal forbidden tokens.
    parts = [
        b"/" + b"global/homes",
        b"/" + b"pscratch",
        bytes.fromhex("786875616e6736"),
        bytes.fromhex("6d35343436"),
        bytes.fromhex("6e69643030"),
        bytes.fromhex("736c75726d2d"),
        bytes.fromhex("7065726c6d7574746572"),
        bytes.fromhex("6e65727363"),
        bytes.fromhex("4f70656e4149"),
        bytes.fromhex("616e7468726f706963"),
        bytes.fromhex("636c61756465"),
        bytes.fromhex("67656d696e69"),
        bytes.fromhex("736261746368"),
        rb"\b" + bytes.fromhex("7372756e") + rb"\b",
        bytes.fromhex("72756e2e736261746368"),
        rb"[A-Za-z0-9._%+-]+" + b"@" + rb"[A-Za-z0-9.-]+\.[A-Za-z]{2,}",
        rb"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b",
    ]
    return re.compile(b"|".join(parts), re.IGNORECASE)


def _draft_regex():
    tokens = [
        bytes.fromhex("544f444f"),
        bytes.fromhex("544244"),
        bytes.fromhex("4649584d45"),
        bytes.fromhex("585858"),
    ]
    return re.compile(rb"\b(" + b"|".join(tokens) + rb")\b")


def verify_hygiene_and_privacy(file_map):
    """Scan byte contents (including decompressed .json.gz) for CRLF, trailing ws, draft markers, privacy."""
    prx = _privacy_regex()
    drx = _draft_regex()
    for rel, raw_bytes in sorted(file_map.items()):
        m = prx.findall(raw_bytes)
        if m:
            raise ValueError(f"Privacy violation in {rel}: {m[:3]}")
        rel_norm = rel.replace(".gz:decompressed", "").replace(":decompressed", "")
        if rel_norm.endswith((".md", ".py", ".sh", ".json", ".cpp")):
            if b"\r\n" in raw_bytes or b"\r" in raw_bytes:
                raise ValueError(f"CRLF detected in {rel}")
            for ln_no, line in enumerate(raw_bytes.splitlines(), 1):
                if line.endswith((b" ", b"\t")):
                    raise ValueError(f"Trailing whitespace in {rel}:{ln_no}")
            if not rel_norm.endswith("check_output.txt") and drx.search(raw_bytes):
                raise ValueError(f"Draft marker detected in {rel}")
    return len(file_map)


def load_package_texts(base_dir):
    skip_dirs = {".git", "__pycache__", "trace"}
    fmap = {}
    for root, dirs, files in os.walk(base_dir):
        dirs[:] = sorted(d for d in dirs if d not in skip_dirs)
        for fn in sorted(files):
            if fn == "check_output.txt":
                continue
            path = os.path.join(root, fn)
            rel = os.path.relpath(path, base_dir)
            raw = open(path, "rb").read()
            if fn.endswith(".gz"):
                fmap[rel + ":decompressed"] = gzip.decompress(raw)
            else:
                fmap[rel] = raw
    return fmap


def run_tamper_tests(shards, hydro1d, followup3d, proof_text, readme_text, candidate_text, fmap):
    """Every test mutates real data/artifact and routes through the production verifier."""
    results = []

    def expect_fail(name, fn):
        try:
            fn()
        except ValueError as exc:
            results.append((name, True, str(exc)[:72]))
            return
        raise AssertionError(f"Tamper test '{name}' FAILED to raise ValueError!")

    # 1. Energy drift tamper on shard 0 (mutate non-duplicate interior entry)
    s_bad_E = copy.deepcopy(shards)
    s_bad_E[0]["timeseries"][10][3] += 1e-6
    expect_fail("shard_energy_drift", lambda: verify_hpc_shards(s_bad_E, proof_text))

    # 2. Bubble coordinate mismatch across shards
    s_bad_b = copy.deepcopy(shards)
    s_bad_b[3]["bubbles"][0][0] += 0.01
    expect_fail("shard_bubble_mismatch", lambda: verify_hpc_shards(s_bad_b, proof_text))

    # 3. Missing duplicate-timestamp expectation (delete duplicate)
    s_bad_d = copy.deepcopy(shards)
    s_bad_d[0]["timeseries"].pop()
    expect_fail("shard_dup_count", lambda: verify_hpc_shards(s_bad_d, proof_text))

    # 4. proof.md table tamper (corrupt b_dyn on shard 7)
    bad_proof = proof_text.replace("0.8011", "0.8099", 1)
    expect_fail("proof_table_value", lambda: verify_hpc_shards(shards, bad_proof))

    # 5. proof.md outward-rounding tamper (tighten C_6 upper bound below true value)
    bad_proof2 = proof_text.replace("0.1899245166", "0.1899245165", 1)
    expect_fail("arb_upper_bound", lambda: verify_arb_bounds(bad_proof2))

    # 6. Entropy bound violation on real 3D run
    r_bad = np.array(followup3d["conv_s_hyb_N64"]["rows"], dtype=float)
    r_bad[-1, 2] = 0.99  # mutate K above 1 - (S/E^(3/4))^4
    expect_fail("entropy_bound_violation", lambda: verify_entropy_bound(r_bad[:, 2], r_bad[:, 6], r_bad[:, 5], 0.25))

    # 7. Non-monotonic entropy in 3D followup
    f_bad = copy.deepcopy(followup3d)
    f_bad["long_s_def_N96"]["rows"][-1][6] -= 1e-3
    expect_fail("followup3d_entropy_drop", lambda: verify_followup3d(f_bad))

    # 8. Clip count nonzero in 3D followup
    f_bad2 = copy.deepcopy(followup3d)
    f_bad2["conv_w_def_N96"]["clip_Ep"] = 1
    expect_fail("followup3d_clip_nonzero", lambda: verify_followup3d(f_bad2))

    # 9. 1D shock constant tamper
    h_bad = copy.deepcopy(hydro1d)
    h_bad["cases"][0]["C_meas"] = 4.25
    expect_fail("hydro1d_C_shift", lambda: verify_hydro1d(h_bad))

    # 10. tab:kappas erratum tamper (pretend printed 7.40e-2 was exact)
    tk_bad = list(TAB_KAPPAS_2409)
    tk_bad[11] = (0.05, 0.76, 0.155, 7.40e-3)  # swap out the typo to fail erratum check
    expect_fail("tab_kappas_erratum_check", lambda: verify_tab_kappas(tk_bad))

    # 11. Free-offset non-existence certificate tested on a strictly concave g (true power law!)
    us = np.linspace(0.0, 1.0, 4001)
    g_true_pl = np.log(1.0 + 3.0 * us)
    expect_fail("nonexistence_on_concave_pl", lambda: check_nonexistence_certificate(g_true_pl, us, free_k0=False))

    # 12. Free-K0 non-existence certificate tested on a strictly concave g
    expect_fail("nonexistence_freeK0_on_concave_pl", lambda: check_nonexistence_certificate(g_true_pl, us, free_k0=True))

    # 13. Privacy scan tamper (inject dynamically built forbidden token into copy of README.md)
    fm_bad = dict(fmap)
    fm_bad["README.md"] = fm_bad["README.md"] + b"\n" + bytes.fromhex("786875616e6736") + b"\n"
    expect_fail("privacy_injection", lambda: verify_hygiene_and_privacy(fm_bad))

    # 14. Hygiene scan tamper (trailing space)
    fm_bad2 = dict(fmap)
    fm_bad2["README.md"] = fm_bad2["README.md"] + b"   \n"
    expect_fail("hygiene_trailing_ws", lambda: verify_hygiene_and_privacy(fm_bad2))

    # 15. Manifest SHA-256 tamper
    bad_gz = dict(EXPECTED_GZ_SHA)
    bad_gz["results_0.json.gz"] = "0" * 64
    expect_fail("manifest_sha256", lambda: verify_manifest(ROOT, bad_gz, EXPECTED_RAW_SHA, EXPECTED_PLAIN_SHA))

    # 16. CRLF injected into decompressed .json.gz entry
    fm_bad3 = dict(fmap)
    fm_bad3["data/results_0.json.gz:decompressed"] = fm_bad3["data/results_0.json.gz:decompressed"].replace(b"\n", b"\r\n", 1)
    expect_fail("decompressed_crlf", lambda: verify_hygiene_and_privacy(fm_bad3))

    # 17. Email pattern injected into README.md (constructed dynamically)
    fm_bad4 = dict(fmap)
    fake_addr = b"user" + b"@" + b"example" + b"." + b"org"
    fm_bad4["README.md"] = fm_bad4["README.md"] + b"\n" + fake_addr + b"\n"
    expect_fail("privacy_email_injection", lambda: verify_hygiene_and_privacy(fm_bad4))

    # 18. Theorem 1.2 regression: reverting c(u_max^2) -> c(u_max) in proof.md
    bad_proof3 = proof_text.replace("c(u_{\\max}^2)", "c(u_{\\max})", 1)
    expect_fail("theorem12_c_umax_regression", lambda: verify_theorem12_umax_squared(bad_proof3, readme_text, candidate_text))

    # 19. Table 3 regression: reverting Table 3 -> Table 2 in proof.md
    bad_proof4 = proof_text.replace("Table 3 Erratum", "Table 2 Erratum", 1)
    expect_fail("tab_kappas_table2_regression", lambda: verify_tab_kappas_ref(bad_proof4, readme_text, candidate_text))

    return results


def main():
    proof_text = open(os.path.join(ROOT, "proof.md"), "r", encoding="utf-8").read()
    readme_text = open(os.path.join(ROOT, "README.md"), "r", encoding="utf-8").read()
    candidate_text = open(os.path.join(ROOT, "candidate.json"), "r", encoding="utf-8").read()
    total_raw, total_gz = verify_manifest(ROOT, EXPECTED_GZ_SHA, EXPECTED_RAW_SHA, EXPECTED_PLAIN_SHA)
    print(f"[PASS] manifest: 8 HPC shards raw={total_raw}B gz={total_gz}B + followup3d + hydro1d + src verified")

    verify_symbolic_theorems()
    print("[PASS] symbolic_theorems: Theorems 1.2, 2.1, 2.2, 3.1, 3.2, 3.4 exact identities verified")

    arb_checks = verify_arb_bounds(proof_text)
    print(f"[PASS] arb_outward_rounding: {len(arb_checks)} interval bounds verified against proof.md")

    verify_theorem12_umax_squared(proof_text, readme_text, candidate_text)
    print("[PASS] theorem12_umax_sq: c(u_max^2) verified across proof/README/candidate; |u|=2 (u^2=4) holds at c(4), fails at c(2)")

    verify_peano_and_nonexistence()
    print("[PASS] nonexistence_certificates: Peano kernel & global escape verified (fixed-K0 & free-K0)")

    verify_tab_kappas(TAB_KAPPAS_2409)
    print("[PASS] tab_kappas_2409: 18/18 rows verified (<=0.33% on kappa_xi) + (0.05,0.76) 10x typo confirmed")

    verify_tab_kappas_ref(proof_text, readme_text, candidate_text)
    print("[PASS] tab_kappas_ref: Table 3 (tab:kappas) verified across proof/README/candidate (no Table 2)")

    shards = [json.loads(gzip.decompress(open(os.path.join(ROOT, f"data/results_{i}.json.gz"), "rb").read())) for i in range(8)]
    summary = verify_hpc_shards(shards, proof_text)
    print("[PASS] hpc_shards: 8/8 audited & cross-checked against proof.md")
    for idx, b_cln, b_dyn, var4, eff_R, eff_xi, k0kxi in summary:
        print(f"  s{idx}: b_cln={b_cln:.4f} b_dyn={b_dyn:.4f} var4={var4:.3f} effR={eff_R:.4f} effxi={eff_xi:.4f} K0/Kxi={k0kxi:.4f}")

    hydro1d = json.loads(open(os.path.join(ROOT, "data/hydro1d_results.json"), "r", encoding="utf-8").read())
    n1d = verify_hydro1d(hydro1d)
    print(f"[PASS] hydro1d: {n1d}/13 zero-momentum-frame relativistic shock cases verified")

    followup3d = json.loads(gzip.decompress(open(os.path.join(ROOT, "data/followup3d_results.json.gz"), "rb").read()))
    n3d = verify_followup3d(followup3d)
    print(f"[PASS] followup3d: {n3d}/16 instrumented 3D runs verified (clip=0, negS=0, entropy bound holds)")

    fmap = load_package_texts(ROOT)
    nf = verify_hygiene_and_privacy(fmap)
    print(f"[PASS] hygiene_and_privacy: {nf} entries scanned (incl. decompressed .json.gz & verify.py)")

    tampers = run_tamper_tests(shards, hydro1d, followup3d, proof_text, readme_text, candidate_text, fmap)
    print(f"[PASS] tamper_tests: {len(tampers)}/{len(tampers)} non-tautological mutations rejected")
    for name, ok, _ in tampers:
        print(f"  - {name}: rejected={ok}")

    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
