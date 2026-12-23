# PC-5807: Post-Conversion Relativistic Kinetic-Energy Decay, Finite-Time Exponent Theory, and Forensic Audit

**Status:** Honest partial result (not a full closed-form solution for the 3D nonlinear relativistic turbulent decay exponent).

**Problem:** `PC-005807` (`PC-5807`, `cosmology` / `inflation-and-the-early-universe`, `open_problem`) — *Theoretical prediction of the fluid kinetic-energy decay exponent after strong cosmological phase transitions*.

## Summary of Proved Results

See [proof.md](proof.md) for complete self-contained proofs:

1. **Theorem 1 (Exact conservation, entropy-kinetic bound, linear acoustic invariant):** In the broken phase ($\epsilon \equiv 0$, $p = e/3$, $c_s^2 = 1/3$) on $\mathbb{T}^3_L$, $K(t) = 1 - \langle e\rangle/\langle E\rangle \in [0,1)$ obeys the global non-perturbative bound $K(t) \le 1 - (\mathcal{S}(t)/\langle E\rangle^{3/4})^{1/c(u_{\max}^2)}$ (and unconditionally $1/c = 4$). Linearized adiabatic flow conserves $E_{\mathrm{ac}} = \frac{1}{2}(K + \frac{1}{4}\frac{e_0}{\langle E\rangle}\langle\delta^2\rangle)$ with $b = 0$ and persistent kinetic oscillations at $\{2 c_s |\mathbf{k}|\}$.
2. **Theorem 2 (Relativistic steepening, weak-shock entropy jump, sawtooth benchmarks):** Exact Riemann invariants give $\frac{d\lambda_+}{dv}\big|_{v=0} = \frac{2}{3}$ ($\frac{4}{7}$ of the non-relativistic $\gamma = 4/3$ value $\frac{7}{6}$). Exact Taub/Rankine-Hugoniot expansion gives $\frac{T_1(s_2\gamma_2 v_2 - s_1\gamma_1 v_1)}{\gamma_1 w_1} = \frac{1}{9}(\Delta v)^3 + \frac{\sqrt{3}}{27}(\Delta v)^4 + \frac{2}{27}(\Delta v)^5 + O((\Delta v)^6)$ and exact sawtooth constants $C_{\mathrm{1D}}^{(\Lambda)} = 4$ ($C_{\mathrm{1D}}^{(\xi_L)} = 12\zeta(3)/\pi^3$), $C_{\mathrm{stand}}^{(\Lambda)} = 2\sqrt{2}$, plus the explicit uncorrelated 6-wave toy benchmark $C_6^{(\xi_L)} = 2\sqrt{6}\zeta(3)/\pi^3 \in [0.1899245165, 0.1899245166]$.
3. **Theorem 3 (Scale-coupled closure, finite-time $b_{\mathrm{eff}}$, non-existence & Fisher degeneracy):** Exact power-law dichotomy ($b = 2(1-\lambda)$, $\Delta t_0 = b\xi_{L,0}/(C_{\mathrm{sh}}\sqrt{K_0})$, reproducing the previously derived scaling relations between $b$ [$\zeta$], $\lambda$, and $\beta$ of Dahl et al., PRD 106, 063511 (2022) and PRD 110, 103512 (2024)), closed-form fixed-offset projection $b_{\mathrm{eff}}(r,x;b_\infty)$ with $b_\infty$-independent weak-transition scaling, global non-existence of finite free-offset minimizers for convex $g = -\ln(K/K_0)$ (both fixed and free $K_0$, via Chebyshev and Peano-kernel proofs), exact Fisher condition numbers ($\frac{1280}{3x^2}$ and $\frac{240}{x^2}$), and harmonic-oscillation bias bound.
4. **Proposition 4 (Classification, erratum, 8-shard forensic audit, 1D & 3D follow-ups):**
   - `src/bag_espinosa.py` (default `max_step = 0.0005`, separate segment integration with stable `kind="mergesort"` across hybrid wall discontinuities) validates 18/18 entries of arXiv:2409.03651 App. B Table 3 (`tab:kappas`) ($\le 0.33\%$ error on $\kappa_\xi$) and identifies a factor-of-10 typographical error at $(\alpha, v_w) = (0.05, 0.76)$ (`7.40e-2` printed vs. `7.398e-3` at `max_step = 0.0005`).
   - Shards 5 and 7 ($v_w = 0.78$, $\alpha = 0.15, 0.30$) lie below $v_{\mathrm{CJ}}(\alpha)$ (`0.8064`, `0.8584`) and are supersonic **hybrids**, not detonations.
   - Six solver/design defects are quantified across all 8 completed HPC shards (`5,907,398` bytes raw; `2,068,278` bytes deterministic `.json.gz`). Removing the 4 lowest discrete box modes accounts for 85.8%–97.4% of residual variance in $\ln K(\tau)$.
   - Using measured $\xi_L(t)$ with $C_6^{(\xi_L)} \approx 0.1899$ (zero fitted parameters) matches the harmonic-cleaned fixed-offset $b_{42}$ on nonlinear $v_w = 0.78$ shards (`3, 5, 7`) to `+3.7%`, `+6.2%`, and `+8.8%` (vs. `+89%` error without $\xi_L(t)$ growth).
   - Normalizing post-conversion GW efficiency by $\xi_{L,\mathrm{med}}$ collapses `0.0778–0.1116` into `0.2658–0.3058`.
   - 13 zero-momentum-frame 1D relativistic shock tests (`src/hydro1d_zmf.cpp`) and 16 instrumented 3D multi-bubble runs (`src/solve_diag.cpp`, `clip = 0/0`, `negS = 0`) confirm exact $C_{\mathrm{1D}} = 4$, $C_{\mathrm{stand}} = 2\sqrt{2}$, monotonic entropy, 26×–62× variance reduction from $E_{\mathrm{ac}}$ at $\alpha = 0.01$, wall-width spurious-vorticity reduction, $20 R_*$ shock-onset plateaus (`0.133–0.135`, `0.153–0.171`), and lifting of box-mode saturation at $N_b = 229$ (`cw = [0.196, 0.172, 0.185]`, $\lambda_\xi = +0.320$).

## Primary Sources Verified

- arXiv:2409.03651 (`main.tex`, `app.tex`): C. Caprini, R. Jinno, T. Konstandin, A. Roper Pol, H. Rubira, and I. Stomberg, JHEP 07 (2025) 217, `doi:10.1007/JHEP07(2025)217`.
- arXiv:2505.17824 (`article.tex`): J. Correia, M. Hindmarsh, K. Rummukainen, and D. J. Weir, Phys. Rev. D 112 (2025) 12, 123546, `doi:10.1103/8wmq-f635`.
- arXiv:2407.05826 (`3D_Fluid.tex`): J. Dahl, M. Hindmarsh, K. Rummukainen, and D. J. Weir, Phys. Rev. D 110 (2024) 10, 103512, `doi:10.1103/PhysRevD.110.103512`.
- arXiv:2112.12013 (`2D_Fluid.tex`): J. Dahl, M. Hindmarsh, K. Rummukainen, and D. J. Weir, Phys. Rev. D 106 (2022) 6, 063511, `doi:10.1103/PhysRevD.106.063511`.

## Overlap Check (2026-12-21)

- Live GitHub `OpenRSI-Foundation/physics-commons` (`--state all`): `"5807"` returned 1 unrelated hit (`#4775`, review of `PC-90451`, matching `kappa_plus = 0.5807`), `"PC-5807"` returned the same 1 unrelated hit, `"PC-005807"` returned 0 hits.
- Local `commons_contributions.json` snapshots:
  - primary snapshot (354 problems, 1575 solutions, 4 revisions, 1 review, 14 activity): 0 `PC-5807` hits (3 raw `"5807"` substring occurrences inside commit hashes: 1 in `PC-537` and 2 in `PC-676`).
  - submission snapshot (427 problems, 1767 solutions, 4 revisions, 1 review, 14 activity): 0 `PC-5807` hits (4 raw `"5807"` substring occurrences inside commit hashes: 1 in `PC-537` and 3 in `PC-676`).

## Archive Manifest (Raw and Deterministic `.json.gz`)

| Archive | Raw bytes | Raw SHA-256 | `.gz` bytes | `.gz` SHA-256 |
|---|---:|---|---:|---|
| `data/results_0.json.gz` | 744612 | `e5bddfa7657acc62e0144d1fdf54a3d24b152c9cd11072c72bf041635bebf51d` | 258498 | `251b50248eac0c05ac53abf8962b24b76ab3b3207ca2f708959eada00a226d64` |
| `data/results_1.json.gz` | 732260 | `96276584c6aac1ee53cb1afeb22c6893cca7c76ff0551fbc000383d704d10ea4` | 253971 | `7e5ab15a277da2215e6b39c1ed5d24c40234571c54a02df475646575c42c9773` |
| `data/results_2.json.gz` | 744585 | `69eb585a4e1bdc58cfa38c529abb67fb6f3bc4816c2a706de889f1eaa73d07b2` | 261280 | `151e4a3e643bebd05388b805186fa0b7dc75b4dde0510f7ebcba67b7281ba41c` |
| `data/results_3.json.gz` | 732241 | `d1081cbb8fe3a04728ea9864d409746d1248f91971cd8208667755191c9ac041` | 256389 | `6b4b0ce8b10d0304ceb5442b40a7b2359b3a19a8dbbef13d4b3c0286e4476c6e` |
| `data/results_4.json.gz` | 744589 | `0d9cb0fcfc61aee85a9e34289ff337254d3fa3ff81076a9113a964205005c48c` | 262255 | `0aeeed33abfbb14f7acf9afc7578377a2d24682d3bafd533b191efe0a4ca0357` |
| `data/results_5.json.gz` | 732253 | `002b65d27346c008971d01d9b13f57da8245d2d858278255320f6fc18cf98d2c` | 256618 | `07472ad4c3dfc74db4f059088817f7be2762ca41edfc5fdef69a685b03e033de` |
| `data/results_6.json.gz` | 744582 | `09dc2736da260130d1f520a052b31199f1b17d313931c20d468bbd34886d96cc` | 262865 | `eac1e45a00470731d72313f41bba165cf99315fca1ccd3c68236f2063bb22f79` |
| `data/results_7.json.gz` | 732276 | `93938789781f39227325ddc531d6061fe6d0f53dae6147b1a070541762c4ff96` | 256402 | `a56df93221572b7ae82a1582691e68fbe351adf2e39cb78871ff9fa39263197c` |
| `data/followup3d_results.json.gz` | 240861 | `443d0a2ef5c2c17d29d0be0c53e158fafb46e36c6e6d6192ae8e44ab94e9bef4` | 95317 | `ec852e8b24c759a1deca30b7546a5099487abe38aa90865377039845477a4db7` |

Total HPC shard archive: `5,907,398` bytes raw compressed losslessly (`gzip -9 -n`) to `2,068,278` bytes.

## Reproducibility

```sh
sh verify.sh
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `python-flint`. Writes byte-exact deterministic output to `check_output.txt`, exits `0`, and runs 19 non-tautological tamper tests routed through the production verifier functions.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
