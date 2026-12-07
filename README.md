# Elementary Proofs of Four Positivity Conjectures of Andrews and El Bachraoui (arXiv:2507.09276)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24829975.svg)](https://doi.org/10.5281/zenodo.24829975)

Complete, self-contained elementary proofs and Python/SymPy verification for **Conjectures 2, 3, 4, and 5** of George E. Andrews and Mohamed El Bachraoui, *"Certain positive $q$-series and inequalities for two-color partitions"* ([arXiv:2507.09276](https://arxiv.org/abs/2507.09276); *Arabian Journal of Mathematics* 15(2), 551–560, 2026).

*(Note: Conjecture 1 was proved by Shane Chern and Chun Wang in [arXiv:2601.19845](https://arxiv.org/abs/2601.19845).)*

## Citation & OEIS Sequences

- **Zenodo Concept DOI (all versions):** [https://doi.org/10.5281/zenodo.24829975](https://doi.org/10.5281/zenodo.24829975)
- **Version v1.0.0 DOI:** [https://doi.org/10.5281/zenodo.24829976](https://doi.org/10.5281/zenodo.24829976)
- **OEIS Sequences:**
  - [A403207](https://oeis.org/A403207) — $C'(2, 4, n)$ (Conjecture 2)
  - [A403302](https://oeis.org/A403302) — $D'(2, 2, n)$ (Conjecture 3)
  - [A403303](https://oeis.org/A403303) — $D'(2, 3, n)$ (Conjecture 4)

## Main Results Proved

| Conjecture | Statement | Analytical Threshold | Finite Exact Verification |
| :--- | :--- | :--- | :--- |
| **Conjecture 2** | $C'(2, 4, n) \ge 0$ for all $n \ge 0$ ([A403207](https://oeis.org/A403207)) | $n \ge 1271$ | $0 \le n \le 1270$ ($0$ negatives; $> 0$ for $n \ge 4$) |
| **Conjecture 3** | $D'(2, 2, n) \ge 0$ for all $n \ge 0$ ([A403302](https://oeis.org/A403302)) | $n \ge 438$ | $0 \le n \le 437$ ($0$ negatives) |
| **Conjecture 4** | $D'(2, 3, n) < 0 \iff n \in \{10, 22\}$ ([A403303](https://oeis.org/A403303)) | $n \ge 3696$ | $0 \le n \le 3695$ (unique negatives at $n = 10, 22$, both $-1$) |
| **Conjecture 5** | $D'(k, m, n)$ eventually positive for all $k > m \ge 1$ | All $k > m \ge 1$ ($A_k > B_k$ via Wallis's inequality) | Direct $q$-series checked for $1 \le m < k \le 5$ |

## Repository Contents

- `andrews_el_bachraoui_conjectures_proof.tex` — Complete self-contained LaTeX manuscript.
- `verify_andrews_el_bachraoui.py` — Standalone Python/SymPy verification script checking all symbolic partial-fraction identities, Wallis ratio monotonicity, direct $q$-series agreement, Lemmas 1–3, and all finite verification ranges.
- `.github/workflows/verify.yml` — Automated GitHub Actions CI running the verification suite on every push.
- `.zenodo.json` and `CITATION.cff` — Citation and Zenodo archiving metadata.

## Running Verification Locally

```bash
pip install sympy
python3 verify_andrews_el_bachraoui.py
```

## License

MIT License (code) / CC-BY-4.0 (manuscript). Author: **Gaurang Kumar**.
