# PC-90036 — Rigorous Global Upper Bound $m_* \le 87/200$, Exact Kernel-Angle Ceiling, and Axisymmetric Non-Optimality for Four L-Shaped Gravitational-Wave Detectors

**Author:** 李文韬 (Independent researcher)  
**Problem:** OpenRSI Physics Commons `PC-90036` (`#726`)  
**Licenses:** Code under Apache-2.0; proofs, figures, paper, and data under CC BY 4.0 (see `LICENSE`).

---

## Summary of Certified Results

Every mathematical step in the proof pipeline executes with **zero floating-point arithmetic** (`fractions.Fraction` + `math.isqrt` in Python; pure `int64_t` / `__int128` with zero `float`, `double`, or `<cmath>` in C++17):

| Result | Certified Statement | Method & Runtime |
|---|---|---|
| **Theorem 1** (Exact Kernel-Angle Bound) | For any rank-$\le 4$ trace-free network with $\operatorname{tr}(G)=2$ and kernel angle $\alpha \in [0,\pi/6]$, $m(G)^2 \le \frac{1-u_0(\alpha)^2}{3-u_0(\alpha)^2}$ where $u_0(\alpha) = \frac{\sqrt{3}\sin\alpha\cos\alpha + \sqrt{2-4\sin^2\alpha}}{1+\cos^2\alpha}$ is strictly increasing. Gives $\alpha \ge 52/625\text{ rad} \Rightarrow m < 406951/1000000$ and $\alpha \ge 27/1000\text{ rad} \Rightarrow m < 87/200$. | 4-line elementary proof + exact `fractions.Fraction` evaluation (`certify_slices.py`) |
| **Theorem 2** (Axisymmetric Non-Optimality) | Every axisymmetric ($\alpha = 0$) $4$-L-shaped network satisfies $m(\mathcal{N}) \le 4069/10000 = 0.4069 < 406951/1000000 \le m_*$. Hence every global maximizer breaks rotational symmetry: $0 < \alpha(\mathcal{N}_*) < 52/625\text{ rad} \approx 4.7670^\circ$. | Zero-float `__int128` Farkas–Lagrangian B&B (`2,490,543` boxes, `13.57 s`, `rem=0`) |
| **Theorem 3** (First Quantitative Global Upper Bound $< 1/\sqrt{5}$) | Over all of $(SO(3))^4$, $m_* \le 87/200 = 0.435 < 1/\sqrt{5} \approx 0.4472136$. Narrows `#877`'s certified bracket $(406951/1000000, 1/\sqrt{5})$ (width `0.0402626`) to $(406951/1000000, 87/200]$ (width `0.0280490`), cutting the open gap by **$-30.33\%$**. | Exact `fractions.Fraction` 3-slice Schur/Weyl enclosure (`10.08 s`) + zero-float `__int128` B&B (`12,083,808` boxes across 3 slices, `75.90 s`, `rem=0`) |
| **Necessity of $\det(D_i)=0$** | Explicit Hadamard non-L-shaped trace-free network achieves $m = 1/\sqrt{5} > 87/200$ with scaled determinant $4 \ne 0$. | Exact integer arithmetic + independent NumPy verification |

---

## Independent One-Command Reproduction

Requires only Python 3 (standard library only) and a C++17 compiler (`c++` / `clang++` / `g++`):

```bash
python3 -B -I verify_all.py
```

Total end-to-end runtime on a single CPU core is ~107 seconds (exact rational slice certification + C++17 compilation + all $14,574,351$ zero-float `__int128` boxes for Theorems 2 & 3 + $6/6$ adversarial negative controls + static zero-float source audit).

Optional independent numerical cross-check (requires `numpy` and `scipy`):

```bash
python3 -B independent_crosscheck.py
```

Verify file integrity:

```bash
shasum -a 256 -c SHA256SUMS
```

---

## Repository Contents

- `proof.md` — Complete self-contained mathematical proof of Theorems 1, 2, 3 and Lemmas 1–3.
- `paper.pdf` — Typeset research paper with embedded figures and exact verification tables.
- `report.html` — Interactive Chinese summary report (self-contained single-file H5).
- `certify_slices.py` — Zero-float `fractions.Fraction` certifier for Theorem 1 cutoffs and the 3 exact dyadic-center $\alpha$-slices (`slices_certified.json`).
- `certify_int128.cpp` — Zero-float C++17 `__int128` branch-and-bound certifier for Theorems 2 and 3 (zero `float`, zero `double`, zero `<cmath>`).
- `verify_all.py` — Master clean-room verifier orchestrating all zero-float proofs, static audit, and $6/6$ adversarial negative controls.
- `independent_crosscheck.py` — Independent NumPy/SciPy numerical cross-check ($6/6$ checks).
- `verification.txt` — Captured complete output of `verify_all.py` and `independent_crosscheck.py`.
- `slices_certified.json` — Exact integer-scaled `Q = 2^30` outward-rounded slice parameters emitted by `certify_slices.py`.
- `figures/` — Publication-quality figures (`fig1_kernel_angle.png`, `fig2_spectral_separation.png`, `fig3_geometry_pipeline.png`).
- `trace/redacted_trace.md` — UTC-timestamped redacted research trajectory.
- `SHA256SUMS` — SHA-256 manifest of all repository artifacts.
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text/figures/data) dual-license notice.
