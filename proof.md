# Rigorous Global Upper Bound $m_* \le 87/200$, Exact Kernel-Angle Ceiling, and Axisymmetric Non-Optimality for Four L-Shaped Gravitational-Wave Detectors (PC-90036)

**Author:** 李文韬 (Independent researcher)  
**Problem:** OpenRSI Physics Commons `PC-90036` (Issue `#726`) — *Maximin orientation of four L-shaped gravitational-wave detectors*

---

## 1. Main Results

Let $\operatorname{Sym}_0(3)$ denote the $5$-dimensional Euclidean space of real symmetric trace-free $3\times 3$ matrices equipped with the Frobenius inner product $\langle A, B \rangle = \operatorname{tr}(AB)$. An L-shaped gravitational-wave detector with orthonormal arms $a_i, b_i \in S^2$ ($a_i \perp b_i$) has detector tensor
$$D_i = \frac{1}{2}(a_i a_i^T - b_i b_i^T) \in \operatorname{Sym}_0(3), \qquad \|D_i\|_F^2 = \frac{1}{2}, \qquad \det(D_i) = 0.$$
A $4$-detector network $\mathcal{N} = (D_1, D_2, D_3, D_4)$ defines the rank-$\le 4$ positive semidefinite Gram operator $G(\mathcal{N}) = \sum_{i=1}^4 D_i D_i^T$ on $\operatorname{Sym}_0(3)$ with $\operatorname{tr}(G) = 2$. For any sky propagation direction $n \in S^2$, let $T_n \subset \operatorname{Sym}_0(3)$ be the $2$-dimensional transverse-traceless polarization subspace orthogonal to $n$, and let $P_n : \mathbb{R}^2 \to T_n$ be an orthonormal basis of $T_n$. The all-sky worst-case polarization sensitivity is
$$m(\mathcal{N}) := \min_{n \in S^2} \sigma_2(A(n)) = \min_{n \in S^2} \sqrt{\lambda_{\min}(P_n^T G P_n)} = \min_{H \in \mathcal{M}} \sqrt{H^T G H},$$
where $\mathcal{M} = \{H \in \operatorname{Sym}_0(3) : \|H\|_F = 1,\, \det(H) = 0\}$ is the $3$-dimensional manifold of unit-Frobenius polarization tensors. The global optimum over all $4$-detector L-shaped networks is $m_* := \sup_{\mathcal{N} \in (SO(3))^4} m(\mathcal{N})$.

Every rank-$\le 4$ Gram operator $G$ has a unit kernel tensor $K \in \ker(G)$ ($\|K\|_F = 1$). Rotating into an eigenbasis of $K$ (and replacing $K \mapsto -K$ if needed so the eigenvalue of largest magnitude is negative) puts $K$ in the canonical form
$$K(\alpha) = \sin\alpha\, e_0 + \cos\alpha\, e_1, \qquad \alpha \in \left[0, \frac{\pi}{6}\right],$$
in the standard orthonormal basis
$$e_0 = \frac{1}{\sqrt{2}}\operatorname{diag}(1,-1,0), \quad e_1 = \frac{1}{\sqrt{6}}\operatorname{diag}(1,1,-2), \quad e_2 = \frac{E_{12}+E_{21}}{\sqrt{2}}, \quad e_3 = \frac{E_{13}+E_{31}}{\sqrt{2}}, \quad e_4 = \frac{E_{23}+E_{32}}{\sqrt{2}}.$$
Here $\alpha = 0$ corresponds to an axisymmetric kernel $K(0) = e_1$ (two equal eigenvalues), while $\alpha = \pi/6$ corresponds to a degenerate polarization kernel $K(\pi/6) \in \mathcal{M}$ (giving $m(\mathcal{N}) = 0$).

Previously, submission `#877` established the rational lower bound $m_* \ge 406951/1000000 = 0.406951$ and only the qualitative strict inequality $m_* < 1/\sqrt{5} \approx 0.4472136$, leaving the open certified bracket $(406951/1000000,\, 1/\sqrt{5})$ of width $0.0402626$. We prove three fully rigorous, zero-floating-point theorems:

### Theorem 1 (Exact Closed-Form Kernel-Angle Bound for All Rank-4 Trace-Free Networks)
Let $G \succeq 0$ be **any** rank-$\le 4$ Gram operator on $\operatorname{Sym}_0(3)$ with $\operatorname{tr}(G) = 2$ and unit kernel $K(\alpha) = \sin\alpha\, e_0 + \cos\alpha\, e_1$, $\alpha \in [0, \pi/6]$ (even without the L-shaped constraint $\det(D_i) = 0$). Define
$$u_0(\alpha) := \frac{\sqrt{3}\sin\alpha\cos\alpha + \sqrt{2 - 4\sin^2\alpha}}{1 + \cos^2\alpha} \in \left[\frac{1}{\sqrt{2}},\, 1\right].$$
Then $u_0(\alpha)$ is strictly increasing on $[0, \pi/6]$, and
$$m(G)^2 \;\le\; \frac{1 - u_0(\alpha)^2}{3 - u_0(\alpha)^2} \qquad \forall \alpha \in \left[0, \frac{\pi}{6}\right].$$
In particular, certified in pure rational arithmetic (`fractions.Fraction`):
1. For every $\alpha \ge \frac{52}{625}\text{ rad} \approx 4.7670^\circ$, $m(G)^2 \le 0.165581213 < (406951/1000000)^2$. Hence **every global maximizer** of PC-90036 satisfies $\alpha < \frac{52}{625}\text{ rad} \approx 4.7670^\circ$.
2. For every $\alpha \ge \frac{27}{1000}\text{ rad} \approx 1.5470^\circ$, $m(G)^2 \le 0.189221871 < (87/200)^2 = 0.189225$.

### Theorem 2 (Rigorous Non-Optimality of Axisymmetric Networks, $\alpha = 0$)
Every $4$-detector L-shaped network with axisymmetric kernel ($\alpha = 0$) satisfies
$$m(\mathcal{N}) \;\le\; \frac{4069}{10000} = 0.4069 \;<\; \frac{406951}{1000000} \le m_*.$$
Consequently, **no axisymmetric $4$-L-shaped network is globally optimal**, and every global maximizer must break rotational symmetry around the kernel axis:
$$0 \;<\; \alpha(\mathcal{N}_*) \;<\; \frac{52}{625}\text{ rad} \approx 4.7670^\circ.$$

### Theorem 3 (First Certified Quantitative Global Upper Bound Strictly Below $1/\sqrt{5}$)
Over the entire $12$-dimensional configuration manifold $(SO(3))^4$ of four L-shaped detectors,
$$m_* \;\le\; \frac{87}{200} = 0.435 \;<\; \frac{1}{\sqrt{5}} \approx 0.4472136.$$
Combined with the accepted/submitted rational lower bound $406951/1000000$ from `#877`, this narrows the certified bracket for $m_*$ from $(406951/1000000,\, 1/\sqrt{5})$ (width $0.0402626$) to $(406951/1000000,\, 87/200]$ (width $0.0280490$), eliminating **$-30.33\%$** of the entire open gap.

**Necessity of the L-shaped constraint $\det(D_i) = 0$:** The explicit non-L-shaped trace-free network
$$D_i^{\mathrm{Had}} = \frac{1}{2}\Big(\sqrt{\tfrac{4}{5}}\, s_{i1} e_0 + \sqrt{\tfrac{4}{5}}\, s_{i2} e_2 + \sqrt{\tfrac{1}{5}}\, s_{i3} e_3 + \sqrt{\tfrac{1}{5}}\, s_{i4} e_4\Big), \qquad s_i \in \{\pm 1\}^4 \text{ (rows of } H_4\text{)}$$
has $G = \operatorname{diag}(\frac{4}{5}, 0, \frac{4}{5}, \frac{1}{5}, \frac{1}{5})$, $\operatorname{tr}(G) = 2$, and attains $m = 1/\sqrt{5} > 87/200$, while every detector violates $\det(D_i) = 0$ ($\sqrt{10}^3 |\det D_i^{\mathrm{Had}}| = 4 \ne 0$). Thus Theorem 3 is genuinely a theorem about the non-convex determinantal variety $\det(D_i) = 0$.

---

## 2. Proof of Theorem 1 (Elementary 4-Line Proof)

Let $f_0 := \cos\alpha\, e_0 - \sin\alpha\, e_1$, so $\{f_0, e_2, e_3, e_4\}$ is an orthonormal basis of $K(\alpha)^\perp$, and write the $4\times 4$ restriction of $G$ to $K(\alpha)^\perp$ in block form
$$G = \begin{pmatrix} G_{11} & C \\ C^T & G_{22} \end{pmatrix}, \qquad a := \operatorname{tr}(G_{11}) = G_{00} + G_{11}, \qquad b := \operatorname{tr}(G_{22}) = G_{22} + G_{33}, \qquad a + b = 2.$$
*(Here indices $0,1,2,3$ of the $4\times 4$ matrix correspond to the basis $(f_0, e_2, e_3, e_4)$.)*

For any $u \in [-1, 1]$, define the pair of symmetric trace-free tensors
$$H_\pm(u) := \frac{1}{2} u\, e_0 + \frac{\sqrt{3}}{2}\, e_1 \pm \frac{1}{2}\sqrt{1 - u^2}\, e_2.$$
1. **Membership in $\mathcal{M}$:** Clearly $\|H_\pm(u)\|_F^2 = \frac{1}{4} u^2 + \frac{3}{4} + \frac{1}{4}(1 - u^2) = 1$. Writing $H_\pm(u)$ in matrix form, its $(3,3)$ entry is $-\frac{2}{\sqrt{6}}\cdot\frac{\sqrt{3}}{2} = -\frac{1}{\sqrt{2}}$ and its upper-left $2\times 2$ block has trace $\frac{1}{\sqrt{2}}$ and determinant $\frac{1}{8} - \frac{1}{8}u^2 - \frac{1}{8}(1 - u^2) = 0$. Hence $\det(H_\pm(u)) = 0$ and $H_\pm(u) \in \mathcal{M}$. Likewise $e_3, e_4 \in \mathcal{M}$.
2. **Choice of $u_0(\alpha)$ and strict monotonicity:** Projecting onto $K(\alpha)^\perp$ gives $\langle H_\pm(u), f_0\rangle = \frac{1}{2}(u\cos\alpha - \sqrt{3}\sin\alpha)$ and $\langle H_\pm(u), e_2\rangle = \pm\frac{1}{2}\sqrt{1 - u^2}$. Consider $g_\alpha(u) := u\cos\alpha - \sqrt{3}\sin\alpha - \sqrt{1 - u^2}$ on $u \in [0, 1]$ for $\alpha \in [0, \pi/6]$. We have $g_\alpha(0) = -\sqrt{3}\sin\alpha - 1 < 0$, $g_\alpha(1) = \cos\alpha - \sqrt{3}\sin\alpha = 2\cos(\alpha + \pi/3) \ge 0$, $\partial_u g_\alpha = \cos\alpha + u/\sqrt{1-u^2} > 0$, and $\partial_\alpha g_\alpha = -u\sin\alpha - \sqrt{3}\cos\alpha < 0$. Hence $g_\alpha(u) = 0$ has a unique root $u_0(\alpha) \in [1/\sqrt{2}, 1]$, which equals the positive root of $(1 + \cos^2\alpha) u^2 - (2\sqrt{3}\sin\alpha\cos\alpha) u + (3\sin^2\alpha - 1) = 0$:
   $$u_0(\alpha) = \frac{\sqrt{3}\sin\alpha\cos\alpha + \sqrt{2 - 4\sin^2\alpha}}{1 + \cos^2\alpha},$$
   and by the Implicit Function Theorem $u_0'(\alpha) = -\partial_\alpha g_\alpha / \partial_u g_\alpha > 0$ on $[0, \pi/6)$.
3. **Trace-averaging inequality:** At $u = u_0(\alpha)$, $(u_0\cos\alpha - \sqrt{3}\sin\alpha)^2 = 1 - u_0^2$, so the cross-terms in $H_+(u_0)$ and $H_-(u_0)$ cancel:
   $$m(G)^2 \le \frac{1}{2}\big(H_+^T G H_+ + H_-^T G H_-\big) = \frac{1 - u_0(\alpha)^2}{4}\big(G_{00} + G_{11}\big) = \frac{1 - u_0(\alpha)^2}{4}\, a.$$
   Similarly, $m(G)^2 \le \frac{1}{2}(e_3^T G e_3 + e_4^T G e_4) = \frac{1}{2}\, b$.
4. **Eliminating $a, b$:** Summing $a \ge \frac{4 m^2}{1 - u_0^2}$ and $b \ge 2 m^2$ with $a + b = 2$ gives
   $$2 = a + b \ge 2 m(G)^2 \left(\frac{2}{1 - u_0(\alpha)^2} + 1\right) = 2 m(G)^2 \frac{3 - u_0(\alpha)^2}{1 - u_0(\alpha)^2} \implies m(G)^2 \le \frac{1 - u_0(\alpha)^2}{3 - u_0(\alpha)^2}.$$
Because $u_0(\alpha)$ is strictly increasing on $[0, \pi/6]$, the right-hand side is strictly decreasing in $\alpha$. Evaluating a rigorous outward-rounded rational upper bound at $\alpha_1 = 52/625$ and $\alpha_2 = 27/1000$ in `certify_slices.py` certifies parts (1) and (2) for the entire upper intervals $[\alpha_1, \pi/6]$ and $[\alpha_2, \pi/6]$. $\blacksquare$

---

## 3. Exact Fourier–Schur Inequalities on the Equatorial Sky Circle

Consider the equatorial circle of sky directions $n(\phi) = (-\sin\phi, \cos\phi, 0)$ ($\phi \in [0, 2\pi)$) with tangent frame $u(\phi) = (-\cos\phi, -\sin\phi, 0)$, $v = (0, 0, 1)$. Projecting the orthonormal polarization basis $e_+(\phi), e_\times(\phi) \in T_{n(\phi)}$ onto $(f_0, e_2, e_3, e_4)$ yields (with $c := \cos\alpha$, $s := \sqrt{3}\sin\alpha$):
$$\Pi_{K^\perp} e_+(\phi) = \left(\frac{c\cos 2\phi - s}{2},\; \frac{\sin 2\phi}{2},\; 0,\; 0\right), \qquad \Pi_{K^\perp} e_\times(\phi) = \big(0,\; 0,\; -\cos\phi,\; -\sin\phi\big).$$
Since $P_{n(\phi)}^T G P_{n(\phi)} \succeq m^2 I_2$ for all $\phi \in [0, 2\pi)$, letting $aa(\phi) := e_+(\phi)^T G e_+(\phi)$, $bb(\phi) := e_\times(\phi)^T G e_\times(\phi)$, and $ab(\phi) := -e_+(\phi)^T G e_\times(\phi)$, Sylvester's criterion yields three pointwise inequalities for every $\phi \in [0, 2\pi)$:
$$aa(\phi) \ge m^2, \qquad bb(\phi) \ge m^2, \qquad \big(aa(\phi) - m^2\big)\big(bb(\phi) - m^2\big) \ge ab(\phi)^2.$$

### Lemma 1 (Exact Rational Enclosure of $G_{11}$, $G_{22}$, and $\|C\|_F^2$)
Write $G_{11} = \begin{pmatrix} a/2 + x & y \\ y & a/2 - x \end{pmatrix}$ and $G_{22} = \begin{pmatrix} b/2 + u & v \\ v & b/2 - u \end{pmatrix}$, where $r_{22} := \sqrt{u^2 + v^2} \le \frac{1}{2}(b - 2m^2) =: \frac{1}{2}\Delta b$ by $bb(\phi) \ge m^2$.
1. **Outer polygon for $(x, y)$:** Setting $t = 2\phi$ and $p(t) := c\cos t - s$, $aa(\phi) \ge m^2$ is the linear half-space inequality
   $$(\sin^2 t - p(t)^2)\, x - (2 p(t)\sin t)\, y \;\le\; \big(p(t)^2 + \sin^2 t\big)\frac{a}{2} - 4 m^2.$$
   Evaluating this over $16$ exact rational Pythagorean directions $(\cos t, \sin t) \in \mathbb{Q}^2$ (plus the trivial PSD bounds $|y| \le a/2$) produces a rigorous rational convex polygon containing $(x, y)$, yielding outward-rounded upper bounds $r_{11} = \sqrt{x^2 + y^2} \le r_{11,\mathrm{hi}}$, $x \le x_{\mathrm{hi}}$, $|y| \le y_{\max}$, and $\|G_{11}\|_F^2 = \frac{1}{2} a^2 + 2(x^2 + y^2)$.
2. **Exact Fourier-average Schur bound on $\|C\|_F^2$:** Integrating $(aa(\phi) - m^2)(bb(\phi) - m^2) \ge ab(\phi)^2$ over $\phi \in [0, 2\pi)$ gives the exact algebraic identity (independently cross-checked to $1.4 \times 10^{-14}$ against $4096$-point quadrature):
   $$\underbrace{(\bar{a} - m^2)(\bar{b} - m^2) - \frac{s}{4}\big(c G_{00} u + y v\big)}_{\mathrm{LHS}} \;\ge\; \frac{1}{16}\Big[\begin{pmatrix}G_{02}\\G_{13}\end{pmatrix}^T Q_- \begin{pmatrix}G_{02}\\G_{13}\end{pmatrix} + \begin{pmatrix}G_{03}\\G_{12}\end{pmatrix}^T Q_+ \begin{pmatrix}G_{03}\\G_{12}\end{pmatrix}\Big],$$
   where $\bar{a} = \frac{(2 + 5\sin^2\alpha)(a/2) + 5\sin^2\alpha\, x}{8}$, $\bar{b} = \frac{b}{2}$, and
   $$Q_\pm = \begin{pmatrix} (c \pm s)^2 + s^2 & -s \\ -s & 1 \end{pmatrix}.$$
   Since $c, s \ge 0$ on $[0, \pi/6]$, $Q_+ \succeq Q_- \succeq \lambda_{\min}(Q_-) I_2$ with $\lambda_{\min}(Q_-) = \frac{(A_1 + 1) - \sqrt{(A_1 - 1)^2 + 4 s^2}}{2}$ ($A_1 = (c - s)^2 + s^2$). Applying Cauchy–Schwarz to $|c G_{00} u + y v| \le \sqrt{c^2 G_{00}^2 + y^2}\cdot \frac{1}{2}\Delta b$ yields the exact rational upper bound
   $$\|C\|_F^2 \;\le\; \frac{16}{\lambda_{\min}(Q_-)}\left[(\bar{a} - m^2)_+(\bar{b} - m^2)_+ + \frac{s}{8}\sqrt{c^2 G_{00}^2 + y^2}\,\Delta b\right].$$

### Lemma 2 (Exact Spectral–Frobenius Transfer to Detector Coordinates $p_i$)
Write each detector in $(f_0, e_2, e_3, e_4)$ as $D_i = \frac{1}{\sqrt{2}} U_i$ with $\|U_i\|_2 = 1$,
$$U_i = \big(\sqrt{1 - p_i}\cos\theta_i,\; \sqrt{1 - p_i}\sin\theta_i,\; \sqrt{p_i}\cos\phi_i,\; \sqrt{p_i}\sin\phi_i\big), \qquad p_i \in [0, 1], \qquad \sum_{i=1}^4 p_i = 2b.$$
For any scalar weight $k > 0$, let $W_k = \operatorname{diag}(1, 1, \sqrt{k}, \sqrt{k})$. The two $4\times 4$ PSD matrices $A_k = W_k G W_k$ and $B_k = \frac{1}{2} U W_k^2 U^T$ have identical spectra, and $(B_k)_{ii} = \frac{1 + (k - 1) p_i}{2}$. Therefore:
1. **Spectral–Frobenius Functional ($\lambda = 3/2, \mu = 7/20$):**
   $$\Phi_{3/2, 7/20}(\mathcal{N}) := \|A_{3/2}\|_F^2 + \frac{7}{20} b = \|G_{11}\|_F^2 + \frac{9}{4}\|G_{22}\|_F^2 + 3\|C\|_F^2 + \frac{7}{20} b$$
   admits an exact rational upper bound $\mathrm{UB}_G(\alpha, m)$ on each $(\alpha, b)$ subcell via Lemma 1.
2. **Quadratic Ball Constraint:** For any $k > 1$ and exact dyadic center $p_0 \in \mathbb{Z}[1/2]$ with $\gamma = \frac{1 + (k-1)p_0}{2}$, comparing diagonal entries to $\|B_k - \gamma I_4\|_F^2 = \|A_k - \gamma I_4\|_F^2$ yields
   $$\sum_{i=1}^4 (p_i - p_0)^2 \;\le\; \frac{4}{(k - 1)^2}\Big[\|G_{11}\|_F^2 + k^2 \|G_{22}\|_F^2 + 2k\|C\|_F^2 - 2\gamma\big(2 + (k - 1) b\big) + 4\gamma^2\Big] \le R_k^2.$$
3. **Weyl / Schur–Horn Interval on Every $p_i$:** For each $k \in \{3, 7/2, 4, 9/2, 5\}$, Weyl's perturbation theorem on $A_k = \operatorname{blkdiag}(G_{11}, k G_{22}) + \sqrt{k}\begin{pmatrix}0&C\\C^T&0\end{pmatrix}$ and Schur–Horn majorization on $\operatorname{diag}(B_k)$ confine every $p_i$ to $[p_{\min}, p_{\max}]$.

---

## 4. Exact Determinant Contraction and Symmetry Quotient

### Lemma 3 (Exact Fixed-Point Form of $\det(D_i) = 0$)
Using the gauge freedom $U_i \mapsto -U_i$ (which preserves $G$ and $\det(D_i) = 0$), write $\theta_i = 2\phi_i + \frac{\pi}{2} + \delta_i$ with $\delta_i \in [-\frac{\pi}{2}, \frac{\pi}{2}]$. Setting $t = -\frac{u_0 \sin\alpha}{\sqrt{6}}$, $w = \frac{u_0 \cos\alpha + i u_2}{\sqrt{2}}$, $z = \frac{u_3 + i u_4}{\sqrt{2}}$, the determinant equation $\det(D_i) = 0$ expands to $-2t(t^2 - |w|^2) - t|z|^2 + \operatorname{Re}(w\bar{z}^2) = 0$. Substituting $u_0 = -\sqrt{1-p}\sin(2\phi+\delta)$, $u_2 = \sqrt{1-p}\cos(2\phi+\delta)$, $|z|^2 = p/2$, and dividing by $\frac{p\sqrt{1-p}}{2\sqrt{2}}$ (valid for $0 < p < 1$) gives the exact identity:
$$\sin\delta = \sin(2\phi + \delta)\left[(1 - \cos\alpha)\cos 2\phi + \frac{\sin\alpha}{\sqrt{3}}\left(\frac{2}{p} - 3 - \frac{8}{3}\left(\frac{1}{p} - 1\right)\sin^2\alpha\sin^2(2\phi + \delta)\right)\right].$$
In particular, at $\alpha = 0$, $\sin\delta = 0 \implies \delta \equiv 0$ identically! For $\alpha > 0$, iterating the right-hand side as a monotone set-inclusion interval operator $\delta \leftarrow \delta \cap \arcsin(\mathrm{RHS}(\delta, p, \phi, \alpha))$ starting from $[-\pi/2, \pi/2]$ requires **no root-uniqueness lemma** and contracts any valid solution's $\delta$-enclosure from $180^\circ$ to $< 4^\circ$ in $3$ exact `__int128` iterations.

### Exact Symmetry Reduction ($S_4 \times \langle R_y, R_z \rangle \times SO(2)$)
- **Discrete kernel-preserving $SO(3)$ symmetries:** $R_z = \operatorname{diag}(-1, -1, 1) \in SO(3)$ fixes $K(\alpha)$ and shifts $\phi_i \mapsto \phi_i + \pi$ (reducing $\phi_0 \in [0, 2\pi)$ to $[0, \pi)$). Composing $R_y = \operatorname{diag}(-1, 1, -1) \in SO(3)$ with the sign flip $D_i \mapsto -D_i$ fixes $K(\alpha)$ and maps $(\phi_i, \delta_i) \mapsto (\pi - \phi_i, -\delta_i)$ (reducing $\phi_0 \in [0, \pi)$ to $[0, \pi/2]$ while preserving $\delta_i \in [-\pi/2, \pi/2]$).
- **Detector permutation $S_4$:** Relabel detectors so $p_0 = \min_i p_i$ (hence $p_0 \le \frac{1}{4}\sum p_i$), and sort relative angles $\psi_i := \phi_i - \phi_0 \pmod{2\pi}$ so $0 = \psi_0 \le \psi_1 \le \psi_2 \le \psi_3 < 2\pi$.
- **Exact $SO(2)$ invariance of $\Phi_{3/2, 7/20}$:** Shifting $(\phi_i, \theta_i) \mapsto (\psi_i, \tilde{\theta}_i) = (\phi_i - \phi_0, \theta_i - 2\phi_0)$ conjugates $G_{11}$ by $R(2\phi_0)$ and $G_{22}$ by $R(\phi_0)$, leaving $\Phi_{3/2, 7/20}(\mathcal{N})$ **identically invariant**. Thus $\phi_0 \in [0, \pi/2]$ enters only weakly through the $O(\alpha)$ perturbation in Lemma 3.

---

## 5. Proofs of Theorems 2 and 3 in Zero-Float `__int128` Arithmetic

All continuous verification steps execute with **zero floating-point operations**, **zero `<cmath>`**, and **zero `libm`** (`certify_int128.cpp` uses strictly `int64_t` and `__int128` at fixed-point scale $Q = 2^{30}$, with a self-verified $M = 4096$ degree-$18$ alternating-Taylor trig table checked at startup for exact integer Pythagorean and monotonicity invariants, exact CLZ Newton `isqrt128_floor`, and exact midpoint angle-addition `min_Acos_Bsin`).

### Proof of Theorem 3 ($m_* \le 87/200 = 0.435$)
1. By Theorem 1 (`certify_slices.py`, pure `fractions.Fraction`), $\alpha \ge 27/1000\text{ rad}$ implies $m(\mathcal{N})^2 \le 0.189221871 < (87/200)^2$.
2. Partition $[0, 27/1000\text{ rad}]$ into $3$ exact rational slices with exact dyadic ball centers $p_0 \in \{\frac{31}{128}, \frac{7}{32}, \frac{13}{64}\}$:
   - **Slice 1** $[0,\, 1/100]\text{ rad}$ ($[0.000^\circ, 0.573^\circ]$, $k = 7/2$, $p_0 = 31/128$): $\Phi_{3/2, 7/20} \le 1.620323$, $R_k^2 \le 0.066855$, $p_i \in [0.0766, 0.4471]$, $\sum p_i \in [0.7569, 0.9724]$.
   - **Slice 2** $[1/100,\, 19/1000]\text{ rad}$ ($[0.573^\circ, 1.089^\circ]$, $k = 4$, $p_0 = 7/32$): $\Phi_{3/2, 7/20} \le 1.617904$, $R_k^2 \le 0.048470$, $p_i \in [0.0708, 0.4208]$, $\sum p_i \in [0.7569, 0.8962]$.
   - **Slice 3** $[19/1000,\, 27/1000]\text{ rad}$ ($[1.089^\circ, 1.547^\circ]$, $k = 9/2$, $p_0 = 13/64$): $\Phi_{3/2, 7/20} \le 1.614792$, $R_k^2 \le 0.026667$, $p_i \in [0.0785, 0.3535]$, $\sum p_i \in [0.7569, 0.8241]$.
3. On each branch-and-bound box in $(p_0..p_3, \psi_1..\psi_3, \phi_0, \alpha)$, `certify_int128.cpp` prunes empty boxes via $S_4$ ordering, $\sum p_i \in [s_{\mathrm{lo}}, s_{\mathrm{hi}}]$, and $\sum (p_i - p_0)^2 \le R_k^2$, contracts $\delta_i$ via Lemma 3, and certifies $\Phi_{3/2, 7/20}(\mathcal{N}) > \mathrm{UB}_G$ via two exact lower bounds:
   - **Bound 2 (Pairwise Gram entries):** $\Phi_{3/2, 7/20} = 1 + \frac{17}{40}\sum p_i + \frac{1}{16}\sum p_i^2 + 2\sum_{i < j} M_{ij}^2$ with $M_{ij} = \frac{1}{2}(c_i c_j \cos(\tilde{\theta}_i - \tilde{\theta}_j) + \frac{3}{2} r_i r_j \cos(\psi_i - \psi_j))$.
   - **Bound 3 (10-Vector Cauchy–Schwarz Dual + 1D Lagrangian $\nu$):** Writing $4\Phi_{3/2, 7/20}(\mathcal{N}) = \|z\|_2^2 + \frac{7}{10}\sum p_i$ for a $10$-component vector $z = \sum_{i=0}^3 z^{(i)}(p_i, \psi_i, \delta_i)$, for any integer dual vector $y \in \mathbb{Z}^{10}$ and multiplier $\nu \in \mathbb{Z}$:
     $$4\Phi_{3/2, 7/20} \ge 2 y^T z - \|y\|_2^2 + \frac{7}{10}\sum p_i + \nu\left(\text{constraint} - \sum p_i\right),$$
     which separates completely into four $1$-dimensional problems $\min_{p_i} \big(a_i + c_i p_i + d_i\sqrt{p_i(1 - p_i)}\big)$ solved exactly by concavity/tangent duality in `min_1d_exact_int`.
4. All three slices terminate with `rem = 0` (`PROVED (ZERO-FLOAT __int128)!!`), establishing $m_* \le 87/200 = 0.435$. $\blacksquare$

### Proof of Theorem 2 ($\alpha = 0 \implies m(\mathcal{N}) \le 4069/10000$)
At $\alpha = 0$, Lemma 3 gives $\delta_i \equiv 0$, so $\theta_i = 2\phi_i + \frac{\pi}{2}$. Setting $M_4 = \sum (1-p_i) e^{4i\psi_i}$, $M_2 = \sum p_i e^{2i\psi_i}$, $M_1 = \sum \sqrt{p_i(1-p_i)} e^{i\psi_i}$, and $M_3 = \sum \sqrt{p_i(1-p_i)} e^{3i\psi_i}$, the exact equatorial Fourier–Schur inequalities reduce (with $S = \sum p_i = 2b \in [4m^2, 4 - 16m^2]$) to:
$$|M_4| \le 4 - S - 16 m^2, \qquad |M_2| \le S - 4 m^2, \qquad |M_1|^2 + |M_3|^2 \le 2(4 - S - 16 m^2)(S - 4 m^2) =: f(S).$$
Since $f''(S) = -4 < 0$ is strictly concave, for any center $S_c$ we have the exact global linear upper bound $f(S) \le f(S_c) + f'(S_c)(S - S_c)$. Combining unit-vector projections of $M_2, M_4$ with a tangent-plane Cauchy–Schwarz dual for $|M_1|^2 + |M_3|^2 - f(S)$ yields three $1$-D separable linear-plus-$\sqrt{p_i(1-p_i)}$ lower bounds $L_2(p) \le 0$, $L_4(p) \le 0$, $L_{13}(p) \le 0$. Any non-negative Farkas combination $w_4 L_4 + w_2 L_2 + w_{13} L_{13}$ whose exact minimum over the box (via `min_1d_exact_int`) is strictly positive certifies infeasibility. Exhausting the $S_4 \times D_2$ symmetry quotient ($\psi_0 = 0 \le \psi_1 \le \psi_2 \le \psi_3 \le 2\pi$, $\psi_1 \le 2\pi - \psi_3$, $p_0 \le p_1, p_2, p_3$) at $m = 4069/10000$ terminates with `rem = 0` in $2,490,543$ zero-float `__int128` boxes ($12.82\text{ s}$). $\blacksquare$

---

## 6. Verification Summary and Open Scope

- **Zero-float end-to-end verification (`verify_all.py`):** Confirms zero `float`/`double`/`<cmath>` tokens in `certify_int128.cpp`, certifies Theorem 1 and all $3$ exact dyadic-center slices in `fractions.Fraction`, compiles and executes `certify_int128.cpp` for Theorem 3 ($m_* \le 87/200$) and Theorem 2 ($\alpha = 0 \implies m \le 4069/10000$), and passes $6/6$ adversarial negative controls.
- **Independent numerical cross-check (`independent_crosscheck.py`):** Independently verifies all Fourier–Schur integral identities ($< 1.5 \times 10^{-14}$), the determinant fixed-point identity ($< 1.7 \times 10^{-15}$), Theorems 1–3 on $6,000$ random networks, and the Hadamard non-L-shaped witness ($m = 1/\sqrt{5} > 87/200$, $\min |\det D_i| > 0$).
- **What remains open:** This work does **not** prove the exact value of $m_*$ or close the remaining gap $(406951/1000000,\, 87/200]$ (width $0.0280490$). Tightening the global upper bound further toward the putative global optimum ($\approx 0.4070$) will likely require incorporating non-equatorial sky circles or a tighter higher-order spectral relaxation on the narrow band $\alpha \in (0, 0.027\text{ rad}]$.
