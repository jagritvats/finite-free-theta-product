# The Quantum θ-Product in Finite Free Probability

**Author:** Jagrit Vats (Independent Researcher, Bengaluru, India · [ORCID 0009-0007-6256-031X](https://orcid.org/0009-0007-6256-031X) · [github.com/jagritvats](https://github.com/jagritvats))  
**Repository:** [github.com/jagritvats/quantum-theta-free-probability](https://github.com/jagritvats/quantum-theta-free-probability)

This repository contains the self-contained verification suite and LaTeX manuscript accompanying *"The Quantum $\theta$-Product in Finite Free Probability: Two-Column Schur Collapse, Jacobi Christoffel–Darboux Kernels, Anticommutator Real-Root Annihilation, and Uniqueness of the Lie Bracket."*

---

## Summary of Certified Theorems

For deterministic $d\times d$ Hermitian matrices $A, B \in \mathcal{H}_d^{(G)}$ and Haar-random $U \in G(d)$ ($G \in \{O, U, Sp\}$, Dyson index $\beta \in \{1, 2, 4\}$), define the $U(1)$-interpolated Hermitian bilinear quantum product
$$M_\theta(A, B; U) := e^{i\theta} A U B U^* + e^{-i\theta} U B U^* A = \cos\theta\,\{A, UBU^*\} + \sin\theta\,i[A, UBU^*], \qquad \theta \in [0, \pi).$$

| Suite | Result | Certified Method (`certify_first_principles.py`) |
| :--- | :--- | :--- |
| **Check 1** | **Theorem 1 (Two-Column Schur Collapse & Rank-1 Commutator Collapse)** | Exact symbolic rank-2 immanant vanishing for $(1,1,1), (2,1,1), (1,1,1,1)$; exact $d=3$ Weingarten vs. two-column Schur identity; exact symbolic $C^{(2)}(t;4)$ and $C^{(4)}(t;4)$ rank-1 collapse at $\theta=\pi/2$ vs. full rank at $\theta=0$; exact $d=4$ Campbell rank-1 commutator cross-check. |
| **Check 2** | **Theorem 2 (Exact $d=2$ Sharp Trichotomy across $O(2), U(2), Sp(2)$)** | Exact symbolic Bloch-sphere / Weingarten equivalence and discriminant identity certifying $\cos^2\theta \le \beta/(\beta+1)$ for $\beta \in \{1,2,4\}$, plus explicit $4\times 4$ Dirac/Clifford Kramers square verification for $Sp(2)$. |
| **Check 3** | **Theorem 3 (Exact Jacobi Christoffel–Darboux Formula)** | Exact symbolic match between direct unitary Weingarten calculus and the monic Jacobi Christoffel–Darboux kernel $K_r^{(\alpha,\beta)}(\alpha_+(x,\theta), \alpha_-(x,\theta))$ across six $(d,p,q)$ involution cases. |
| **Check 4** | **Corollary 4 (Complete Real-Root Annihilation of Anticommutator)** | Exact diagonal sum-of-squares identity and exact Sturm root count $= 0$ for balanced $U(2n)$ anticommutators ($n=1\dots 12$, $d=2\dots 24$) and unbalanced $U(2n+1)$ Jacobi$(1,0)$ factors ($n=1\dots 4$). |
| **Check 5** | **Theorem 5 (Asymptotic Uniqueness of the Lie Bracket)** | Exact constant-term identity $P^{(U)}_{2n,\theta}(0) = (-4)^n \operatorname{monic}(P_n(s)P_{n+1}(s)/s)$ ($n=1\dots 6$), 50-digit `mpmath.iv` sign certification of $P_{3r+1}P_{3r+2}$ at $\cos(\pi/(4r+2))$, and outward-rounded enclosures of $\sqrt{1 - s_{\max}(n+1)^2}$. |
| **Check 6** | **Theorem 6 & Prop. 6.3 (Hard-Edge Bessel Criticality & Quantized Revival)** | Exact symbolic Jacobian identity $\partial_y f_1 = 2uf_2$; 50-digit 2D Krawczyk contraction certifying $u_* = 1.33693515729339750442358735151\ldots$; global positivity of $B(y,u) > 0$ on $[0,\infty)\times[0,u_*)$ via outward-rounded Watson tail ($y \ge 10$) + adaptive Lipschitz box subdivision; exact Darboux sine-kernel identity + $< 0.5\%$ bulk $K_{100}$ check; 50-digit IVT certification of all $90/90$ quantized revival angles $\theta_m = m\pi/(2n+2)$ for $1 \le n \le 12$. |
| **Check 7** | **Proposition 6.5 (Strict Dyson-Index Monotonicity at $d=4$)** | Exact symbolic integration over $O(4), U(4), Sp(4)$ CS densities certifying $\cos^2\theta_{c,\mathrm{inv}}^{(O)}(4) = \frac{20-2\sqrt{10}}{45} < \frac{2}{5} < \frac{112-8\sqrt{7}}{189}$ and zero real roots at $\theta = 0$. |

---

## Independent Verification

```bash
pip install -r requirements.txt
python -B -W error certify_first_principles.py
```

**Verification scope:** All seven mathematical certification suites execute deterministically via exact symbolic algebra (`SymPy`) and outward-rounded interval arithmetic (`mpmath.iv`), exiting with code `0` and zero warnings. The sole floating-point comparison in `certify_first_principles.py` is the explicit $< 0.5\%$ Darboux bulk asymptotic accuracy sanity check at $n = 100$ (Check 6C). Analytic arguments for all-dimension asymptotics are proved in `paper.tex`. No Lean 4 formalization is claimed or included in this repository.

---

## Contents

- `paper.tex` — Complete LaTeX manuscript (`amsart`)
- `certify_first_principles.py` — Standalone exact symbolic + outward-rounded `mpmath.iv` verification suite (all 7 checks)
- `.github/workflows/verify.yml` — Automated GitHub Actions CI running `python -B -W error certify_first_principles.py`
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `requirements.txt` — Citation, archival, and dependency metadata

## License

MIT License — Copyright (c) 2026 Jagrit Vats. See [LICENSE](LICENSE).
