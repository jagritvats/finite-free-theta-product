# Interpolating the Finite Free Anticommutator and Commutator

**Author:** Jagrit Vats (Independent Researcher, Bengaluru, India · [ORCID 0009-0007-6256-031X](https://orcid.org/0009-0007-6256-031X) · [github.com/jagritvats](https://github.com/jagritvats))  
**Repository:** [github.com/jagritvats/finite-free-theta-product](https://github.com/jagritvats/finite-free-theta-product)  
**Archive:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24868742.svg)](https://doi.org/10.5281/zenodo.24868742) (v1.1.0)

This repository contains the verification script and LaTeX manuscript accompanying *"Interpolating the Finite Free Anticommutator and Commutator: A Jacobi Christoffel–Darboux Formula and Failure of Real-Rootedness Away from the Commutator."*

---

## What the script checks

For Hermitian $d\times d$ matrices $A, B \in \mathcal{H}_d^{(G)}$ and Haar-distributed $U \in G(d)$ ($G \in \{O, U, Sp\}$, Dyson index $\beta \in \{1, 2, 4\}$), the paper studies the expected characteristic polynomial of the $\theta$-rotated product
$$M_\theta(A, B; U) := e^{i\theta} A U B U^* + e^{-i\theta} U B U^* A = \cos\theta\,\{A, UBU^*\} + \sin\theta\,i[A, UBU^*], \qquad \theta \in [0, \pi).$$

The general statements are proved in `paper.tex`. Except for the computer-assisted part of Theorem 6.1 (Check 6, see Remark 6.2 of the paper), the checks below verify special cases or ingredients; they are consistency checks, not proofs of the all-$d$ statements. Numbering follows the compiled `paper.pdf`.

| Check | Paper result | What `certify_first_principles.py` verifies |
| :--- | :--- | :--- |
| **Check 1** | Lemma 2.1, Theorem 2.2 (two-column Schur reduction) | Rank-2 immanant vanishing for $(1,1,1), (2,1,1), (1,1,1,1)$; exact $d=3$ Weingarten polynomial vs. the two-column Schur form; exact $C^{(2)}(t;4)$, $C^{(4)}(t;4)$ and their rank at $\theta=\pi/2$ vs. $\theta=0$; exact $d=4$ cross-check against Campbell's commutator formula. |
| **Check 2** | Theorem 3.1 ($d=2$ thresholds for $O(2), U(2), Sp(2)$) | Exact discriminant identity giving $\cos^2\theta \le \beta/(\beta+1)$ for $\beta \in \{1,2,4\}$; agreement with direct $U(2)$ Weingarten calculus; the $4\times 4$ Clifford computation showing the $Sp(2)$ determinant is a square. |
| **Check 3** | Theorem 4.1 (Jacobi Christoffel–Darboux formula) | Exact symbolic agreement between direct Weingarten calculus and the Christoffel–Darboux formula in six $(d,p,q)$ cases with $d \le 4$. |
| **Check 4** | Corollary 4.2 (balanced anticommutator has no real roots) | Exact Sturm counts ($=0$) for balanced $U(2n)$ anticommutators, $n=1,\dots,12$, and unbalanced $U(2n+1)$ Jacobi$(1,0)$ factors, $n=1,\dots,4$. |
| **Check 5** | Theorem 5.1 (failure of real-rootedness for $\theta\neq\pi/2$) | Exact constant-term identity for $n=1,\dots,6$; 50-digit interval sign check of $P_{3r+1}P_{3r+2}$ at $\cos(\pi/(4r+2))$ for $r=1,\dots,4$; interval enclosures of $\sqrt{1 - s_{\max}(n+1)^2}$. |
| **Check 6** | Theorem 6.1 (computer-assisted part, Remark 6.2), Proposition 6.4, Remark 6.6 | Symbolic identity $\partial_y f_1 = 2uf_2$; 50-digit Krawczyk test enclosing $(y_*, u_*)$, $u_* = 1.336935157293397504423587351513\ldots$; positivity of $\mathcal{B}(y,u)$ on $[0,\infty)\times[0,u_*)$ via interval tail bounds ($y \ge 10$) and adaptive bisection; symbolic identity in the proof of Proposition 6.4 plus a floating-point check at $n=100$ (relative error $< 0.5\%$); interval sign-change counts showing real-rootedness at $\theta_m = m\pi/(2n+2)$ for all $1 \le n \le 12$, $1\le m\le n+1$. |
| **Check 7** | Proposition 6.7 (balanced involutions at $d=4$) | Exact integration over the $O(4), U(4), Sp(4)$ CS densities giving $\cos^2\theta_{c,\mathrm{inv}}^{(O)}(4) = \frac{20-2\sqrt{10}}{45} < \frac{2}{5} < \frac{112-8\sqrt{7}}{189}$, and no real roots at $\theta = 0$. |

---

## Independent Verification

```bash
pip install -r requirements.txt
python -B -W error certify_first_principles.py
```

**Verification scope:** All seven checks execute deterministically via exact symbolic algebra (`SymPy`) and outward-rounded interval arithmetic (`mpmath.iv`), exiting with code `0` and zero warnings. The sole floating-point comparison in `certify_first_principles.py` is the explicit $< 0.5\%$ Darboux bulk asymptotic accuracy sanity check at $n = 100$ (Check 6C). Analytic arguments for all-dimension asymptotics are proved in `paper.tex`. No Lean 4 formalization is claimed or included in this repository.

---

## Contents

- `paper.tex` — Complete LaTeX manuscript (`amsart`)
- `paper.pdf` — Compiled manuscript
- `certify_first_principles.py` — Standalone exact symbolic + outward-rounded `mpmath.iv` verification suite (all 7 checks)
- `.github/workflows/verify.yml` — Automated GitHub Actions CI running `python -B -W error certify_first_principles.py`
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `requirements.txt` — Citation, archival, and dependency metadata

## License

MIT License — Copyright (c) 2026 Jagrit Vats. See [LICENSE](LICENSE).
