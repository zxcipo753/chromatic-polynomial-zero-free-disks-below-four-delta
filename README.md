# Improved zero-free disks for chromatic polynomials via centered forest cancellation and private-color weights

Peiwei Wu and Qian Peng · December 11, 2026

Correspondence to Qian Peng at qianpeng@student.unimelb.edu.au.

[Read the preprint](chromatic_zero_free_disks.pdf) · [Version DOI 10.5281/zenodo.25068878](https://doi.org/10.5281/zenodo.25068878) · [All versions, 10.5281/zenodo.25068877](https://doi.org/10.5281/zenodo.25068877)

## Results

Let $\chi_G(q)$ be the chromatic polynomial of a finite simple graph $G$ of maximum degree at most $\Delta$. We establish improved complex zero-free disk bounds in four regimes:

1. **General graphs**: $\chi_G(q) \neq 0$ whenever $|q| \ge 3.827(\Delta - 1)$ for $\Delta \ge 3$ (and $|q| \ge 3.827\Delta$ for all $\Delta \ge 1$), improving the $4.25\Delta$ bound of Bencs and Regts.
2. **Claw-free graphs**: for pair independence ratio $\kappa \in [0, 1]$ and $\Delta \ge 2$, $\chi_G(q) \neq 0$ whenever $|q| \ge \min\{3.074,\; 2.625 + 0.458\kappa\}\Delta$ (and $|q| \le \Delta$ contains all roots when $\kappa = 0$), improving the $3.81\Delta$ bound of Bencs and Regts and the $3.802747\Delta$ (and $3.595574\Delta$ for $(K_{1,3}, C_4, K_4-e)$-free graphs) bounds of Fialho and Procacci.
3. **Finite-degree bounds**: refined constants $K_3 \le 2.080$, $K_4 \le 2.535$, $K_5 \le 2.805$, $K_6 \le 2.985$, $K_{20} \le 3.607$, and $K_{100} \le 3.78873$.
4. **Large-girth graphs**: for every graph of maximum degree $\Delta \ge 1$ and girth at least $21{,}000{,}002$, $\chi_G(q) \neq 0$ whenever $|q| \ge 3.590\Delta$, strictly below the Lambert-$W$ barrier $1/W(e^{-1}) \approx 3.59112148$. We also record refined finite-$\Delta$ limiting bounds $K_{3,\infty} \le 1.943$, $K_{4,\infty} \le 2.363$, $K_{5,\infty} \le 2.611$, $K_{6,\infty} \le 2.775$, $K_{20,\infty} \le 3.347$, and $K_{100,\infty} \le 3.546$.

The general and claw-free bounds combine exact neighborhood inclusion--exclusion with a half-sum averaging of good and bad restricted acyclic-orientation forests, extracting the single-vertex deletion ratio into a multi-center complex projection. The large-girth bound pairs a phase-dependent edge-hitting tree test with a near-positive-axis zero-free lemma proved using negative private-color weights.

## Source and verification

The [LaTeX source](chromatic_zero_free_disks.tex) contains all proofs and Figure 1. To reproduce the PDF, run

```sh
SOURCE_DATE_EPOCH=1796947200 tectonic -X compile chromatic_zero_free_disks.tex --keep-logs
```

The [companion verifier](verify.py) uses only the Python 3.8+ standard library. No certificate decision uses floating-point arithmetic: all scalar inequalities are checked in `fractions.Fraction`, and independent finite-graph ground-truth checks (independent-set partition enumeration, exhaustive acyclic orientation counting, complex-circle invariants across ten benchmark graphs including eight claw-free graphs, and $171$ exact private-weight states under $\Delta = 100$) run over exact Gaussian rationals $\mathbb{Q}[i]$. The analytical reductions, combinatorial bijections, convexity arguments, and inductions are proved in the manuscript.

```sh
PYTHONHASHSEED=17 python3 -I -B -W error verify.py
PYTHONHASHSEED=17 python3 -O -B -W error verify.py
PYTHONHASHSEED=913 python3 -I -B -W error verify.py
PYTHONHASHSEED=913 python3 -O -B -W error verify.py
shasum -a 256 -c SHA256SUMS.txt
```

Each Python invocation prints identical output ending in `PASS`. The manuscript and documentation are licensed under CC BY 4.0, and `verify.py` is licensed under the MIT License; see [LICENSE](LICENSE).
