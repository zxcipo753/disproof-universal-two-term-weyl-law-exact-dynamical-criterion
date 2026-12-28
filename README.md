# Counterexamples in every dimension and an exact dynamical criterion for two-term Weyl laws in Riemannian billiards

**Qian Peng and Peiwei Wu** · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Deposit metadata](.zenodo.json)

## Results

**Theorem A.** In every dimension $d\ge 2$, both ordinary two-term Weyl laws fail on a connected real-analytic Riemannian billiard of sign-changing sectional curvature. An open family returns after two transverse reflections. A positive-measure set of states is nonperiodic, so excluding globally Zoll billiards does not restore the laws. Section 3 gives the metric and mirror explicitly and proves existence of a suitable analytic obstacle. The construction concerns variable Riemannian metrics and leaves the Euclidean billiard question separate.

**Theorem B.** For each smooth metric, the Dirichlet and Neumann laws are equivalent. Each holds exactly when

$$
\lim_{R\to+\infty}\int_{\mathcal P} e^{iR L(z)}\,d\nu(z)=0.
$$

Here $R$ is frequency. The measure $\nu$ is Liouville measure on the interior unit cosphere. The regular periodic set $\mathcal P$ includes closed geodesics missing the boundary, and $L$ is the least positive return time to the same phase-space state. If the limit condition fails, neither count admits any constant second coefficient with remainder $o(R^{d-1})$.

**Theorem C.** On two smooth balls with a common Euclidean collar the periodic collision sets agree up to sets of flux zero and have positive flux. Both primitive-period distributions are atomless. On one ball both laws hold. On the other both fail and both spectra have order $R_j^{d-1}$ frequencies in the same shrinking windows along a sequence. The decaying example uses a probabilistic existence proof.

## Reading the proof

| Question | Location |
| --- | --- |
| How does a section return determine the fixed-time differential? | Section 2 |
| How does the obstacle preserve one family and break periodicity elsewhere? | Section 3 and Figure 1 |
| How are near-grazing states removed from the trace? | Sections 4 and 5, Appendix A |
| Why do all repetitions recover a positive unweighted measure? | Section 6, especially Lemma 6.2 |
| How can the same periodic collision data give opposite spectral outcomes? | Sections 7 and 8 |

The spectral proof uses the classical smooth-boundary nonperiodicity theorem and the regular Fourier integral calculus. The recent preprints in the introduction supply comparisons only. No theorem from an unrefereed 2025 or 2026 preprint is needed.

## Reproduction

From the directory containing these files, run the following commands.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The bibliography and vector figure are in the LaTeX source. Tectonic may download missing TeX packages on its first run. The check program requires Python 3.8 or newer, uses only the standard library and reads no external data.

| Checks | Scope |
| --- | --- |
| Local control and trace | A constant-curvature focus, the time and radius Hessian, eighth-root sums, Laplace limits and Gaussian tests of the translated spectral comb |
| Analytic table | Exact rational samples of the pole and curvature identities, projected mirror contacts, turning integrals and a numerical Jacobi zero bracket |
| Radial inversion | 100 rational beta-function normalizations, nine numerical angular advances and samples of the radial profile |
| Period distributions | Finite Cantor lengths, 1,023 adjacent digit jumps, finite Fourier products, dyadic divisibility, phase coding and sample bounds in the net argument |

The checks illustrate selected formulas. The return-set, propagation and measure arguments, the infinite constructions and the spectral asymptotics require the proofs in the paper.
