# Counterexamples in every dimension and an exact dynamical criterion for two-term Weyl laws in Riemannian billiards

**Qian Peng and Peiwei Wu** · First released December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Deposit metadata](.zenodo.json)

[Original publication on Zenodo](https://doi.org/10.5281/zenodo.25724621)

This expanded manuscript gives a sharp concentration bound with an equality criterion. It also constructs three metrics with exactly the same periodic collision set, including an example where both two-term laws fail without concentration in shrinking windows. The linked archive contains the original two examples.

## Results

**Theorem B.** On every compact smooth Riemannian manifold of dimension $d\ge2$ with smooth boundary, the ordinary Dirichlet and Neumann two-term Weyl laws are equivalent. Each holds exactly when

$$
\lim_{R\to+\infty}\int_{\mathcal P}e^{iRL(z)}\,d\nu(z)=0.
$$

Here $R$ denotes frequency. The measure $\nu$ is Liouville measure on the interior unit cosphere. The regular periodic set $\mathcal P$ includes closed geodesics missing the boundary. The primitive period $L$ is the least positive return time to the same position and direction. No convexity or nontrapping hypothesis is needed. If the condition fails, neither count admits any constant second coefficient with remainder $o(R^{d-1})$.

**Proposition 6.3.** The upper limit of the number of eigenfrequencies in shrinking windows at $R$, divided by $R^{d-1}$, is bounded by

$$
\mathcal C=(2\pi)^{1-d}\int_{\mathcal P} L(z)^{-1}\,d\nu(z).
$$

The normalized absolute remainder has upper limit at most $\mathcal C/2$. Equality in either bound is equivalent to asymptotic alignment of the primitive return phases in mean square.

**Theorem A.** In every dimension $d\ge2$ a connected real-analytic billiard has sectional curvature of both signs, positive measure of nonperiodic rays and an open family returning after two transverse reflections. Almost every periodic state has primitive period $2\pi$. Both laws fail and both bounds are attained. The metric and mirror are explicit. The obstacle is chosen by an existence argument. These examples concern variable Riemannian metrics.

**Theorem C.** Three smooth metrics on the ball have a common Euclidean collar, strictly convex boundary, no trapped interior geodesics and exactly the same set of periodic collision states in the collar coordinates. The set has positive flux, and every individual positive return time has a null fixed set. The primitive-period distributions are atomless and the constant $\mathcal C$ is common to the three metrics.

| Metric | Dirichlet and Neumann counts |
| --- | --- |
| First | Both ordinary laws hold. |
| Second | Both fail. Every normalized translated spectral limit has a bounded density that extends to an entire function. The difference of the counts still has its expected leading boundary term. |
| Third | Both fail. Both spectra attain $\mathcal C$ in the same shrinking frequency windows along one sequence. |

In Section 8 the gap integrals use the same random variables at three rationally related scales. The ratios preserve the rationality of every angle divided by $2\pi$. The least periods at exceptional momenta need not agree. Proposition 8.1 distinguishes Fourier decay, nondecay with bounded limiting densities, and recurrence of the digit sums. A separate dyadic construction gives an explicit example of the third behavior.

## Reading the proof

| Question | Location |
| --- | --- |
| How does a section return determine the fixed-time differential? | Section 2 |
| Which rays survive the analytic obstacle? | Section 3 and Figure 1 |
| How are singular rays removed from a band trace? | Sections 4 and 5, Appendix A |
| Why do all repetitions recover the unweighted criterion? | Section 6, Lemma 6.2 |
| When do shrinking windows attain the upper bound? | Section 6, Proposition 6.3 |
| How can the same periodic set give different limits? | Sections 7 and 8 |

The spectral proof uses the classical smooth-boundary nonperiodicity theorem and Fourier integral calculus for transverse reflections. The recent preprints in the introduction give context. The proofs require no theorem from an unrefereed preprint.

## Reproduction

The bibliography and vector figure are embedded in the source. To build the paper and run the independent finite checks, use the following commands.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

Tectonic may download missing packages on its first run. The script requires Python 3.8 or newer, uses only the standard library and reads no external data.

| Calculations | Scope |
| --- | --- |
| Exact arithmetic | Curvature samples, saddle determinants, 100 Abel normalizations, Cantor lengths, 1,023 digit jumps, dyadic coding, 72 coupled gap inversions, rational scale ratios, box recurrence, residue deletion and a tent-density model of the sawtooth |
| Numerical tests | A focus, mirror coordinates, turning integrals, Jacobi variation, angular inversion, phase factors, finite cosine products and a Gaussian test of the translated spectrum |

The proofs are analytic. Finite tests do not establish propagation, the structure of the periodic set, the limiting laws or almost-sure existence.
