# Gaussian principal minors, distant shells and sampled convolution operators

**janahesse580 · v1.0.0 · 2026-12-28 · Research preprint collection · Not peer reviewed**

[中文说明](README.zh-CN.md) · [Versioned release](https://github.com/janahesse580-star/gaussian-minors-and-distant-shells/releases/tag/v1.0.0) · [Citation](CITATION.cff)

Version DOI [10.5281/zenodo.25707020](https://doi.org/10.5281/zenodo.25707020)

A Gaussian matrix on a finite or periodic set can detect close pairs or serve as a comparison for a long-range average. The first paper uses principal determinants to test separation. It asks which sampling laws on products of lists retain the best rate. The second studies actual shell counts and compares operators on separated points. It gives signed extremal constants and a sharp entropy correction for long edges. Each paper supplies its own normalizations and proofs.

* [Matching penalties for random subsets and Gaussian principal minors](paper/minors.pdf)
* [Distant shells and convolution operators on separated point sets](paper/shells.pdf)

## Papers

### Matching penalties for random subsets and Gaussian principal minors

**[Read the paper](paper/minors.pdf)** (11 pages) · [LaTeX](paper/minors.tex) · [Literature comparison](docs/minors-comparison.md)

#### Results

For $N$ labeled candidates choose $M$ distinct labels. Write $Z$ for the Gaussian principal determinant with entries $\exp(-nt\Vert x_i-x_j\Vert^2/2)$ and $L=M\exp(-nt)$. Use natural logs.

* **Theorem 2.1** gives an upper bound on the Laplace transform of the largest matching size in a uniform induced subgraph, with an explicit independence-number term. It applies to arbitrary finite simple graphs.
* **Theorem 4.2** bounds the maximum cardinality under $Z\ge e^{-L}$ in a ball of radius $R$. Its normalized log rate tends to the unrestricted packing rate in the same dimension as $R,t$ grow, with no relative growth assumption.
* **Theorem 5.1** treats all combinations of candidates from orthogonal block lists with a quadratic radius budget. It gives matching rates for the uniform mean determinant, for a small KL budget paired with a bound on the expected negative log determinant, and for a small Rényi divergence budget of order above one paired with a lower bound on the mean determinant. The exact budget, order and finite errors are specified in the theorem. Relative to the weighted block rates the loss is half the entropy of the dimension proportions.
* **Theorem 6.1 and Corollary 6.2** distinguish a KL budget paired with the mean determinant. In a fixed number of equal blocks with KL per label at most $e^{-bn}$ for fixed $b>0$, attaining the unrestricted rate forces $\liminf L/n\ge b$. A sequence of lists and radii attains this threshold. When $L$ is much larger, even the total KL can vanish faster than every fixed exponential.
* **Theorem 7.1** gives a separate information cost for exact separation in windows with $R/n$ tending to infinity. The cost is at least one nat per point asymptotically at relative capacity one.

The product bounds concern specified sufficient tests. The maximum over individual minors can behave differently. The exact transition for all Rényi orders approaching one remains open.

#### Checks

[check_selection.py](code/check_selection.py) uses rational envelopes, a Boolean subset transform over edges and integer determinants. It checks all 33,866 graphs of orders two through six, 168,146 pairs of graph and sample size, and 5,364 nonempty Gaussian principal minors including singular cases. The stronger linearized test used in small orders has no claimed extrapolation.

[check_bias.py](code/check_bias.py) checks dyadic versions of the change-of-measure steps on 432 sampling laws, 120 power inequalities for rare mixtures and 32 choices of explicit construction parameters using rational bounds. Its graph matching recursion is separate from the transform in the first program. These tests leave the general inequalities and asymptotics to the proof.

### Distant shells and convolution operators on separated point sets

**[Read the paper](paper/shells.pdf)** (22 pages) · [LaTeX](paper/shells.tex) · [Literature comparison](docs/shells-comparison.md)

#### Results

At separation one let $\rho_*=2^n\Delta_n/V_n$ be the largest possible center intensity, as a supremum over all packings. The three parts have different hypotheses.

* **Theorems 3.1, 4.1 and 5.1.** On a periodic input of intensity $\rho$ with $\log(\rho_*/\rho)=o(n)$, the fixed large radius assertion is a weighted lower bound on actual shell counts. The local limits on the scale $n(r^2/R^2-1)$ hold for sufficiently fast growing radii, or outside a set of controlled logarithmic measure above an arbitrarily slowly diverging radius. A common nonincreasing low-frequency factor remains. Endpoint images are counted.
* **Theorems 6.1, 7.1 and 8.1.** On arbitrary separated sites the matrices sample radial kernels on Euclidean space and divide the entries by $\rho_*$. The ball of radius $R$ and Gaussian of covariance $R^2 I_n/n$ have a signed first correction. For $R/\sqrt n$ tending to infinity the limiting largest and smallest Rayleigh quotients of $n$ times the difference over all the inputs are $2(\sqrt2-1)e^{\sqrt2-2}$ and $-2(\sqrt2+1)e^{-2-\sqrt2}$. Each extreme is approached on finite sets and on periodic sets. For the normalized inverse-power tail at $r\ge R$ or $r>R$, the uniform error retains $p/T_R$, with $T_R=\min(R^2/16,e^{n/100})$. The sharp equivalents have additional hypotheses.
* **Theorems 9.1 and 10.1, §11.** At relative intensity tending to one and under the radius and exponent conditions of the paper, the rescaled log distance on weighted tail edges has a uniform relative exponential tail estimate. The entropy includes the period image conditional on the starting label. Near $p=1$ the leading lower correction due to the density deficit $\delta$ is $-\delta/(e(p-1))$ with separate radius and smaller-order errors. Whole-cell strip deletions realize this coefficient.

The results give no decorrelation theorem at every fixed distance, maximal inequality, or estimate of the full untruncated pressure.

#### Checks

[check_shells.py](code/check_shells.py) checks rational margins, angular quadrature against an even-moment expansion, ordered-edge identities for both endpoint choices and the periodic strip overlap. The angular integral uses a finite cutoff and is a numerical check. [check_mixtures.py](code/check_mixtures.py) checks finite-frequency bounds by rational arithmetic and compares an incomplete gamma formula with direct quadrature at eight values of the exponential rate. It also tests the signed covariance and the integrated radius error. All general estimates, sharpness statements and limits are proved in the paper.

## Reproduce

Use Python 3.12 in a clean virtual environment. The reference logs use CPython 3.12.16. From the top of the extracted release run

```sh
python -m venv .venv
# Activate the environment, for example "source .venv/bin/activate" on Unix
# or ".venv\Scripts\Activate.ps1" in PowerShell.
python -m pip install -r requirements.txt
python verify.py
```

The [manifest](SHA256SUMS.txt) lists the SHA-256 digest of every distributed file except itself. Keep the original bytes, including LF line endings. The verifier checks those digests, runs each script under `code/` with assertions enabled and compares standard output to the corresponding log under `results/`. For a digest check alone use `python verify.py --skip-examples`. On systems with different numerical libraries, inspect any last-digit changes. The optional `--allow-output-differences` prints changes while still requiring every script to succeed. The recorded checks used strict comparison. Finite tests help detect errors and do not prove asymptotic assertions.

For a clean typesetting check install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python verify.py --skip-examples --pdf
```

The build uses Tectonic 0.17.0 (build 20260731). The first run may need Internet access for TeX packages. Each standalone source includes its bibliography. The verifier uses a temporary directory, checks the compilation log and leaves the published PDFs unchanged. PDF metadata and font subsets can differ between builds. The manifest identifies the distributed PDFs.

## Research process and status

janahesse580 set the objectives, directed the research and authorized public release. OpenAI Codex performed substantial mathematical development, proof revision, literature searches, programming, verification and writing. The checks were internal. There has been no external peer review. The literature comparison is limited to the sources examined and makes no priority guarantee. The question whether $-\log_2(\Delta_n)/n$ converges for the optimal density of unrestricted Euclidean sphere packings remains open.

## Reuse

The original paper material, TeX sources, documentation and result logs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original programs are under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for scope and [CITATION.cff](CITATION.cff) for citation metadata.

## Suggested citation

janahesse580 (2026). *Gaussian principal minors, distant shells and sampled convolution operators*. Version 1.0.0. Zenodo. [10.5281/zenodo.25707020](https://doi.org/10.5281/zenodo.25707020). For a specific paper, give its title and page or theorem number as well.
