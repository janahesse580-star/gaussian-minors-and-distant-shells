# Matching penalties for random subsets and Gaussian principal minors

The proposed contributions are the uniform matching penalty in Theorem 2.1, its use with the Gaussian threshold in Theorems 4.2 and 5.1, and the quantitative distinction between sampling criteria in Theorems 6.1 and 7.1. Comparisons use natural logarithms and the versions linked below.

## Fixed-size samples

[Galvin and Marmorino, Theorem 3.2](https://arxiv.org/pdf/2410.19959v1#page=8) state Zykov's extremal count for **each** size of independent set with a given cap on independence number. The union of balanced cliques gives the extremum. The real-valued relaxation (2.3) is weaker for some nondivisible sizes. It is included with proof as background. [Mohr and Rautenbach](https://doi.org/10.1007/s00373-018-1969-6) discuss counts of maximum independent sets.

[S. J. Lee](https://doi.org/10.4134/BKMS.b170883), [KCI abstract](https://www.kci.go.kr/kciportal/landing/article.kci?arti_id=ART002390616), uses independent retention of the vertices of a uniform hypergraph. The displayed matching estimate there is an upper tail bound in terms of the number of edges and retention probability. Theorem 2.1 here controls the opposite tail via a negative exponential moment for sampling without replacement, in terms of the independence number before sampling. An extra thinning and a pair estimate under a quadratic tilt are the key steps. [H. Lee](https://doi.org/10.1017/fms.2026.10253) samples matchings of a linear hypergraph, a different law.

## Geometry and determinants

* The upper count in Lemma 3.1 follows from [Henk and Wills](https://doi.org/10.1007/s13366-020-00502-x), [Theorem 6.1](https://arxiv.org/pdf/2005.04267v1#page=10), for the ball of radius $r/2$ and enlargement parameter 2. The direct proof uses the same kind of averaging. The equal-block separation in the rates requires only the classical strict bound recorded on [p. 2 of Cohn and Zhao](https://arxiv.org/pdf/1212.5966v2#page=2), [journal](https://doi.org/10.1215/00127094-2738857).
* [Johnson, Moore and Ylvisaker](https://doi.org/10.1016/0378-3758(90)90122-B), [Lin and Tang after (19.8)](https://arxiv.org/abs/2203.06334v1), and [Pratola, Lin and Craigmile](https://arxiv.org/abs/1804.02089v3) document the weak-correlation connection of maximin and determinant designs. The first paper was available here in abstract form. [Karvonen, Särkkä and Tanaka](https://doi.org/10.1007/s11075-020-00973-y), [§§3–4](https://arxiv.org/abs/1912.07316v3), study truncated kernel expansions and approximation error. Theorem 4.2 uses the full Gaussian kernel, a log determinant threshold per point equal to $e^{-nt}$, and a two-sided cardinality estimate uniform over window and dimension.
* [Kulesza and Taskar](https://doi.org/10.1561/2200000044), [Proposition 5.1, (179)](https://arxiv.org/abs/1207.6083v4), give the sum of the fixed-size principal minors. The spectral factorization is [Mariet and Sra, Corollary 2.2](https://arxiv.org/abs/1605.08374v1). These computations and Hadamard–Fischer are standard. Theorem 5.1 identifies a limitation of using the normalized sum to certify a large selection, uniformly in the number of product candidates.

## Biased selection

[Atar, Chowdhary and Dupuis](https://doi.org/10.1137/130939730), [Theorem 2.1, (2.4)](https://arxiv.org/pdf/1310.6391v1#page=6), with exponents 1 and $p=q/(q-1)$, gives the change-of-measure inequality used in §5. Their convention is $R_q=D_q/q$. See also [Dupuis et al., Theorem 8](https://arxiv.org/abs/1805.06917v2) on rare events. The log-sum inequality and mixture convexity used at order one are classical.

The extra content here is the combination of the matching estimate, product fiber counts and small information budgets. In particular the sharp constant in Theorem 6.1 concerns the scale $M e^{-nt}/n$ at the unrestricted packing rate. Real product lists attain it along selected parameters. This does not classify all orders tending to one. The one-nat consequence of Theorem 7.1 has a stronger hypothesis on cardinality than the exponent comparison.

## Scope of the comparison

Searches on 27–28 December 2026 included arXiv and full-text indexing, journal records, institutional copies, Crossref, OpenAlex and public repositories. Terms covered random induced matching tails, independent-set counts, Gaussian designs, approximate Fekete points, determinant maximization, fixed-size point processes, parametric packing density, rare events and Rényi comparisons. Abstract-only evidence is identified above. No identical combination of estimates and quantifiers was located in the material examined. The search is incomplete and cannot establish priority.
