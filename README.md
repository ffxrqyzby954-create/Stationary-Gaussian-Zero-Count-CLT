# A spectral criterion for the central limit theorem for stationary Gaussian zero counts

Zhouding Liu · 27 December 2026 · AI-assisted preprint without independent peer review.

[PDF](Crossings.pdf) · [LaTeX](Crossings.tex) · [Machine-readable theorem](result.json) · [Citation](CITATION.cff)

## Classification problem

When is the standardized number of zeros of a stationary Gaussian process asymptotically normal? The starting points are [Jack Cuzick, Annals of Probability 4 (1976), 547–556](https://doi.org/10.1214/aop/1176996026), and Eric Slud, Annals of Probability 22 (1994), 1355–1380. We formulate the classification question in this research direction.

For a real centered unit-variance stationary Gaussian process with nonmonochromatic spectrum, finite positive spectral second moment and finite count variance on bounded intervals (Geman condition), put

$$m_j(T)=\int_{[j/T,(j+1)/T)}|1-x^2/\sigma^2|\,\rho(dx).$$

**Theorem.** The zero-count CLT holds if and only if the spectral probability has no atoms and

$$\max_j m_j(T)\Big/\sqrt{\sum_j m_j(T)^2}\to 0.$$

The bin condition is automatic for linear variance. An atom at the distinguished frequency pair can disappear from the bin masses while still destroying normal convergence. The proof treats that case by conditioning on a sinusoid.

## Dependencies

The argument uses [the companion variance theorem](https://github.com/ffxrqyzby954-create/Assaf-Buckley-Feldheim-Zero-Variance), itself an AI-assisted preprint, and the Gaussian interpolation estimate in [the quantitative winding paper](https://github.com/ffxrqyzby954-create/Buckley-Feldheim-Quantitative-Winding-CLT). The origin of the variance problem is [Assaf, Buckley and Feldheim (2023)](https://doi.org/10.1007/s00440-023-01218-4).

Run python3 check.py for numerical identities for the sinusoidal intensity, operator approximation and positive variance kernel. These are consistency tests only.

Search terms include stationary Gaussian zero count CLT, Cuzick, Slud, Geman condition, zero crossings, normal and nonnormal limits, conditional Rice formula, Wiener chaos, spectral concentration, long-range dependence and Gaussian variance mixtures.
