# SigDoTS v0.2.5.2 fast path (working copy, 18 Nov 2026)

Copy of the paper's v0.2.5.2 code (`../reference_v0.2.5.2/`, md5 in the HPCC
README) with one switch, off by default:

```r
options(sigdots.fast = TRUE)
```

With the switch off, every function behaves exactly as v0.2.5.2. With it on,
the null model is unchanged (Matérn 3/2, η = 1, ℓ = kNN5, spiked Σg about the
node mean); only the linear algebra differs. File names are unchanged, so
`ensure_spasigclust_hc_dependencies(script_dir = <this folder>)` loads it.

| Where | v0.2.5.2 | Fast path | Why it is equivalent |
| --- | --- | --- | --- |
| `build_exact_spatial_backend` (core) | `eigen(K)`; backend `dense_exact` | `chol(K)` stored as a triangular `Matrix`; backend `dense_chol`; falls back to eigen if K is not positive definite | K = R'R. Simulation R'E has covariance K. Whitening R^{-T}X = Q Σs^{-1/2} X with Q orthogonal, so the singular values and right singular vectors used by the spiked fit are the same |
| `spatial_whiten` / `spatial_correlate` (core) | two dense GEMMs with U, λ | `spatial_whiten_chol`: one triangular solve; `spatial_correlate_chol`: one triangular multiply | as above |
| `build_vecchia_spatial_backend` + Vecchia whiten/correlate (core) | R loop over genes calling `GpGp::Linv_mult` / `GpGp::fast_Gp_sim_Linv` | the same inverse Cholesky factor as one sparse lower-triangular matrix `Li`; whitening `Li %*% X`, simulation `solve(Li, E)` | same factor, same operations; agreement 1e-15 in profiling |
| `build_vecchia_spatial_backend` ordering and neighbour search (core) | `GpGp::order_maxmin` and `GpGp::find_ordered_nn` draw from the global RNG, so a node's Vecchia ordering, neighbour sets and inverse Cholesky factor depend on the RNG history before its fit | the same calls, in the same order, under a local fixed seed (20261118; helper `.with_local_seed`), restoring the caller's RNG state afterwards; checked: two builds identical, caller RNG unchanged | reproducibility, not speed: the same node always gets the same approximation. Found in validation: two v0.2.5.2 builds of the COAD ROI root backend differ (top-30 spike variances 2.6e-5, subspace sine 0.007), the whole fast-vs-reference difference at that node |
| `spiked_cov_est_from_whitened` (core) | full `svd(Xw)` | `irlba` top r_cap + 10 triplets (tol 1e-10, deterministic start); total variance from the Frobenius norm | only the top r_cap eigenvalues and vectors are used |
| `compute_region_centroids_pca` (tree utils) | `prcomp(X, rank. = d)` (full SVD) | `irlba::prcomp_irlba(X, n = d)` (tol 1e-10, deterministic start) when d < min(dim)/2 | same top-d scores up to sign; centroid distances and Ward merges unchanged |

Not changed: BANKSY and every upstream clustering call (the null must rerun the
user's pipeline), the k-means fallback PCA in the BayesSpace utilities, the
test statistic, the p-value scheme and the replicate budget rule.

The fast path draws a different square root of Σs, so for the same replicate
seed the null datasets differ from v0.2.5.2's; the null distribution is the
same. Published p-values are reproduced only with the switch off.

Validation: `../20261118_v0.2.5.2fast_Validate.R` (HPCC), rules set in advance
in Notion ("Optional new results", section 2).
