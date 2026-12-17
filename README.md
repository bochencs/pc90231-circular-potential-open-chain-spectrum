# PC-90231: Least-Cost Path Formula for the Limiting Spectrum of an Open Chain with a Circular Complex Potential

Complete mathematical proof, exact algebraic verification script, and Lean 4.35.0 companion formalization for **PC-90231** (*Does a least-cost path formula determine the spectrum of an open chain with a circular complex potential?*, settling the spectral conclusion of Boris Shapiro's Conjecture 10.17 for all proper circular arcs and $0 < \alpha \le 1/4$).

## Main Result

Fix any hopping $0 < \alpha \le 1/4$, starting angle $\varphi \in \mathbb R$, and proper arc length $0 < \theta < 2\pi$. Let $H_N$ be the $N \times N$ Dirichlet tridiagonal matrix
$$(H_N u)_j = \alpha(u_{j-1} + u_{j+1}) + e^{i(\varphi + j\theta/N)} u_j, \quad 0 \le j < N, \qquad u_{-1} = u_N = 0,$$
and let $\mu_N = \frac{1}{N}\sum_{k=1}^N \delta_{\lambda_k(H_N)}$ be its empirical eigenvalue distribution counting algebraic multiplicity. Then $\mu_N$ converges weakly as $N \to \infty$ to a unique compactly supported probability measure $\mu$ on $\mathbb C$ whose logarithmic potential satisfies
$$\int_{\mathbb C} \log|E - z|\,d\mu(z) = \log\alpha + \frac{\sum_{j=0}^m D_j - 2 C_*}{\theta} = \log\alpha + \sum_{j=0}^m A_j - 2 C(E)$$
for planar Lebesgue-almost-every $E \in \mathbb C$, where $D_j = \theta A_j$ are the angular interval dispersion integrals and $C_* = \theta C(E)$ is the minimum admissible history cost (including two-crossing arcs traversed the longer way around the unit circle).

## Repository Contents & Verification Scope

- [`PROOF.md`](PROOF.md): Complete self-contained analytic proof (§§1–7).
- [`PC90231.lean`](PC90231.lean): Auxiliary Lean 4.35.0 / Mathlib formalization of 8 algebraic and inequality lemmas (`conserved`, `plucker`, `replacement`, `two_crossings`, `five_costs`, `far_loss`, `dominant_history`, `opposite_arc`), verified with `-DwarningAsError=true` and standard axioms `[propext, Classical.choice, Quot.sound]` only.
- [`verify_pc90231.py`](verify_pc90231.py): Pure Python standard-library exact polynomial and rational identity verifier checking WKB transport cancellation, staggered determinant symmetry, Plücker neighbor replacement, leading-minor recurrences, endpoint differential rational identities, and two-crossing word parity. (These companion files verify the finite algebraic reductions and strict constant inequalities; the complex-WKB $\bar\partial$ analysis and $N \to \infty$ potential-theory convergence are proved in `PROOF.md`.)
- [`check_lean.sh`](check_lean.sh), [`lakefile.toml`](lakefile.toml), [`lean-toolchain`](lean-toolchain), [`lake-manifest.json`](lake-manifest.json): Portable Lean 4.35.0 build configuration.
- [`outputs/verification_output.txt`](outputs/verification_output.txt): Recorded verification output.
- [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) & [`trace/session_trace.jsonl`](trace/session_trace.jsonl): Chronological session overview and redacted UTC event trajectory.
- [`SHA256SUMS.txt`](SHA256SUMS.txt): SHA-256 integrity manifest.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc90231.py
shasum -a 256 -c SHA256SUMS.txt
```
