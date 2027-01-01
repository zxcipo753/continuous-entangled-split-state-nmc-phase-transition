# Continuous Split-State Non-Malleable Codes under Persistent Entanglement
## Statistical Capacity and a Post-Quantum Rate Separation

**Qian Peng and Peiwei Wu** · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)  
Version 1.1.0 · [Concept DOI 10.5281/zenodo.25823446](https://doi.org/10.5281/zenodo.25823446)

[Manuscript source](main.tex) · [Open questions](OBSTRUCTION.md) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [License](LICENSE)

First released December 31, 2026. The January 1, 2027 revision adds a finite-length converse for equal shares, matching balanced capacity under bounds on initial entanglement, and a plain-model construction for a prescribed polynomial horizon.

## Model and results

A classical message is stored in two classical strings. Two noncommunicating laboratories retain their original inputs, private histories and quantum memory. An observer sees the joint decoded record. By default a successful replacement allows another call and the first rejection ends the experiment. The rate counts every bit in both shares. All codes have perfect correctness and deterministic public decoding.

| Guarantee | Share lengths | Horizon | Rate |
| --- | --- | --- | --- |
| Statistical capacity over allocations | $(Tn,n)$ | Fixed $T\ge 1$ | $1/(T+1)$ |
| Statistical, growing horizon | $(Tn,n)$ | $T\to\infty$ with $T^{10}\le n$ | $(1-o(1))/(T+1)$ |
| Statistical, checked padding | Equal | Fixed $T\ge 2$ | $1/(2T)$ in the limit |
| Statistical capacity under the rank or entropy bound below | $(n,n)$ | Fixed $T\ge 2$ | $1/(T+1)$ |
| Statistical, stop also on first accepted replacement | $(n,n)$ | Every polynomial $H$ | At least $1/2-\xi$ |
| Post-quantum decisional LWE with fresh public CRS | $(n,n)$ | Every polynomial $T$ | $\lambda/(2(\lambda+1))$ |
| Post-quantum decisional LWE with zero CRS bits | $(n,n)$ | All $T\le L(\lambda)$ at the chosen lengths | $\lambda/(2(\lambda+1))$ |

**Part I, Sections 1–10** prove the statistical capacity over allocations, including the asymmetric construction for $T>1$, and the growing-horizon guarantee. The first-replacement variant continues only on exact equality of both full strings. A different encoding of the same message ends that experiment. Its slack $\xi$ is any fixed rational in $(0,1/2)$.

**Part I, Sections 11–13** prove the integer finite-length bound for $K$ messages and derive $2n-(T+1)\log_2 K\ge 2\log_2(1/\varepsilon)-O_T(1)$ at positive rate and vanishing error. The balanced construction permits mixtures of pure initial states of Schmidt rank $d\le\lfloor 2^{n(T-1)/(2(T+1))}\rfloor$ per component, or average pure-component entanglement entropy $o(n)$. Its deterministic table search terminates in finite, non-polynomial time. With unrestricted initial entanglement the dimension-independent balanced capacity remains between $1/(2T)$ and $1/(T+1)$. [Section A](OBSTRUCTION.md#a-balanced-statistical-capacity) explains the distinction between product partitions and full tampering.

**Parts II and III** use the same polynomial-modulus decisional LWE assumption against the stated quantum polynomial-time class. Both online simulations include an untouched quantum reference and permit efficient causal feedback of expanded plaintexts. Under the uniform-only assumption all input generation and schedules must be uniform and efficient. With a fresh public common reference string (CRS), one length schedule works for every polynomial horizon. In the plain model, for each prescribed polynomial budget $L(\lambda)$, the block length grows with $L$. A single fixed block length schedule covering arbitrary polynomial $T$ remains open. [Section B](OBSTRUCTION.md#b-plain-model-horizons) explains both uses of the budget.

## Reproducing the finite checks

Run from the package directory with Python 3.9 or newer and assertions enabled.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error ./verify.py
~~~

The program uses the standard library and finishes with **PASS (exact finite checks only)**. Integers and rational arithmetic suffice for all examples.

- The statistical examples cover product cells, cipher and hash identities, tuple measurements, Bell-state histories, both stopping rules and the growing-horizon bounds.
- The balanced examples cover signed moments, nonuniform occupancies, finite ceilings, partition tests, rank bounds, dependency graphs and measurement frames.
- The computational examples cover both length schedules, bounded sampling, commitment laws, authentication, changed-key reports and feedback. Direct recursion agrees with the reference-state computations on 8,192 public-CRS examples and 384 plain-model examples.

The checks do not establish the general security proofs or test LWE hardness. The asymptotic lengths can be very large. The program checks their arithmetic without allocating full codewords.

## Source and attribution

The self-contained LaTeX manuscript uses standard packages and an inline bibliography. The [citation file](CITATION.cff) and [Zenodo metadata](.zenodo.json) retain the first release date. The package is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Part I adapts the entropy tree, cipher, seeded extraction and spectral recovery arguments from Qian Peng and Peiwei Wu, [Near-Half-Rate Classical Split-State Non-Malleable Codes Against Arbitrary Entangled Quantum Tampering](https://doi.org/10.5281/zenodo.25820358), under CC BY 4.0. It develops the estimates for tuples of changed keys and stopped records in full. The authors’ [commuting-operator paper](https://doi.org/10.5281/zenodo.25821621) concerns a different model. The continuous experiments here use spatial tensor products and classical messages.
