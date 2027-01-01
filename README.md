# Continuous Split-State Non-Malleable Codes under Persistent Entanglement
## Statistical Capacity and a Post-Quantum Rate Separation

**Qian Peng and Peiwei Wu** · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)  
Version 1.1.1 (prior [v1.1.0](https://doi.org/10.5281/zenodo.25859565)) · [Concept DOI 10.5281/zenodo.25823446](https://doi.org/10.5281/zenodo.25823446)

[Manuscript source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [License](LICENSE)

[Version 1.0.0](https://doi.org/10.5281/zenodo.25823447) was released December 31, 2026. The January 1, 2027 revision adds a finite-length converse for equal shares, matching balanced capacity under bounds on initial entanglement, and a plain-model construction for a prescribed polynomial horizon.

[Benedek Blackthorn, December 22, 2026](https://doi.org/10.5281/zenodo.25493976), §17.5, pp. 83–87, Theorem 17.2, Proposition 17.3 and Corollary 17.4, established the classical equal-share batch capacity $1/(T+1)$ and marker-feedback capacity $1/(2T)$ at zero communication. The leading balanced redundancy bound, signed-cell argument and greedy $(2T+1)$-coloring for random tables also appear there. Our statistical laboratories learn only whether to continue. Stopping a classical batch at the first rejection transfers achievability. The manuscript explains the converse for the unmarked, stopped record in Part I, Sections 1 and 11.

## Model and results

A classical message is stored in two classical strings. Two noncommunicating laboratories retain their original inputs, private histories and quantum memory. An observer sees the joint decoded record. By default a successful replacement allows another call and the first rejection ends the experiment. The rate counts every bit in both shares. All codes have perfect correctness and deterministic public decoding.

| Guarantee | Share lengths | Horizon | Rate |
| --- | --- | --- | --- |
| Statistical capacity over allocations | $(Tn,n)$ | Fixed $T\ge 1$ | $1/(T+1)$ (supremum) |
| Statistical, growing horizon | $(Tn,n)$ | $T\to\infty$ with $T^{10}\le n$ | $(1-o(1))/(T+1)$ |
| Statistical, checked padding | Equal | Fixed $T\ge 2$ | $1/(2T)$ (supremum for this construction) |
| Statistical capacity under the rank or entropy bound below | $(n,n)$ | Fixed $T\ge 2$ | $1/(T+1)$ |
| Statistical, stop also on first accepted replacement | $(n,n)$ | Every polynomial $H$ | At least $1/2-\xi$ |
| Post-quantum decisional LWE with fresh public CRS | $(n,n)$ | Every polynomial $T$ | $\lambda/(2(\lambda+1))$ |
| Post-quantum decisional LWE with zero CRS bits | $(n,n)$ | All $T\le L(\lambda)$ at the chosen lengths | $\lambda/(2(\lambda+1))$ |

**Part I, Sections 1–10** prove the statistical capacity over arbitrary allocations against spatially entangled laboratories. Rows one and three take the supremum over families as the fixed rational slack $\xi\in(0,1/2)$ decreases to zero. The growing-horizon family is separate. In the first-replacement variant, only an exact return of both full strings permits another call. A different encoding of the same message ends that experiment.

**Part I, Sections 11–13** give an exact necessary inequality for arbitrary $K$ and every positive integer split of $T$. It refines the leading bound $2n-(T+1)\log_2 K\ge 2\log_2(1/\varepsilon)-O_T(1)$ at positive rate and vanishing error. Section 12 explains the limits of product partitions. Section 13 combines auxiliary list samples, an event-specific reduction of measurement outcomes and a simultaneous metric net to cover entangled strategies chosen after publication of the table.

The balanced construction permits mixtures with Schmidt rank $d\le\lfloor 2^{n(T-1)/(2(T+1))}\rfloor$ per pure component or an ensemble with average entanglement entropy bounded by any specified $o(n)$ function. The deterministic table search terminates in finite, non-polynomial time. With unrestricted initial entanglement, balanced capacity remains between $1/(2T)$ and $1/(T+1)$.

**Parts II and III** use the same polynomial-modulus decisional LWE assumption against the stated quantum polynomial-time class. Both online simulations include an untouched quantum reference and permit efficient causal feedback of expanded plaintexts. The interface hides submitted codewords and copy flags. Under the uniform-only assumption all input generation and schedules must be uniform and efficient.

With a fresh public common reference string (CRS), one length schedule works for every polynomial horizon. The rate shown uses $k=\lambda H$ for overhead $H$ per share. With survival-only feedback, unconditional message independence of the template follows when all simulator inputs, including the public setup, are jointly independent of the message. Correlated preparation is covered by the joint simulation. In the plain model the block length grows with the prescribed polynomial budget $L(\lambda)$. Part III, Section 4 explains both uses of this budget. A single plain-model length schedule covering every polynomial horizon remains open.

## Reproducing the finite checks

Run from the package directory with Python 3.9 or newer and assertions enabled.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
~~~

The program uses the standard library and finishes with **PASS (exact finite checks only)**. Integers and rational arithmetic suffice for all examples.

- The statistical examples cover product cells, cipher identities, tuple measurements, Bell-state histories, both stopping rules and the growing-horizon bounds. The hash example checks labeled and unlabeled errors over 65,536 linear maps using exact rational bounds.
- The balanced examples cover signed moments, nonuniform occupancies, finite ceilings, partition tests, dependency graphs and measurement frames. At 44 interior scales the program checks both $2^{\lfloor cn\rfloor}$ and $\lfloor2^{cn}\rfloor$. It also checks 33 endpoint ranks by integer roots.
- The computational examples cover both schedules, bounded sampling, commitments, authentication, changed-key reports and feedback. For each nonzero six-bit difference the program checks the independent-row fingerprint count against all ordered row pairs. Direct recursion agrees with the reference-state computations on 8,192 public-CRS examples and 384 plain-model examples.

The checks do not establish the general security proofs or test LWE hardness. The asymptotic lengths can be very large. The program checks their arithmetic without allocating full codewords.

## Source and attribution

The self-contained LaTeX manuscript uses standard packages and an inline bibliography. The [citation file](CITATION.cff) and [Zenodo metadata](.zenodo.json) retain the first release date. The package is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Part I adapts the entropy tree, cipher, seeded extraction and spectral recovery arguments from Qian Peng and Peiwei Wu, [Near-Half-Rate Classical Split-State Non-Malleable Codes Against Arbitrary Entangled Quantum Tampering](https://doi.org/10.5281/zenodo.25820358), under CC BY 4.0. It develops the estimates for tuples of changed keys and stopped records in full. The authors’ [commuting-operator paper](https://doi.org/10.5281/zenodo.25821622) concerns a different model. The continuous experiments here use spatial tensor products and classical messages.

The [quantum-message companion (v1.2.0)](https://doi.org/10.5281/zenodo.25841291) permits delivery of a quantum input at most once. Here a classical copy may recur. Part III, Section 3 compares the simultaneous list estimates, including the additional local report used for plaintext feedback.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
