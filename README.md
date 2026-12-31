# Continuous Split-State Non-Malleable Codes under Persistent Entanglement
## Statistical Capacity and a Post-Quantum Rate Separation

Qian Peng and Peiwei Wu · December 31, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

This is the source and verification package for `continuous-entangled-split-state-nmc-phase-transition`. Two noncommunicating laboratories retain their original classical shares and quantum memory across calls. The observer sees the whole decoded record. By default a successful replacement allows another call, and the first rejection ends the experiment.

## Results

The rate counts the bits in both shares. All codes have perfect correctness and deterministic public decoding.

| Security and stopping rule | Share lengths | Horizon | Rate |
| --- | --- | --- | --- |
| Statistical, stop on rejection | $(Tn,n)$ | Fixed $T\ge 1$ | $1/(T+1)$ as a supremum over allocations |
| Statistical, stop on rejection | $(Tn,n)$ | $T\to\infty$ with $T^{10}\le n$ | $(1-o(1))/(T+1)$ |
| Statistical, stop on rejection or first accepted replacement | $(n,n)$ | Every polynomial $H$ | At least $1/2-\xi$ for fixed rational $0<\xi<1/2$ |
| Computational, public CRS, stop on rejection | $(n,n)$ | Every polynomial $T$ | $1/2-1/(2(\lambda+1))$ |

**Part I.** Section 1 proves the fixed-table upper bound for arbitrary allocations by counting labels and product cells. For fixed $T>1$ the attaining families use asymmetric shares. Padding gives $1/(2T)$ for equal lengths in the limit. The balanced capacity for $T\ge 2$ remains open. In the third row, continuation requires exact equality $(L',R')=(L,R)$ of both full strings. Another valid encoding of the same message ends the experiment. The statistical comparison concerns classical records.

**Part II.** The setup is a fresh common reference string. Under the stated post-quantum decisional LWE assumption with polynomial modulus, the simulation covers the expanded record jointly with an untouched quantum reference. The construction uses no NIZK, random oracle or rewinding. The advice allowed in the assumption matches that in the experiment. The uniform formulation requires uniform generation of the message and all other inputs. Section II.10 permits public polynomial-time causal feedback of expanded plaintexts with polynomial total time and communication. The ideal interface supplies these replies online.

## Reproduction

Run the following in the package directory. The checksums refer to the distributed files. Rebuilding the PDF may change its creation timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
tectonic main.tex
```

The verifier uses the Python 3 standard library and ordinary assertion settings. It uses exact arithmetic on fixed examples and ends with `PASS (exact finite checks only)`. Tectonic may fetch its standard TeX resources on first use.

- The statistical examples include product partitions with a singleton bin alphabet, independent polynomial offsets, a complex transpose control, a tuple measurement and the unlabeled hash inequality. Two four-call examples compare aggregated stopped laws over 256 history pairs each. The full-rank example retains entanglement. The 192 fixed-scale parameter cases are synthetic. The 240 growing-horizon cases use the construction's integer parameter choices.
- The computational examples include sampling, lengths, joint laws for 1,024 small commitment keys, signature and template decisions, feedback and absorbing failure. A direct computation with a quantum reference agrees with the sum over matching prefixes on 8,192 examples.
- The general operator estimates, asymptotic bounds, security proofs and labeled recovery argument are analytic. The program checks finite instances only. It neither implements a production cryptosystem nor tests the LWE assumption.

## Related one-use papers

Qian Peng and Peiwei Wu, [Near-Half-Rate Classical Split-State Non-Malleable Codes Against Arbitrary Entangled Quantum Tampering](https://doi.org/10.5281/zenodo.25820358). Part I adapts the one-use entropy tree, cipher, seeded extraction and spectral recovery arguments from this work under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). It extends the analysis to tuples of changed keys and stopped records.

Qian Peng and Peiwei Wu, [Near-Half-Rate Classical Split-State Non-Malleable Codes Under Commuting-Operator Tampering](https://doi.org/10.5281/zenodo.25821621). The present continuous model uses spatial tensor products.
