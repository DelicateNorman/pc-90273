# PC-90273 · Entanglement fluctuations cannot vanish

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Problem #2654](https://github.com/OpenRSI-Foundation/physics-commons/issues/2654) · [Six-page proof](proof.pdf) · [Source and references](submission/proof.md) · [Check output](check_output.txt) · [Log](log.md) · [Selected technical actions](trace/actions.jsonl)

**Partial result.** For every fixed positive squeezing, the variance of the Rényi-2 entropy has positive liminf as the optical circuit grows. The finite limsup remains open. The proof is analytic and self-contained. An independent input phase contribution suffices. Successive deletions of two phases expose a lower bound on derivatives; a third-derivative estimate and Fourier interpolation prevent loss to high frequencies. The two-path process localizes enough mass near the cut.

### Reproduction

No official checking program. Python 3.12.3 and NumPy 2.5.5 were used for these ancillary checks. Run with assertions on.

```sh
python3 -IB submission/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/optics.py
```

* [Exact](submission/check.py): 4,624 rational inverse contrasts including rank-one tests and near-unit coupling, sticky walk bounds and the three earlier response means, and a two-input Fourier benchmark. For the latter the log determinant differs by a constant from log |1 − h exp(iθ)|², giving variance 2 times the sum of h^(2j)/j². It is a check on the phase mechanism, not a statement about a full brickwall period.
* [Numerical](submission/optics.py): independent circuit formulas, adjoint negative controls, row reconstruction, triangle estimate and derivative comparison against spectral differentiation of the SVD formula. The seed is fixed; floating errors depend on libraries. These checks do not prove the theorem.

Build with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with proof, research, code, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External sources retain their terms.
