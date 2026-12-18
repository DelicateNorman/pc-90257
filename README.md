# PC-90257 · A branch test for quaternionic locks

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2514) · [Proof PDF](proof.pdf) · [Proof and references](submission/proof.md) · [Research log](log.md) · [Redacted technical excerpts](trace/actions.jsonl)

**Partial result.** At a collinear non-real equilibrium strictly attracting in its invariant complex plane modulo translation, full attraction modulo quaternionic symmetries holds exactly when all real parts of the site cosine sums (self included) are positive. A polynomial built from the transverse energy detects sign changes. Positive signs give a closed convex polygon and a deformation that proves the converse.

We exclude all four-site examples with frequencies paired into opposites and all five-site examples whose imaginary positions span three dimensions. The remaining four-site test is algebraic (§6). The general minimum is still between four and seven. The seven-site certificate here uses seven distinct frequencies. Our [proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/19becc013aa67d973a20ff710e4da7d4505dde44/locks) had already established the seven-site upper bound.

## Reproduction

Run with assertions enabled, Python 3.12.3, SymPy 1.14.0, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1, from this directory:

```sh
python3 -IB submission/exact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/witness.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/field.py
```

[Output](check_output.txt). The first script checks an exact symbolic obstruction, rational kernels and sign cases. The second certifies a real solution of the scalar equation by interval bisection and checks positive definiteness by outward-rounded leading minors. The floating solve there only suggests an integer matrix. The third is a separate diagnostic on the original field, with tilted imaginary axis and full spectra; finite differences are not the certificate. The global statements are proved analytically.

To typeset with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, coding, verification and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
