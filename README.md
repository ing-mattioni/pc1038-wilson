# Exponential sampling bounds for direct reweighting in cold Wilson lattice QCD

**Claudio Sergio Mattioni** · Independent researcher · Version 2.0 · 13 December 2026

[Read the paper](submission/PC1038-v2.0.pdf) · [LaTeX source](submission/PC1038-v2.0.tex) · [Physics Commons PC-1038](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1038)

**Partial result for expert review.** For one known three-flavour Wilson action, we consider fresh charge draws from adaptive mixtures of equilibrium laws with a fixed source gap. An extensive midpoint gap of the log partition function forces an exponential expected count for each of two output rules. Page M2 defines both, including the stopping convention and error thresholds. The zero-source pressure offset may be supplied. The rules cover density estimates bounded above by the largest charge density observed and pressure estimates given by the specified stopped log importance mean.

| Where | Separate hypotheses at fixed regulator | Main step |
|---|---|---|
| M1–M13 | Equal spacings, sufficiently weak fixed coupling, bare masses in the stated compact range | Uniform comparison of source increments, retaining a common scalar gauge trace |
| I1–I13 and II3–II8 | Arbitrary fixed positive coupling, sufficiently fine temporal spacing | Projected thermal variance and a block comparison uniform in spatial volume |
| II9–II12 | Equal spacings, small plaquette coefficient and very small hopping | Convergent expansion and a positive winding coefficient |

The fixed-error cold example on M12 has a **free** limiting pressure. We have no certified physical mass tuning, interacting continuum error control, lower bound for all nonlinear reconstructions, or general impossibility result. Analytic information from the public action can bypass the output rules. These results do not resolve PC-1038.

## Reproduce the diagnostics

Use Python 3.12 with the following commands at the repository root. The recorded interpreter was 3.12.16.

```sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r submission/requirements.txt
sh reproduce.sh > rerun.txt
diff -u check_output.txt rerun.txt
```

Allow for platform-dependent floating-point rounding. Run pdfLaTeX twice on the TeX file in submission/ to rebuild the paper. PDF metadata can change. The original bytes are covered by SHA256SUMS.

[Author diagnostics](check_output.txt) exercise individual ingredients. No official checking program or independent referee verdict is represented. See the [work log](log.md), [review priorities](review.md) and [AI research record](trace/README.md). OpenAI ChatGPT / Codex, GPT-6 family, contributed substantially to the derivations, review, searches, writing and code. Only selected research records were preserved.

## Sources and scope of comparison

The mathematical background and precedents are discussed on M13, I13 and II12. Classical importance-sampling lower bounds already exist. We ask whether one specified Wilson action creates the needed overlap gap in these regimes. No priority claim is made.

- [The sample size required in importance sampling](https://arxiv.org/abs/1511.01437)
- [QCD at non-zero density and canonical partition functions with Wilson fermions](https://arxiv.org/abs/1009.2197)
- [Massive Fermions in Lattice Gauge Theory](https://arxiv.org/abs/hep-lat/9604004)
- [A new proof of Harish-Chandra's integral formula](https://arxiv.org/abs/1712.03995)
- [The leading term of the Yang-Mills free energy](https://arxiv.org/abs/1602.01222)
- [Importance Sampling and Necessary Sample Size: an Information Theory Approach](https://arxiv.org/abs/1608.08814)
- [On Thermodynamic and Ultraviolet Stability of Bosonic Lattice QCD Models in Euclidean Spacetime Dimensions $d=2,3,4$](https://arxiv.org/abs/1910.03140)
- [Finite density lattice QCD without extrapolations](https://arxiv.org/abs/2512.09415)
- [Hamiltonian lattice quantum chromodynamics at finite density with Wilson fermions](https://arxiv.org/abs/hep-lat/0210031)
- [Non-Perturbative Improvement of the Anisotropic Wilson QCD Action](https://arxiv.org/abs/hep-lat/9809174)
- [On the dynamics of lattice systems with unbounded on-site terms in the Hamiltonian](https://arxiv.org/abs/1410.8174)
- [Lieb-Robinson bounds, the spectral flow, and stability of the spectral gap for lattice fermion systems](https://arxiv.org/abs/1705.08553)
- [Learning quantum Gibbs states locally and efficiently](https://arxiv.org/abs/2504.02706)
- [Sample-efficient learning of quantum many-body systems](https://arxiv.org/abs/2004.07266)
- [The QCD deconfinement transition for heavy quarks and all baryon chemical potentials](https://arxiv.org/abs/1111.4953)
- [Kotecký, Cluster expansions](https://www.cts.cuni.cz/~kotecky/publ/K-CE-EMP06.pdf)

## Reuse

Copyright 2026 Claudio Sergio Mattioni. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](LICENSE-CODE). The mathematical text of the LaTeX source is covered by the text licence.
