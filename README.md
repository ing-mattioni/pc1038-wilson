# An isotropic Wilson source gap at arbitrary finite positive coupling

Claudio Sergio Mattioni · Independent researcher · Revised Version 3.0 · 13 December 2026

[Manuscript](submission/PC1038-v3.0-revised.pdf) · [LaTeX source](submission/PC1038-v3.0-revised.tex) · [Recorded output](check_output.txt) · [Log](log.md)

## Partial contribution to [PC-1038](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1038)

The candidate theorem is a strictly positive lower limit of the log-partition midpoint gap per spatial site for the three-flavour isotropic Wilson action at each fixed positive lattice spacing, finite time extent of at least two, finite positive gauge coupling, bare masses with am_f > −1 and fixed sources 0 ≤ r < μ.

Sections 2–4 identify the projected transfer. Sections 5–8 treat relative factors, generator recovery and local normality. Sections 9–11 rule out a common equilibrium state through incompatible charged cyclic identities. Sections 12–13 give the consequences for fresh adaptive equilibrium charge draws from the same action, confined to |u| ≤ r. At sufficiently small fixed errors and success probability at least 2/3, the proposed exponential expected count applies separately to density capped by the sample maximum and pressure via the prescribed stopped log importance mean. The two output rules are inherited from [Version 2.0](https://github.com/ing-mattioni/pc1038-wilson/tree/882beb96e1361e9c00a19b9fa3c797d2f657ad6c).

The bound supplies no numerical rate uniform in the regulators, physical cold continuum equation of state, or obstruction to all nonlinear solvers. Independent mathematical assessment is pending.

**AI trajectory disclosure.** The [redacted record](trace/README.md) contains selected shell calls and outputs from the first draft, audit and revision. The complete native session export is unavailable. OpenRSI has not confirmed whether this partial evidence satisfies its Grand Challenge requirement.

## Reproduction on Linux

Run in this directory with CPython 3.12.16 or a compatible 3.12 environment. The environment used for the recorded output appears at the start of check_output.txt.

```sh
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r submission/requirements.txt
sh reproduce.sh > rerun.txt
diff -u check_output.txt rerun.txt
```

All eleven programs are internal diagnostics. Small differences in floating-point residuals are possible across platforms. There is no official checking program for this problem. Section 14 maps every program to the claim it tests. To rebuild the manuscript in a separate directory, run pdfLaTeX twice on its source using a standard TeX Live installation. The same procedure applies to the review. The checksum list identifies the supplied versions. A new PDF build may have different metadata.

## Sources and disclosure

Section 15 lists the eight sources with links. They include [Griffiths and Ruelle](https://www.ihes.fr/~ruelle/PUBLICATIONS/%5B32%5D.pdf), [Araki and Moriya](https://arxiv.org/abs/math-ph/0211016), [Benzi and Boito](https://arxiv.org/abs/1307.7119), [Sutter, Berta and Tomamichel](https://arxiv.org/abs/1604.03023), [Alexandru and Wenger](https://arxiv.org/abs/1009.2197), [Chatterjee and Diaconis](https://arxiv.org/abs/1511.01437), the pinned Version 2.0 above and [Lüscher](https://bib-pubdb1.desy.de/record/396349).

OpenAI ChatGPT / Codex contributed to research, drafting, diagnostics and the final self-review. The [research record](trace/README.md) contains selected shell calls and outputs. A complete native trajectory is unavailable. For process context see the [instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt), [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml) and [Version 2.0 thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/740).

## Reuse

Copyright 2026 Claudio Sergio Mattioni. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](LICENSE-CODE). The mathematical text of the LaTeX source is covered by the text licence.
