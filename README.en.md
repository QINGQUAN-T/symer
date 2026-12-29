# symer — Symbolic Kernel for Asymmetric Two-Step Pairing (A2SP) Processes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23282847.svg)](https://doi.org/10.5281/zenodo.23282847)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

[中文说明](README.md)

**symer** is a configurable symbolic-dynamics kernel implementing the
**asymmetric two-step pairing (A2SP)** mechanism named in the companion paper:
one engine covers both step-growth polymerization (AA+BB polycondensation,
Flory/Carothers family) and two-stage rumor spreading (modified
Maki–Thompson / Daley–Kendall cascade).

Every channel rate of an A2SP system — every elementary event is a pairwise
contact, the two steps draw on distinct partner pools and may carry unequal
reactivity — carries a common **partner-pool factor**: the consumable
A-monomer pool [A] for polymerization, the catalytic spreader pool S for
rumors. The common factor cancels **exactly** in the trajectory equations dY/dX,
leaving closed-form, parameter-free laws:

| family | common factor | trajectory equation | resonance |
|---|---|---|---|
| polymerization | [A] (consumed) | db1/db0 = −1 + (α/2)·b1/b0 | α = 2 (log tail) |
| rumor, merged ledger | S (catalytic) | dS/di = −1 + μ·S/i | μ = 1 (algebraic tail) |
| rumor, history-resolved ledger | S (catalytic) | ds1/di = −1 + γ·s1/i, γ = α+μ | γ = 1 (log branch) |

**Final-size law** (terminal stifler-pool composition; exact theorem): the
history-resolved split (x₁, x₂) = (μ, α)/(α+μ), independent of seed size —
invertible linearly as α̂ = μ·x̂₂/x̂₁. Verified SSA (N = 6×10⁴, 6 seeds/cell):
max deviation 0.95% (x₁ caliber; ≤0.32% for the x₂-share caliber, at the
Monte-Carlo floor); the seed-size scan εN = 60 → 6000 reduces the maximum
deviation per seed count from 0.95% to 0.28% (single-point fluctuations do
not resolve a monotone trend, matching the paper's Fig. 4 note). On real Twitter cascades (Higgs-Twitter, SNAP;
354,930 retweet events): identity-check intercept 1.08 (theory +1), pooled
α̂ = 2.21% (joint cascade-level cluster-bootstrap 95% CI [1.63%, 2.95%];
the per-cascade distribution is zero-inflated — median 0, upper quartile
2.2% at θ = 6 h — and the simulated archives of SI Sec. S4 show a systematic
downward intercept bias, 3.2×/2.3× below the real-data intercepts
0.41/1.08 at θ = 2/6 h).

**Companion paper** (preprint): *Terminal-state theorems for a two-stage
Maki–Thompson variant: final size, stifler composition, and
non-identifiability from pooled statistics* —
[arXiv:2610.41206](https://doi.org/10.48550/arXiv.2610.41206)
(doi:10.48550/arXiv.2610.41206). Code archived on Zenodo, DOI badge above.

## Install & run

```bash
pip install -r requirements.txt
python run_tests.py                                # 49 regression tests
python examples/demo_deviations.py                 # model-locking demo
RUMOR_STAGE=sym python tests/test_rumor_gate1.py   # symbolic block only
```

## Invert real cascades

```bash
python3 cli/x1_invert.py --activity higgs-activity_time.txt.gz --rtype RT \
    --out demo --theta-hours 6 2 24
```

Outputs per-cascade ledgers (x̂₁, x̂₂), the fit-free identity check
(regression intercept, theory +1), μ̂, α̂ = μ̂·x̂₂/x̂₁ with hierarchical
bootstrap bands. Data: [SNAP Higgs-Twitter](https://snap.stanford.edu/data/higgs-twitter.html).

## Layout

```
symer/symer/  spec.py (channels/conservation) · engine.py (trajectory +
            common-factor cancellation + closed forms) · configs/polymer.py,
            rumor.py
tests/      16 polymer anchors (Carothers, Flory Đ=2, trajectory identities)
            + 33 rumor tests (closed forms, α-blindness, final-size law,
            ODE/SSA cross-validation, ledger conservation)
cli/        x1_invert.py — final-size inversion on cascade archives
examples/   demo_deviations.py
scripts/    v0.1.1: review-revision reproduction scripts (simulation
            validation, negative controls, network CI, g† phase analysis,
            now main Figs. 3-5, 7 + SI Figs. S1-S4); v0.1.3: seed-robustness sweep w7_seed_variation.py,
            f=3 ledger conjecture w8_f3_conjecture.py
            + shared engine w3_lib.py / inversion w5_invert.py;
            v0.1.5: R1d-final figure renderers + render_fig6_phase.py
results/    reference JSON outputs (source of every number in the paper);
            final figures in figs_main/ (main-text Figs. 3-7) and figs_si/
            (SI Figs. S1-S4); filenames follow the current manuscript numbering
```

Run (see `data_README.md` for the SNAP Higgs-Twitter download step):
`python3 scripts/w7_gstar.py` (no data needed) · `scripts/w7_sim_archives.py` ·
`scripts/w7_network_ci.py`.

## Citation

**Tang, Q. (2026). *symer*: symbolic kernel v0 (this release v0.1.6) for asymmetric two-step pairing
(A2SP) processes (aggregation / rumor families). Zenodo.**
Base archive (v0.1.0): [10.5281/zenodo.23282848](https://doi.org/10.5281/zenodo.23282848);
v0.1.3 archive: [10.5281/zenodo.23477878](https://doi.org/10.5281/zenodo.23477878);
latest-version DOI: see the Release page; concept DOI (all versions):
[10.5281/zenodo.23282847](https://doi.org/10.5281/zenodo.23282847).
Companion paper (preferred citation): *Terminal-state theorems for a two-stage
Maki–Thompson variant: final size, stifler composition, and
non-identifiability from pooled statistics* (preprint,
[doi:10.48550/arXiv.2610.41206](https://doi.org/10.48550/arXiv.2610.41206)).
The kinetic core (common-factor cancellation over distinct partner pools) follows the step-polymerization lineage of Flory, Carothers, and Kihara, Komatsu, Takata and Endo (*Macromolecules* 1999, 32, 4776–4783, doi 10.1021/ma981835l); the companion A2SP toolkit is separately archived on Zenodo (doi 10.5281/zenodo.25679443). Machine-readable metadata: `CITATION.cff`. License: MIT.
