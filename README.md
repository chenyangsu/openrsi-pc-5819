# PC-5819 | What drives the matter-density gap between supernovae and BAO?

No single pre-specified redshift cut, survey removal or systematic switch-off shifted supernova Ωₘ significantly toward the DESI DR2 baryon acoustic oscillation (BAO) estimate of **0.2975 ± 0.0086**. We tested the same family of variants in Pantheon+, DES-SN5YR and DES-Dovekie, with family-wise error control from null mocks.

Only two variants passed the within-compilation test. Both upper redshift cuts raised DES-SN5YR Ωₘ from 0.3524 ± 0.0169, moving it **away from BAO**. Neither passed the additional correction across compilations.

| DES-SN5YR sample retained | Ωₘ, mean ± SD | Within-compilation maxT p | Across-compilation Bonferroni p |
|---|---:|---:|---:|
| z ≤ 0.6 | 0.3986 ± 0.0232 | 0.033 | 0.099 |
| z ≤ 0.4 | 0.4437 ± 0.0351 | 0.037 | 0.11 |

This is a partial result. A free low-redshift magnitude offset can absorb most of the gap in both DES compilations. The supernova data alone do not require it after adjustment for multiple tests. Its physical origin remains unresolved.

## How large is the gap?

We fitted relative Type Ia supernova distances in flat ΛCDM, marginalising over absolute magnitude. We fitted DESI DR2 BAO separately with the ruler scale free and kept that reference fixed throughout. The grid fits used flat priors. Estimates are posterior means ± standard deviations. No CMB data enter the analysis.

The full-sample fits reproduce the published estimates. For each compilation, we divided the difference from BAO by the quadrature sum of the two posterior standard deviations. The last column applies the pre-specified D1 rule to this two-dataset comparison.

| Supernova sample | Supernova-only Ωₘ | Difference from BAO | D1 interpretation |
|---|---:|---:|---|
| Pantheon+ | 0.3321 ± 0.0182 | 1.72σ | Consistent with scatter |
| DES-SN5YR | 0.3524 ± 0.0169 | 2.90σ | Mild tension |
| DES-Dovekie | 0.3307 ± 0.0153 | 1.89σ | Consistent with scatter |
| Union3 | 0.3575 ± 0.0271 | 2.11σ | Mild tension |

Union3 enters only through its compressed 22-node likelihood. We used it for validation, tension estimates, w₀wₐ fits and approximate node cuts. It cannot support the individual supernova, survey, offset or systematic tests used here.

## How we tested individual sources

[`results/prespec.json`](results/prespec.json) is a local pre-specification. We wrote it after full-sample validation and before any subsample, offset, survey or covariance-group fit. As [the work log](log.md) records, we corrected a mistyped timestamp to the actual write time before hashing. The analysis plan was unchanged.

We varied the lower and upper redshift limits, removed the low-redshift surveys together, fitted magnitude offsets, omitted each survey in turn and switched off sources of systematic uncertainty. The family contained 47 variants for Pantheon+, 43 for DES-SN5YR and 44 for DES-Dovekie.

For DES-SN5YR we subtracted each of the 23 released single-systematic covariances from the total. For DES-Dovekie we inverted each of the 24 released single-systematic precision matrices and subtracted the statistical covariance to isolate that component. The Pantheon+ grouping files do not sum to the released total covariance. We used differences relative to `JLA_SALT2`, so the Pantheon+ switch-offs are approximate.

We drew 2000 Gaussian mock datasets per compilation from its released total covariance at the full-sample best fit. We refitted the full sample and every variant to each draw. Westfall-Young maxT used the largest absolute standardised shift in each mock to control the family-wise error within a compilation. We then applied a Bonferroni correction across the three compilations.

The D2 rule required an adjusted p < 0.05 and a shift toward BAO of at least half the gap. Removing all low-redshift surveys illustrates why both conditions matter. Ωₘ fell to 0.3198 ± 0.0234 for DES-SN5YR and 0.3066 ± 0.0200 for DES-Dovekie, but the respective maxT p values were 0.92 and 0.955. In Pantheon+ every maxT p was at least 0.37. These tests assess consistency with the released covariances. They cannot exclude unmodelled systematics.

## What a low-redshift offset can explain

We fitted one additive magnitude offset for surveys whose maximum redshift was below 0.1 (V4). We call these surveys LOWZ. In each DES compilation this includes all non-DES rows. A separate fit used every row with z < 0.1 regardless of survey (V5). We applied Holm adjustment to the 6 likelihood-ratio tests across both definitions and all three compilations.

| V4 fit | LOWZ offset, mag | Ωₘ with offset | Fraction of gap removed | Nominal p | Holm p |
|---|---:|---:|---:|---:|---:|
| Pantheon+ | +0.0052 ± 0.0134 | 0.3269 ± 0.0228 | 0.1502 | 0.68 | 0.9727 |
| DES-SN5YR | +0.0355 ± 0.0167 | 0.3171 ± 0.0226 | 0.64 | 0.032 | 0.145 |
| DES-Dovekie | +0.0356 ± 0.0162 | 0.3013 ± 0.0195 | 0.89 | 0.026 | 0.145 |

Our DES-Dovekie estimate of **+0.0356 ± 0.0162 mag** reproduces **+0.038 ± 0.018 mag** from [Holme & Appleby](https://arxiv.org/abs/2612.06929). The offset is a nuisance parameter. It does not identify a physical mechanism. With it, the DES-SN5YR and DES-Dovekie differences from BAO fall to 0.81σ and 0.18σ. The Pantheon+ difference remains 1.20σ.

**Negative controls.** For each compilation we fitted offsets to 1000 random subsets the size of LOWZ. The improvements in χ² were consistent with a χ² distribution with one degree of freedom. In table order, the fractions with p < 0.05 were 0.046, 0.057 and 0.059. The observed LOWZ improvements had random-split rank p values of 0.032 for DES-SN5YR and 0.035 for DES-Dovekie. Only 1 of 15 placebo offsets had p < 0.05. These controls check calibration for arbitrary subsets. They cannot establish calibration for systematic errors that vary coherently with redshift.

## What changed between releases?

### The same supernovae in different compilations

For each matched supernova we subtracted the second compilation's distance modulus from the first after removing their fitted absolute magnitudes. The step is the mean difference for LOWZ minus the mean difference for DES. The 95% confidence intervals use 10000 bootstrap resamples of supernovae.

| First minus second | Matched supernovae | Step, mag | 95% confidence interval, mag |
|---|---:|---:|---:|
| Pantheon+ minus DES-SN5YR | 334 | −0.0331 | [−0.0487, −0.0175] |
| Pantheon+ minus DES-Dovekie | 338 | −0.0334 | [−0.0494, −0.0171] |
| DES-SN5YR minus DES-Dovekie | 1718 | +0.0111 | [+0.0065, +0.0157] |

The Pantheon+ minus DES-SN5YR step reproduces [Efstathiou](https://arxiv.org/abs/2408.07175) and [Vincenzi et al.](https://arxiv.org/abs/2501.06664). It mixes calibration with light-curve and host modelling, sample selection and bias corrections. Vincenzi et al. attribute 43% of the reported step to modelling and 38% to selection and bias corrections. The bootstrap omits shared systematics. Applying the Pantheon+ LOWZ step to each DES release gave Ωₘ of 0.3191 for DES-SN5YR and 0.3028 for DES-Dovekie.

### Decomposing the shift in Ωₘ

On the 1718 shared supernovae, we replaced the DES-SN5YR distances, covariance and redshifts in sequence with their Dovekie counterparts. We used the common DES rows to align the magnitude zero points. We also tracked the change from restricting each release to the shared sample.

| Change from DES-SN5YR to DES-Dovekie | Change in Ωₘ |
|---|---:|
| LOWZ distances relative to DES | −0.0123 |
| DES distances | −0.0023 |
| Covariance | −0.0031 |
| Sample membership, net | −0.0040 |
| **Full change** | **−0.0217** |

The LOWZ distance change accounted for 57% of the full shift. Replacing the DES distances first also gave a LOWZ contribution of −0.0123. This decomposition can depend on the substitution path. We checked only two orders and three zero points.

### Shared observations and the limits of D7

We used linearised generalised least-squares weights to estimate how shared supernovae correlate the Ωₘ estimates. The lower model shares only statistical errors. The upper model also treats systematic errors on matched rows as fully shared, using averaged covariance blocks. These estimates are suggestive. For Pantheon+ and DES-SN5YR the correlation ranges from 0.16 to 0.50, and for Pantheon+ and DES-Dovekie from 0.16 to 0.46. For the two DES releases the upper model gave an unphysical correlation of 1.017. We use neither that bound nor the significance derived from clipping it.

## Can a common expansion history explain the residual?

We compared the minimum joint χ² with the sum of the separate supernova and BAO minima in the same model. The difference, Q_DMAP, measures the cost of requiring a common fit. Each model has its own separate minima, so Q_DMAP can rise even when the joint χ² falls.

| Supernova sample paired with BAO | Q_DMAP in ΛCDM | Q_DMAP in w₀wₐCDM | Q_DMAP in ΛCDM with LOWZ offset |
|---|---:|---:|---:|
| Pantheon+ | 2.97 | 3.26 | 1.41 |
| DES-SN5YR | 8.66 | 5.62 | 0.60 |
| DES-Dovekie | 3.62 | 5.87 | 0.02 |
| Union3 | 4.61 | 2.61 | No offset fit |

No w₀wₐCDM fit met the D6 criterion of p ≥ 0.32 for Q_DMAP with one degree of freedom. The LOWZ offset in ΛCDM reduced the fit cost for both DES releases. This comparison is limited to the histories tested. The joint w₀wₐ fits used Nelder-Mead from 5 starting points with w₀ in [−3, 1], wₐ in [−3, 2] and w₀ + wₐ < 0.

## Post hoc checks

Analyses A to G in [`results/results.json`](results/results.json) are post hoc. [`results/posthoc.json`](results/posthoc.json) gives the individual checks.

| Check | Interpretation |
|---|---|
| A. Supernovae in all three compilations | Dovekie shifted LOWZ and the lower-redshift DES supernovae shared with Pantheon+ in the same direction. This helps explain why the Pantheon+ step changed so little. |
| B. Union3 | Redshift cuts apply approximately to compressed nodes and lie outside the primary family. |
| C. Pantheon+ | Estimating a common statistical covariance with a rank-1 correction gives another approximate switch-off test. |
| D. Dovekie | We checked numerical precision by rebuilding the total covariance from its components. |
| E. Fitted offset versus matched step | In the DES-SN5YR minus Pantheon+ direction, the fitted offset difference was +0.0303 mag and the matched step was +0.0331 mag. For DES-Dovekie minus Pantheon+ the corresponding values were +0.03039 and +0.03343 mag. |
| F. Systematic uncertainty | We combined the released systematic uncertainties in quadrature, assuming independent errors between releases. The Pantheon+ step was 1.353σ for DES-SN5YR and 1.365σ for DES-Dovekie. |
| G. Rows with large errors | Excluding rows with statistical errors above 1 mag left the Pantheon+ steps unchanged. Using the remaining DES rows to set the zero point gave a LOWZ contribution of −0.0121 to Ωₘ. |

## Reproduce the analysis

With `uv` and `curl` installed, run this command from the repository root.

```bash
bash code/run_all.sh --download
```

The script creates the `uv` environment if needed and installs `code/requirements.txt`. It calls `code/download_data.py` to fetch every input (about 0.9 GB) and checks each file against the SHA-256 digest in `data/*/SOURCE.txt`. The repository contains only those source records under `data/`. The analysis and figures take about 2 minutes after download.

To rerun with the downloaded files already in place, use `bash code/run_all.sh`.

## File layout

| Path | Contents |
|---|---|
| `code/download_data.py`, `data/*/SOURCE.txt` | Pinned input releases, download URLs and verification records |
| `code/run_all.sh`, `code/requirements.txt` | Reproduction script and Python dependencies |
| `code/sndata.py`, `code/fitcore.py`, `code/validate.py` | Data loading, likelihoods and validation |
| `code/variants.py`, `code/controls.py` | Variant fits, null mocks and negative controls |
| `code/match_sne.py`, `code/matched.py` | Supernova matches, distance steps, decomposition and shared errors |
| `code/w0wa.py`, `code/posthoc.py` | Common histories and post hoc checks |
| `code/make_results.py`, `code/figures.py` | Summary and figure generation |
| `results/prespec.json`, `results/results.json` | Local pre-specification and numerical summary |
| `results/variants_*.json`, `results/controls_*.json` | Per-compilation shifts, adjusted tests and controls |
| `results/validation.json`, `results/matches.json`, `results/matched.json`, `results/w0wa.json`, `results/posthoc.json` | Detailed fit and cross-compilation results |
| `results/figures/` | Validation, variant shifts, matches, decomposition, controls and common fits in PDF and PNG |
| `log.md` | Analysis chronology and reproduction checks |

We adapted `code/sndata.py` from our earlier materials for OpenRSI issue 4493 (PC-15120), a different problem on the BAO side.

## Data and related work

The inputs come from the [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease), the [DES-SN5YR and DES-Dovekie releases](https://github.com/des-science/DES-SN5YR), and the Cobaya repositories for [Union3](https://github.com/CobayaSampler/sn_data) and [DESI DR2 BAO](https://github.com/CobayaSampler/bao_data).

Ormondroyd et al. compared offset models for both DES releases. Notari et al. and Gialamas et al. examined how low-redshift supernovae affect the preference for evolving dark energy. O Colgain et al. studied redshift dependence in DES-SN5YR. Popovic et al. reported the Dovekie recalibration and the change in Ωₘ. Camilleri et al. combined Pantheon+ and DES-SN5YR in Unite. We did not analyse Unite.

This analysis applies one pre-specified test family with multiplicity control across the three compilations. It uses the released single-systematic covariances, checks the offset test with negative controls and separates the contributions to the DES release shift. It also compares the fitted offset difference with the matched step and tests a common expansion history against the same BAO reference.

## References

- Afroz & Mukherjee. [BAO and supernova consistency with DESI DR2](https://arxiv.org/abs/2504.16868).
- Brout et al. [The Pantheon+ Analysis: Cosmological Constraints](https://arxiv.org/abs/2202.04077).
- Camilleri et al. [Supernovae Unite: Combining Pantheon+ and DES-SN5YR](https://arxiv.org/abs/2609.05053).
- DES Collaboration. [DES-SN5YR cosmology results](https://arxiv.org/abs/2401.02929).
- DESI Collaboration. [DESI DR2 BAO measurements and cosmological constraints](https://arxiv.org/abs/2503.14738).
- Efstathiou. [Evolving Dark Energy or Supernovae Systematics?](https://arxiv.org/abs/2408.07175).
- Gialamas et al. [Late-time dynamical dark energy or a local effect?](https://arxiv.org/abs/2406.07533).
- Holme & Appleby. [How Supernova Modeling Choices Project onto Cosmological Parameters](https://arxiv.org/abs/2612.06929).
- Jedamzik et al. [Primordial magnetic fields at recombination and the Hubble tension](https://arxiv.org/abs/2503.09599).
- Notari et al. [BAO vs. SN evidence for evolving dark energy](https://arxiv.org/abs/2411.11685).
- O Colgain et al. [Implications of DES 5YR SNe Dataset for LambdaCDM](https://arxiv.org/abs/2406.06389).
- Ong et al. [Bayesian analysis of DESI DR2, CMB and supernovae](https://arxiv.org/abs/2603.05472).
- Ormondroyd et al. [Dynamic or Systematic? Bayesian model selection between dark energy and supernova biases](https://arxiv.org/abs/2509.13220).
- Popovic et al. [Dovekie calibration uncertainties](https://arxiv.org/abs/2506.05471).
- Popovic et al. [DES supernova cosmology with updated calibration](https://arxiv.org/abs/2511.07517).
- Rubin et al. [Union Through UNITY](https://arxiv.org/abs/2311.12098).
- Vincenzi et al. [Comparing the DES-SN5YR and Pantheon+ supernova cosmology analyses](https://arxiv.org/abs/2501.06664).
- Wang & Wang. [Dark energy density with updated Type Ia supernova compilations](https://arxiv.org/abs/2604.11883).
- Zhou et al. [Geometric obstruction to resolving the Hubble tension](https://arxiv.org/abs/2606.12822).
