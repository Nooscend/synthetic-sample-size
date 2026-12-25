# The Synthetic Sample Size Illusion — reproducibility pack v2.0
Reproducibility code for an illustrative methodological example, 25 December 2026. All data are simulated. No client or participant data are included.
## Quick start

```sh
python -m pip install -r requirements.txt
python run.py
python supplement.py
python plot.py
```

Verified with Python 3.12.16. To run the R counterparts, use base R: `Rscript replicate.R` and `Rscript supplement.R`.

## Model
Twenty treated observations N(theta,1), 20 concurrent controls N(0,1), all independent. Theta=0 or +0.50. One-sided superiority z test at 2.5%, symmetric 95% normal CI, known variance. Positive values favor treatment. Same generated current observations paired across methods within each Monte Carlo replicate; 200,000 trials per method/scenario, not independent replication counts across table rows.
- Exact copies: each original control duplicated ten times, giving 220 control rows including originals. The mean is unchanged. Naive SE treats rows as independent; correct SE uses 20 controls.
- Resample M=100 or 1000 new control rows from the within-replicate empirical control distribution. The code represents multinomial counts K and weights (1+K_i)/(20+M), mathematically equivalent to adding the sampled rows. Correct conditional variance is 1/20+sum(w_i^2); known variance, no additional estimation uncertainty for these outcome-independent random weights. Naive SE uses 1/20+1/(20+M). Unconditional variance is 2/20+M(1-1/20)/(20+M)^2.
- 100 independent external controls N(b,1), mean simulated directly with variance 1/100. Naive pooling is unbiased only at b=0. Bias = -100b/120. Set b=-0.5,-0.25,0,+0.25,+0.5. A negative shift makes external controls look worse, favoring treatment.
## Checks
Run `python run.py` (NumPy, SciPy, pandas). `python plot.py` produces the editorial figure (Matplotlib). Each simulated rejection/coverage is checked against the Gaussian analytical probability, conditional on random multinomial weights for the resampling methods; empirical mean conditional variance also checked against closed form. See run.log. The base-R counterpart replicate.R implements the same model and independent R RNG and writes results_R.csv; The R runtime was unavailable in the environment used to generate the published Python results; however, the author separately ran the original `replicate.R` and reported that all its checks passed. The figures and numerical results in the article are from the executed Python calculations. The two languages need not agree digit-for-digit in Monte Carlo outcomes.
## Limits
The duplicate case is a deliberately naive teaching example, not a claim that sophisticated generative models literally duplicate rows. The empirical resampling case is a known generator, not a digital twin or a real registry. The main example assumes known variance, with an estimated-variance sensitivity analysis in Version 2 below. Neither example tests covariate adjustment, structural assumptions, pretrained models, longitudinal outcomes, surrogate validation, matching, or dynamic borrowing. Variance-equivalent sample size is not evidence of exchangeability; biased independent sources give deceptively narrow intervals. These simple scenarios are not a replication of either preprint's proofs or simulations.
## Sources
Petit, Porcher & Tran (2026), arXiv:2612.39640v1, sections 3–5: https://arxiv.org/html/2612.39640v1
Wang (2026), arXiv:2612.34711v1, sections 3–6: https://arxiv.org/html/2612.34711v1
Both preprints, not peer reviewed at the time of preparation.

## Version 2 (25 December 2026)
V1 Python output is unchanged. Run `python supplement.py` before `python plot.py` for the new 200-resample and estimated-SD scenarios; seed 2026122502, 200,000 paired trials per scenario. `supplement_results.csv` records the added results. The known-SD case uses exact conditional probabilities as checks. The estimated-SD sensitivity deliberately applies the ordinary equal-variance pooled t test to augmented rows as if independent; the nominal degrees of freedom are nT+nC_rows−2. This is intentionally misspecified, not a recommendation. For 200 copies and 1000 resampled rows, false positives were 8.3945% and 9.4585% with MCSE 0.0620 and 0.0654 percentage points; the concurrent-only t-test was 2.503%. These differ slightly from independent Monte Carlo estimates of 8.5% and 9.6%. The original `replicate.R` was separately run by the author, who reported that its checks passed (see Checks). The new `supplement.R` has not yet been run or independently verified. The published V2 results were generated and checked in Python. Run `Rscript replicate.R` and `Rscript supplement.R` to obtain separate R Monte Carlo outputs; compare against MCSE, not exact random draws.
The plot now places coverage labels inside the bars. Wang section 6/table 1: month 32 clinical-only, month 29 without a specified effect-discrepancy bound (paired outcomes), month 23 with B=0.10 delta and 100 mature paired blocks plus 260 early-only blocks. This is a planned synthetic example, not an early-only test at month 23 or an observed reduction.
