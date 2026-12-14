# Bayesian-ARFIMA-with-Missingness
Code for the paper **"Bayesian methods for estimating long-memory in ARFIMA models with missing data"**.

Each program simulates ARFIMA($p,d,q$) series, $p,q \in \{0,1\}$, removes values completely at random, and fits the model to the observed values:

- `mcmc_exact.R`: MCMC with the exact Gaussian likelihood of the observed values.
- `mcmc_ma_trunc.R`: MCMC with the approximate likelihood of Palma & Chan (1997), from a Kalman filter truncated at $m$ MA terms.
- `abc_ls.R`: ABC-PMC with local Whittle estimates of $d$ and lag 1–3 autocorrelations as summary statistics.

The model is $(1-\phi B)(1-B)^d y_t = (1+\theta B)\varepsilon_t$, $\varepsilon_t \sim N(0,\sigma^2)$, as in `stats::arima`. Required R packages: `adaptMCMC`, `coda`, `nsarfima` and `Rcpp`.

## Usage
```
Rscript mcmc_exact.R    [rep start id] [rep end id] [true d] [n] [missing proportion] [true phi] [true theta]
Rscript mcmc_ma_trunc.R [rep start id] [rep end id] [true d] [n] [missing proportion] [m] [true phi] [true theta]
Rscript abc_ls.R        [rep start id] [rep end id] [true d] [n] [missing proportion] [true phi] [true theta]
```

*rep start id* and *rep end id* give the range of simulated series, *n* is the series length and *missing proportion* is the fraction of values removed (e.g. 0.3). *true phi* and *true theta* are optional: leaving one out, or passing `NA`, drops that term from the model.

**Example**
```
Rscript mcmc_exact.R 1 5 0.2 500 0.3 0.5 0.2
```
fits ARFIMA(1,d,1) to 5 series (IDs 1 to 5) simulated with $d=0.2$, $\phi=0.5$, $\theta=0.2$, $n=500$ and 30% missing. `Rscript abc_ls.R 1 5 0.2 500 0.3 NA 0.2` fits ARFIMA(0,d,1).

The repetition ID is the random seed, so all three programs fit the same series for the same ID and settings.

## Settings
The output location is set with `ROOT_DIR` at the top of each file, along with the prior bounds and other settings. Priors are $d \sim U(0, 0.5)$, $\phi, \theta \sim U(-1, 1)$ and, for MCMC, $\sigma^2 \sim IG(1,1)$ or $U(0,10)$ (`SIGMA2_PRIOR`).

- **MCMC:** burn-in and sample sizes are the `n_burnin` (1000) and `n_sample` (20000) arguments of `run_mcmc_one_rep`.
- **ABC:** `PERIODOGRAM` chooses the periodogram for local Whittle: `"LS"` (Lomb-Scargle) or `"LI"` (classical periodogram after linear interpolation). Particle number, rounds and tolerance quantile are the `N` (500), `max_rounds` (15) and `alpha` (0.5) arguments of `run_abc_one_rep`. ABC does not estimate $\sigma^2$; the `sigma2` column of the particles holds prior draws.

## Output
One `.rds` file per repetition in `ROOT_DIR`, named from the settings, e.g. `mcmc_rep0001_d0.20_phi0.50_theta0.20_pctmis0.30_s2ig_exact.rds` or `abc_rep0001_d0.20_pctmis0.30_LILW2ACF3.rds`. Each holds the posterior draws (`theta_samples` for MCMC, weighted `particles` for ABC), run diagnostics, and a `meta` list with the true values and settings.

Repetitions with an existing output file are skipped, so an interrupted job can be rerun with the same command. Each file can also be `source()`'d without starting a run.

## References
Beaumont, M. A., Cornuet, J.-M., Marin, J.-M. and Robert, C. P. (2009). Adaptive approximate Bayesian computation. *Biometrika*, 96(4), 983–990.

Palma, W. and Chan, N. H. (1997). Estimation and forecasting of long-memory processes with missing values. *Journal of Forecasting*, 16(6), 395–410.

Robinson, P. M. (1995). Gaussian semiparametric estimation of long range dependence. *The Annals of Statistics*, 23(5), 1630–1661.

Vihola, M. (2012). Robust adaptive Metropolis algorithm with coerced acceptance rate. *Statistics and Computing*, 22(5), 997–1008.
