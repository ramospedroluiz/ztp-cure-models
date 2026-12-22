# Zero-truncated Poisson cure models with Gompertz and inverse Gaussian baselines

## Tables and figures

Download the ZIP, extract it and set the R working directory to the folder containing these files.

```r
source("Reproduce.R")
```

This reads `Results.rds` and writes the tables and figures to `Results/`. To find a particular table or figure, search for its number in `Reproduce.R`. For example, the section **Table 6** compares the three confidence intervals for the cure fraction.

The saved results include simulated estimates and summaries of the application. The Kaplan-Meier and Cox-Snell curves in Figures 4, 5, B1 and B2 are stored on fixed grids to avoid sharing individual follow-up times. Running the application with the registry data uses the original times.

## Run the study again

We used R 4.6.0. Install missing packages once.

```r
install.packages(c("survival", "numDeriv", "statmod", "smcure"))
```

**Simulation.** The following commands generate all 44 scenarios, fit the models, run the bootstrap and update the tables and figures.

```r
source("Simulation.R")
source("Reproduce.R")
```

The full study can take several days. Set `workers` at the top of `Simulation.R`. Running the script again resumes from the files in `Results/work/`. Start in a fresh folder if you change the design. The random streams start from seed 20260922. The bootstrap uses 200 samples per scenario in S06, S14, S41 and S43. The first ten in each scenario are used to compare 199 and 399 draws.

**Application.** Individual records are available through the [FOSP Hospital Cancer Registry](https://fosp.saude.sp.gov.br/fosp/diretoria-adjunta-de-informacao-e-epidemiologia/rhc-registro-hospitalar-de-cancer/banco-de-dados-do-rhc/) under its access conditions. Use an authorized R data frame saved as an RDS file.

```r
data_file <- file.choose()
source("Application.R")
source("Reproduce.R")
```

The required columns are `INSTITU`, `TOPOGRUP`, `MORFO`, `ANODIAG`, `DTDIAG`, `DTULTINFO`, `ULTINFO`, `M`, `IDADE` and `SEXO`. Use dates in days. The analysis selects esophageal cancer (C15), with 6,625 diagnoses in 2000–2009 and 3,720 in 2010–2013. Cancer death is coded as 3. Follow-up is expressed in years.

Both scripts load the model functions from `Models.R`. When present, `Results/Simulation.rds` and `Results/Application.rds` take precedence over the corresponding part of the supplied results. Keep the local application output private.
