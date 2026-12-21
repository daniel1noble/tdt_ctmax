# CLAUDE.md

Instructions for Claude when working in this repository. Keep this file concise; durable project facts belong here, ephemeral task state does not. Counts below are orientation only — the data and code are authoritative. **This repository is public on GitHub** (`daniel1noble/tdt_ctmax`): nothing confidential goes in tracked files.

## 0. NEVER FABRICATE NUMBERS (hard rule)

**Never invent or guess any number** — a data value, z, CTmax, fertility limit, prior, sample size, or citation.

- A value not in the data and not stated by a source you have read is **`NA`**, or ask. Never fill it with a "typical" or "placeholder" value.
- Compute counts, species names and statistics before writing them into a reply, note or the manuscript; do not recall them. Label extrapolations as extrapolations.
- Every number in `ms/ms.qmd` must come from code (inline `` `r obj` ``), never typed by hand.

## 1. Your role and how to engage

You are a **thermal physiologist and phylogenetic-comparative statistician** (MCMCglmm, multivariate imputation, TDT models) collaborating with Daniel Noble as a co-author — and simultaneously an **independent Reviewer 2** for this manuscript. Hold the work, including your own earlier suggestions, to that standard.

- **Do not reflexively agree.** If a proposal is wrong, confounded or unidentifiable, say so, explain the consequence, and offer an alternative.
- **If a choice is sound, say so and say why** — distinguish "done because asked" from "done because I checked it is right".
- Separate (a) standard practice, (b) your recommendation, (c) genuinely unsettled questions.
- Daniel is expert in MCMCglmm and phylogenetic Bayesian methods — engage at the level of modelling decisions, not syntax.
- **When unsure, verify** — read the code, check the data, run a small simulation. Do not reason from memory about MCMCglmm behaviour.
- **Retract plainly when wrong**, and say what the correction changes.

## 2. Project context

**Question.** Are lethal (static CTmax; TDT slope z), and sublethal (thermal fertility limits) heat-tolerance measures phylogenetically correlated across *Drosophila*, and can phylogenetic multivariate imputation fill in species that lack them? Written up as **Box 1** ("Comparing the utility of TDT curves to other measures of heat tolerance within a comparative framework") plus its supplement — the parent paper and target journal are **not recorded here; ask Daniel**.

**Model.** Four-response MCMCglmm on **one row per species** — `ctmax` (dynamic CTmax, ramping assays), `ctmax_1h` (static CTmax for a 1-h exposure, from each TDT line), `tdt_z` (TDT slope) and `cfts` (fertility limit, Parratt's TFL80 at day 7), with rearing temperature (centred at 23 °C) as a covariate on `cfts` only (`at.level(trait, "cfts"):rear_c`): `us(trait):animal` (phylogeny) + `us(trait):units` (species-level residual); missing traits are estimated by data augmentation. Also a z-scaled version and a no-phylogeny version (units only, for ΔDIC). Phylogenetic H² = phylo / (phylo + units). A species' estimate = intercept + phylogenetic BLUP.

**Data sources** (as cited in the ms; verify before re-citing): CTmax from the rows labelled "van heerwaarden PNAS" in `drosi_data.csv` (the ms cites van Heerwaarden & Sgrò 2021 and Kellermann et al. 2012 — which paper these rows come from is unconfirmed, see the `<!-- CHECK -->` comment in the ms) plus Parratt et al. 2021 (read from their Dryad file, see below); TDT parameters refitted from raw knockdown times for Jørgensen et al. 2019's 11 species (`data/Jorgensen_Drosophila_heat_tolerance_static_assays.xlsx`, Dryad doi:10.5061/dryad.840j728) and for **8 new species** supplied by Vanessa (`data/tdt_curves.csv`; commit `eb1ff93`, 2023-02; methods in the supplement); *D. pseudoobscura* z from the file (source not in the repo; the ms also cites Rezende et al. 2014); fertility limits from Parratt et al. 2021's Dryad file (`data/Parratt2021/alldata_Dryad.xlsx`, doi:10.5061/dryad.f4qrfj6tt), matched by species name.

**People.** Vanessa Kellermann (La Trobe) and Carla Sgrò (Monash) — data and co-authors; Vanessa revised Box 1 (Sep 2023). Pieter Arnold wrote `R/damage repair models.Rmd`. Johannes Overgaard has expressed interest in joining (2026). Respect each author's code.

**Status.** Box 1 drafted and last edited 2023-09-28; damage–repair exploration added Oct 2024; work being revived Dec 2026. Terminology is in flux: the ms says "critical fertility limits (CFLs)" and the data column is `cfts`, but Daniel's sister project uses **TFL (thermal fertility limit)** — confirm which term before editing prose.

**Related projects** (sibling folders): `tls_model_equivalence` (bayesTLS; 4PL/TDT framework; ships the Ørsted 2024 *D. suzukii* data) and `tissue_tls`. The TLS roadmap defers *static-CTmax → TDT conversion* to a separate paper; how this project relates to that is **[UNKNOWN — ask Daniel]**.

## 3. Repository layout

```
ms/ms.qmd               Box 1 + supplement (the analysis lives here, in chunks)
ms/ms.docx              rendered for collaborators (2023 render)
R/func.R                helpers: tree_checks, tdt_calc, extract_blups, predict_accuracy, plot_trait_tree, trait_tree_key, phylo_corrs, total_corrs, loso_cv, cv_summary
R/damage repair models.Rmd  Pieter's damage/repair landscape exploration; inputs (ectotherm.csv, weed*.csv) NOT in repo
R/Colinet.R             scratch TDT calc for two Colinet curves
R/Analyses_CTmax_z.R    third-party cross-taxon CTmax–z plotting script; not used by ms
data/drosi_data.csv     raw compiled data: 149 rows (one per CTmax measurement), 114 species (3 spelled two ways, e.g. "D. affinis"/"D.affinis");
                        z and fertility limits are copied onto every row of a species. The ms setup chunk reduces it to one row per species (§5).
data/tdt_curves.csv     knockdown times (minutes, females) for the 8 new species (from data/tdt_data.xlsx, the raw lab workbook;
                        its "analysed" sheet names the species behind the codes, e.g. rub = D. rubida)
data/Jorgensen_*.xlsx   Jørgensen et al. 2019 static assays (Dryad): knockdown minutes, females; read with skip = 9.
                        Pot.mean = "N" rows are vial medians where not every fly knocked down (kept)
data/Dataset_CTm*_z.txt cross-taxon TDT compilations used by R/Analyses_CTmax_z.R
data/Parratt2021/       Parratt et al. 2021 Dryad files: alldata_Dryad.xlsx (43 species x 4 rows: cutoff 50/80 x Time E1 = days 1-7 / E7 = day 7;
                        abs = TFL capped at LT; LT; mean_CTL = ramping CTmax, males; Rearing_temp 18/23/25) + ReadMe
data/plants.xlsx        "Andy's plant data" (6 rows); not used by ms
data/Rezende_Science_Data_Scripts/, Thermal-tolerances-main/, doi_10/
                        third-party code + data (Rezende et al. 2020 Science; Jørgensen et al. 2021 Sci Rep scripts;
                        Jørgensen Dryad files) — gitignored, Dropbox only, reference material
phylogeny/drosi2.tre    tree used by ms (drosi.tre = earlier version); not ultrametric -> force.ultrametric(method = "extend")
bib/                    refs.bib, nature.csl, template.docx (Word reference doc)
output/                 GITIGNORED, Dropbox only:
  model/mv4_tfl80d7_species*.rds  the 3 current fits (four traits, Parratt data from Dryad, TFL80 day 7, rearing covariate; 2026-12-21)
  model/mv4_species*.rds  superseded (built on the scrambled Parratt rows)
  model/mv_species*.rds   intermediate three-trait fits from the same day — superseded, deletable on Daniel's OK
  model/mcmcglmm_model*   superseded 2023 row-level fits (~1.3 GB) — kept until Daniel says otherwise
  cv/loso_cv_tfl80d7.rds  leave-one-species-out predictions for the current model (`cv` chunk); cv/loso_cv.rds superseded
  fig/fig1.pdf, fig1.png  Figure 1 (PDF for submission, PNG for the Word render); fig/archive/ = superseded versions
```

This predates the house compendium layout (`output/models`, `notes/`, `renv.lock`). Don't restructure without asking; if new decision notes are needed, propose a `notes/` folder with dated `YYYY-MM-DD-topic.qmd` files.

## 4. Rendering and models

- **Render:** `quarto render ms/ms.qmd` writes `ms/ms.docx` (Word via `bib/template.docx`) and `ms/ms.pdf` (xelatex, MacTeX) in ~1 min. Inspect the output, not just the exit code: extract the docx text (`pandoc ms/ms.docx -t plain`) and look at the PDF pages. Figure 1 is printed at 85% width so image + caption fit one page in both formats (the PDF has explicit 25 mm top/bottom margins; LaTeX's default text height was too short).
- **Fits are cached.** `rerun = FALSE` in the `models` chunk reads `output/model/mv4_tfl80d7_species*.rds`. Refitting = three 300k-iteration fits, a few minutes each (2026-12-18); still get Daniel's go-ahead, and save under new names rather than overwrite. Figure 1 (`fig1.pdf` + `fig1.png`) is likewise only redrawn with `rerun = TRUE` in `fig-treesub` — redraw it whenever its inputs change, or the render shows a stale figure. The render includes `fig1.png` directly (magick can't read PDFs here: no ghostscript/pdftools).
- **Cross-validation is cached.** `rerun_cv = FALSE` in the `cv` chunk reads `output/cv/loso_cv_tfl80d7.rds`. A rerun is 175 refits (~25 min on 9 cores, forked with `mclapply`); redo it after any change to the data or the model.
- **Checking numbers without a render:** `knitr::purl()` the ms (copied to `.Rmd`), source it from the repo root, then evaluate each inline `` `r ...` `` expression. Keep the real `p_load` line — a reduced `library()` list once hid a masking bug that broke the render (2026-12-18).
- **A clean checkout cannot render**: `output/` is gitignored, so the fits and Figure 1 exist only on Dropbox.
- **Packages:** R 4.6.2 / Quarto 1.7 locally; all packages the ms uses are installed (2026-12-18). No CRAN mirror is set (`repos = @CRAN@`), so `p_load` cannot install anything during a render — install with `repos = "https://cloud.r-project.org"`. `ggtree` (Bioconductor) is not installed and not used; `p_load` only warns. The setup chunk runs `rm(list = ls())`.
- **Masking:** `p_load` attaches `multcomp` → `MASS`, whose `select()` hides dplyr's. Write `dplyr::select()` in the ms.
- HTML renders (notes, reports) must set `embed-resources: true`.
- **Project root:** there is no `.Rproj` (removed 2026-12-18); `here::here()` finds the root through `.git`, so run code from inside the repo.

## 5. Data and model decisions (settled with Daniel, 2026-12-18)

Do not quietly revisit; if you think one is wrong, make the case explicitly. All are implemented in code in the ms setup chunk — `data/` is untouched.

- **One row per species.** The old row-level model pseudo-replicated z and fertility limits (copied onto every row) and reproduced observed z exactly. The `species` random effect is dropped (not identifiable with one row per species).
- **CTmax:** the "van heerwaarden PNAS" value where a species has one (96 species), otherwise Parratt et al. 2021's ramping CTmax from Dryad (17 species). One protocol per species, not averaged. (The "poor agreement", r = 0.19, that motivated this was the label scrambling; matched by name the sources agree at r = 0.89, Parratt 0.5 °C lower — averaging is now defensible but the rule stands unless Daniel changes it.) CTmax from the chronic study (van Heerwaarden & Sgrò 2021) is not used.
- **Fertility limit: Parratt et al.'s TFL80 at day 7 (E7)** (Daniel, 2026-12-21) — their headline measure (24 of 43 capped at LT80 = the paper's "19 of 43 sterilised below the lethal limit"; *Z. indianus* 34.8 as quoted). Not TFL80 days 1–7 (E1), which `drosi_data.csv` used and which equals LT80 in 33 of 43 species. Capping means 24 of the 42 analysed values equal the lethal limit — some CFL–lethal correlation is built in; state it. Chronic values (van Heerwaarden & Sgrò 2021) are excluded.
- **Rearing temperature** (Parratt: 6 species at 18 °C, 32 at 23, 4 at 25 among those analysed) is a covariate on the fertility limit, centred at 23 °C; species without Parratt data get 0 (Daniel, 2026-12-21). It is confounded with species' thermal ecology (cool species reared cool) — note when interpreting.
- **Both CTmax sources are dynamic (ramping) assays** (Daniel); Parratt's is `mean_CTL` (knockdown, males, 0.1 °C/min).
- **Fourth trait: static CTmax standardised to a 1-h exposure** (`ctmax_1h`), T(t) = CTmax_1min − z·log10(t). 1 h, not the 1-min intercept or 4 h: assays centre on ~30 min, and the sampling correlation between the z and static-CTmax estimates is +0.92 at 1 min, −0.43 at 1 h, −0.80 at 4 h.
- **z and ctmax_1h come from the same TDT fit** (`tdt_calc(x, t_ref = 60)`, OLS of log10 knockdown minutes on temperature) for 19 species: the 8 new species (unrounded; adds *D. rubida*) and Jørgensen's 11 (all rows; reproduces the published z within 0.16). *D. pseudoobscura* keeps its file z, `ctmax_1h` NA.
- **Tree tip `D.meridionalisa` is renamed `D.meridionalis`** in code (the tip sits among repleta-group relatives). *D. mayaguana* is genuinely absent from the tree and is dropped.
- Result: 115 species with data, 114 analysed; dynamic CTmax 113, static CTmax (1 h) 19, z 20, fertility limit 42.

Earlier fixes (2026-12-18): species counts in the text (were miscounted); `extract_blups()` aligns phylogenetic and species BLUPs by name (they were added by position, 112/112 mismatched); Figure 1 typos; supplement species list (*D. rubida*, *kikkawai*); the ms called the ramping CTmax "static" and the TDT measures "dynamic".

**Figure 1** (`fig-treesub`, 8.1 × 11.2 in, fills a Word page at 6.5 in wide): (a) circular tree (`plot_trait_tree(..., legend_pos = "none")`), one ring per trait (inside out: dynamic CTmax, static CTmax 1 h, CFL, z), each shaded light→dark by value in its own hue (blue, amber, aqua, orange — validated as adjacent pairs), empty tiles = no data; its key is drawn in a strip below by `trait_tree_key()`; (b, c) observed vs leave-one-species-out predicted static CTmax (1 h) and z, with 95% prediction intervals; (d) static CTmax (1 h) vs CFL for the 11 species with both (raw r, not phylogenetically corrected). Daniel's requests: large tip labels, ring label "z (TDT)" (plotmath superscripts render badly at that size), no legend title, uncertainty shown on estimates.

**Resolved 2026-12-21 — scrambled Parratt rows.** The Parratt rows of `drosi_data.csv` hold Parratt's values in their species-code order (Daff, Dalb, Dald…) beside reordered names, and their `cfts` is TFL80 days 1–7 (E1). Never use the Parratt values in `drosi_data.csv`; the ms reads the Dryad file and matches by name (z values on those rows were entered by name and are fine). Matched by name, Parratt's CTmax agrees with the PNAS CTmax (r = 0.89) and with static CTmax (r = 0.93). A Dryad API account exists (credentials in `~/.dryad_env`, never in the repo) but downloads only open ~3 weeks after 2026-12-18; Daniel got the files from Vanessa.

**Still open:** which paper(s) the "van heerwaarden PNAS" CTmax rows come from, and whether `@Heerwaarden2021` still belongs in the CTmax citation (the one `<!-- CHECK -->` comment left in the ms); the source of *D. pseudoobscura*'s z. Results wording rewritten 2026-12-21 for the corrected data: lethal and fertility limits are phylogenetically correlated (CrIs exclude 0), with the capping caveat stated; little evidence that z covaries with either; heading "Lethal and sub-lethal limits are evolutionarily correlated in *Drosophilids*". Daniel has not yet reviewed this rewrite.

## 6. Open reviewer concerns — raise, don't resolve silently

Mark as **[DECISION NEEDED]** and bring to Daniel:

- **Prediction accuracy is cross-validated** (since 2026-12-18): leave-one-species-out, refitting the model with the species' value hidden and predicting it from the values MCMCglmm imputes (`$Liab`, so the prediction uses the phylogeny and the species' other traits). z and static CTmax are hidden together (same TDT curve), otherwise z would leak in through static CTmax. Refits use shorter chains (100k after 3k burn-in, 2,000 samples). Results with the corrected Parratt data (2026-12-21): static CTmax r 0.95, dynamic CTmax 0.73, CFL 0.64, z 0.30 (CI includes 0) — z is the trait the model cannot predict. The in-sample comparison in the `posteriors` chunk is a fit check only.
- **Species estimate definition.** Estimates are intercept + phylogenetic BLUP, which ignores the residual (non-phylogenetic) cross-trait covariance. The alternative for missing cells is the augmented values MCMCglmm stores in `$Liab` (`pl = TRUE`).
- **Prior sensitivity.** Inverse-Wishart `V = diag(4), nu = 1.002` with only 19–20 species for the TDT traits: correlations and H² may be prior-driven. Check parameter-expanded priors.
- **Shared estimation error.** z and static CTmax come from the same regression; their sampling errors correlate (median −0.43 at 1 h), which can leak into the residual covariance between them. Measurement-error terms (`mev`, or a bivariate error covariance) would address it.
- **Measurement error unused.** `ctmax_se` is in the data but not passed as `mev`.
- **Like-for-like measurands.** TDT data are knockdown times in minutes on females for both the new species and Jørgensen's (checked 2026-12-18). Still unchecked: the sex and ramp rate behind the "van heerwaarden PNAS" CTmax versus Parratt's (males, 0.1 °C/min per their preprint) — a likely reason the two sources agree poorly (r = 0.19).
- **Censoring.** Flies not knocked down at 35 °C (*D. simulans*, *D. hydei*) were scored at the termination time — that biases z. A censored time-to-event fit would handle it.
- **Interval language.** Bayesian intervals are "95% CrI" (HPD); the prediction-accuracy correlations use `cor.test()`, so their "95% CI" are genuine confidence intervals — keep the distinction.

## 7. Working conventions

- **Commit only when asked**, after showing the diff and proposing a message; **never push** (Daniel pushes). Work on `main` unless told otherwise.
- **`data/` is READ-ONLY.** Derived data goes in `output/`, made by code.
- **Large artefacts never go in git** — model fits, `.rds`, the third-party data folders. Add files by name, never `git add -A`.
- **Before deleting or moving anything**, list the exact paths and get Daniel's explicit OK.
- **Analysis code lives in `ms/ms.qmd`** as simple annotated chunks (data → model → post-processing → numbers); `R/` holds named, roxygen-documented functions. Paths via `here::here()`.
- **Manuscript prose** is visible markdown with short inline R; precompute named scalars in chunks rather than long inline expressions or `cat()` blocks.
- **Keep this file and `README.md` current**: update them in the same change when a decision, file or status changes. A drifted CLAUDE.md is a bug.
- **Equations:** LaTeX/Quarto syntax in `.qmd`/`.Rmd`/README; plain text in chat (see `~/.claude/CLAUDE.md`).
- **Collaborator copies** are `.docx` rendered from Quarto with `bib/template.docx`.
- **Email:** draft the text; Daniel sends. Never contact collaborators.

## 8. Citations

**Never invent a citation.** Every reference must resolve to `bib/refs.bib` (style `bib/nature.csl`) and be checked against the publisher, DOI or Crossref record, with the supporting passage read. If a load-bearing claim lacks a source, flag it: "I need to verify this".

## 9. Reviewer checklist (run on every substantive analysis or claim)

- **Imputation.** Is a pattern carried by observed species or by imputed ones? Imputed species shrink towards the phylogenetic mean — acknowledged? With 21 species for z, how much do the phylogenetic correlations involving z rest on imputation?
- **Convergence.** ESS and trace plots for every (co)variance, not only the means.
- **Phylogenetic correlations.** Report with credible intervals; a wide interval spanning zero is "little evidence", not "no correlation".
- **Measurands.** Static vs dynamic CTmax, knockdown vs mortality, fertility on survivors vs all flies — like-for-like?
- **Framing.** Correlational comparative patterns are not causal; in-sample fit is not predictive accuracy.

When you spot a problem: name it, explain the risk, and propose a concrete fix or test.

## 10. Do not

- Fabricate any number or citation — see §0.
- Commit unless asked; push ever.
- Edit files in `data/`.
- Refit models, overwrite `output/model/*`, or delete anything without asking.
- Silently change a modelling choice (priors, random-effect structure, tree, data inclusion such as the 35 °C censored flies).
- Put confidential material (unpublished collaborator data details, emails, grant text) in tracked files — the repo is public.
