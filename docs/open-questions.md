# Open questions and pending corrections

Running list of things found while rebuilding the pipeline, to be resolved
before submission. Tick them off as they are settled.

---

## Must check before Table 3 / section 4.5 is finalised

- [ ] **Bithionol evidence is overstated.** Table 3 says *"Bithionol showed
  antimalarial activity through inhibition of Plasmodium glutamate
  dehydrogenase [82]"*. Zocher et al. 2012 did no parasite assay: they showed
  that bithionol, hexachlorophene and GW5074 — all known *bovine* GDH
  inhibitors — were more effective on recombinant PfGDH2 than on PfGDH1. That
  is enzyme-level evidence only. Our own screen found bithionol inactive at
  10 µM, which is consistent. Rewrite the row to say what the paper shows.
- [ ] **Pralatrexate is not a Touchstone compound** but sits in a table
  captioned "Touchstone hit molecular structures". Its evidence (Seetin 2025)
  is docking/MD plus enzymatic inhibition of PfDHFR-TS — no parasite assay.
  Either recaption the table or move the row.
- [ ] **Thiazolopyrimidine** is a Malaria Box *derivative*, not the CMap
  compound. Counting it as confirmed inflates the total.
- [ ] **Ellipticine and epirubicin are missing from Table 3** despite having
  the strongest evidence in the whole hit list (ellipticine: oral 50 mg/kg,
  100% inhibition in *P. berghei*, SI > 280. Epirubicin: nanomolar against
  sensitive and MDR *P. falciparum* and *P. vivax* field isolates, effective
  in vivo in *P. yoelii*, transmission-blocking). Both were dropped with the
  mepacrine anthracyclines "because of their toxicity". Mitoxantrone,
  doxorubicin and daunorubicin genuinely are weak; these two are not.
- [ ] **Add an evidence-strength column** (in vivo/clinical, in vitro,
  target-level, analogue-only) to Table 3. This fixes the inconsistent
  counting at source.

## Numbers to reconcile

- [x] Compounds tested / active denominator — **decided: include the earlier
  screens**, so 25 tested and 13 active. `INCLUDE_PRIOR_SCREEN` in
  `script11_figure1.R` switches it back if that changes.
- [ ] Abstract, introduction and section 4.7 still carry the old inconsistent
  counts (19 / 12 / 13 literature-confirmed; 21 vs 22 tested; 13 / 10 / 11
  active). Propagate the settled numbers once Table 3 is fixed.
- [ ] Best IC50: use **11 nM** everywhere; section 4.6 and 4.7 say "10 nM
  range".

## Methods corrections

- [ ] **3.2** "tas>0.2" should be "tas >= 0.2" (the code uses `>=`, and
  section 2 states it correctly).
- [ ] **3.3** "BING genes" is wrong. The code selects
  `feature_space == "best inferred"` = **9,196 genes**. BING conventionally
  means landmark + best inferred = 10,174. State the number explicitly.
  Sensitivity analysis over the full BING set is still to be run.
- [ ] **3.3** "ties were broken randomly" — `order()` is a stable sort, so
  ties keep their original gene order. Correct or drop the sentence.
- [ ] **3.5** The 3-to-9 cell line requirement is described but never applied:
  `wfpaper_final09_cellular_context.R` tests `instances_selected$cell_iname`
  (the whole dataset) rather than the per-drug subset, so the condition is
  constant across the loop. Either fix the filter and regenerate Figure 2, or
  reword 3.5 to describe what the code does.
- [ ] **3.8** "the union of the reduced Drug Repurposing Hub dataset and the
  selected compounds" is an **intersection**.
- [ ] **3.11** says the literature search covered Touchstone hits only. It
  actually covered all 72, including 28 non-Touchstone compounds whose results
  are not reported anywhere.
- [ ] **3.12** sorafenib is listed as Selleck Chemicals; the compound table
  says it came from a colleague.
- [ ] **3.12** "dissolved to ? µM stocks in DMSO?" — fill in.
- [ ] **3.12** controls: the section names pyrimethamine (2.5 µM) and
  clindamycin (6 nM), but the IC50 file reports chloroquine (0.034 µM) and
  dihydroartemisinin (0.007 µM). Both sets probably belong, in the right
  places.
- [ ] "Ionidamine" should be lonidamine, in the text and the compound table.

## Results and discussion

- [ ] **Table 1 needs a baseline.** The partial AUC values are raw areas over
  FPR 0–0.01, where the maximum is 0.01 and a random classifier gives
  5e-5. The aggregated value of 2.3e-3 is therefore about 46x chance. Also
  report the positive base rate: **3,308 of 315,615 pairs (1.05%)**.
- [ ] **Tunicamycin's negative result is explained**, not contradictory:
  Fenollar et al. 2022 show a delayed-death phenotype that only appears in the
  second intraerythrocytic cycle, which a 1-cycle 72 h assay cannot detect.
- [ ] **The real novelty is understated.** Of the five Touchstone hits with no
  prior antimalarial literature that were tested, three were active
  (IMD-0354 2.39 µM, tyrphostin AG1478 2.31 µM, oligomycin A 0.12 µM). Hit
  rates were nearly identical for Touchstone and non-Touchstone compounds
  (5/11 vs 5/10), and the best compound overall — pralatrexate at 11 nM — is
  non-Touchstone, so it could not have been found through the CLUE online tool.
- [ ] **Mechanistic convergence worth a sentence:** Ferreira et al. 2020
  identified GlcNAc-1-P-transferase as a likely epirubicin target — the same
  enzyme tunicamycin inhibits. Two independent hits, one target.
- [ ] **Section 4.5 duplicates Table 3** in prose for methotrexate, bithionol,
  gossypol, cyclosporin A, nelfinavir, sorafenib, thapsigargin, lonidamine and
  thiazolopyrimidine. Cut one or the other.

## Experiments a reviewer will ask for

- [ ] **No cytotoxicity or selectivity index anywhere.** Most hits are
  anticancer agents; "active against *P. falciparum*" is not interpretable
  without a human-cell IC50. For pralatrexate at 11 nM this is the
  make-or-break number.
- [ ] **No null model for the literature validation.** "12 of 34 had prior
  antimalarial reports" means nothing without the background rate. Running the
  same PubMed search over a matched random sample of Touchstone compounds that
  did *not* pass the threshold would make the claim quantitative. Cheap — it is
  in silico only.
- [ ] **The promiscuous-cytotoxin confound.** The method selects compounds
  with strong transcriptional signatures, which skews toward cytotoxic agents,
  which also kill parasites. Compare TAS and MoA-class composition of hits
  versus non-hits and address it directly.
- [ ] **Below-threshold negative controls** were never tested in vitro.

## References

- [ ] [4] and [39] are the same paper (Tse, Korsik & Todd 2019) under two
  numbers.
- [ ] [1] is dated 2021 but the quoted case figures (249 million cases,
  608,000 deaths) are 2022 data, which come from the 2023 report.
- [ ] Gossypol's primary antimalarial references ([86] Heidrich 1983,
  [87] Royer 1986, [88] Razakantoanina 2000) were not retrieved by the
  automated search — Heidrich is in a journal that is probably not
  PubMed-indexed. If they stay, Methods should say the search was supplemented
  manually.
- [ ] Run a citation check over all ~130 references before submission.

## Code and repository

- [ ] **Revoke the API key** that was hard-coded in
  `wfpaper_final15_compare_quotes.R` line 47. Confirm it is absent from git
  history before the repository is made public.
- [ ] `script04_functional_analysis.R` — decide whether it goes in the paper.
  If so it needs rewriting as an over-representation test: the `direction`
  loop always reads the upregulated set, `GO_db_list` is filtered in place so
  each iteration shrinks the gene sets cumulatively, and the ranking statistic
  is inverted for fgsea.
- [ ] `utils.R` `retain_best_BRDIDs` line 124: `tmp_tbl[2:dim(tmp_tbl)[1], ]`
  omits the only candidate when there is one row. Use
  `seq_len(nrow(tmp_tbl))[-1]`.
- [ ] `script05` line 249 (was `final18`): dangling `pred_data$name <-`
  followed by the list assignment on the next line.
- [ ] Zenodo deposit for `Data/CLUE_calculated` (211 MB) and a DOI to cite.
- [ ] `docs/environments.md`: heavy steps ran on server R 4.3.3 with system
  packages, light steps under renv on the laptop. Record which ran where.
