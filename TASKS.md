# Tasks

## Open

- [ ] `1_scripts/part-2_QC-and-cell-filtering/part-2.2-load-10x-genomics-data.R`,
      line 23: the comment says "choose from sample_name column"; the column is
      `sample_id` since `6ef23c7`.
- [ ] Same file, line 24: the example `"Participant_1"` is not a `sample_id`
      value. Use one such as `"Periodontitis_Pre_1"`; keep `"Healthy_1"` as the
      working default.
- [ ] `6ef23c7`'s message says `Donor` was recoded to `Patient`, but the healthy
      samples are still `Donor_1` to `Donor_4` in `sample_names.tsv`. Confirm
      this is intended. Likely yes: `Patient_N` links each patient's Pre and
      Post samples, while healthy donors appear once; if confirmed, close this.
- [ ] `1_scripts/part-3_integration-and-clustering/part-3.3C-quantifying-batch-effects.R`,
      lines 24-25: resolve the two TODOs (match code headings to the file name;
      rework the transition notes to align previous and upcoming sections).
- [ ] Rename `part-4.2B-integration-method-2-RCPA.R` to `...-RPCA.R`, and number
      `part-4.2D-integration-method-3-FastMNN.R` as method 4 (`4.2C` is also
      "method-3"). Update references, including `part-3.0-dependencies.R`.
- [ ] `part-5.3B-select-best-integration-method.R` picks the method on sample
      mixing alone; condition separation is only printed. Check the winner's
      separation is not near zero, or decide whether it should affect ranking.

## Audit 2026-12-07 (ponytail-audit of AGENTS.md and TASKS.md)

### Must fix

- [x] 1. Step 6.1's dependency check uses `integrated_final` / `reduction_final`,
      which Step 5.3B creates. After 5.3B, sourcing 6.2A/6.2B skips 6.1 and
      fails on `resolutions` or the missing `clusters_res_*` columns. Make 6.1
      "done" mean the clustering columns exist, and fix the example in
      `AGENTS.md` §9.
- [x] 2. Steps 6.5 and 6.6 require 5.3B, which reloads all five integrated
      objects just to get `best_method`, and can pick a different method than
      the one the saved clustered object was built on. Save `best_method` and
      its scores in `07_clustering_metrics` (6.2B), restore them in 6.3, and
      drop 5.3B from 6.5/6.6's requirements.

### Should fix

- [ ] 3. `RUN_ID` is set in both `part-2.2` (line 49) and `part-3.1` (line 26),
      but `AGENTS.md` says never re-hardcode it. Say in `AGENTS.md` that both
      must change together.
- [ ] 4. `AGENTS.md` §1 says `part-6.1`'s banner still reads "STEP 15"; it reads
      "STEP 6.1". Delete that note.
- [ ] 5. `AGENTS.md` names `cell_metadata.csv` (§10 and Sensitive data); the file
      is `integrated_cell_metadata.csv`. It also says `06_clustered_final` comes
      from 6.3; 6.2B writes it and 6.3 loads it.
- [ ] 6. `AGENTS.md`'s `0_guide/` entry omits `Part 4 - Cell Type
      Identification.md`; add it as guide 4.
- [ ] 7. Add a small base-R check for `DEP_TABLE`: each step's sentinels are
      assigned in its own script and not by one of its prerequisites. List it
      under Verification in `AGENTS.md`.
- [ ] 8. Cut `AGENTS.md` "Status & next steps" (65 lines of changelog that
      repeats git history) to about 10 lines; keep current state and the "do
      not duplicate guide §§9-11 into 6.6" rule, and move open work (Part 4
      cell-type annotation) here.

### Nice to have

- [ ] 9. `AGENTS.md` says `set.seed(100)` runs once; `part-2.1` repeats its
      REPRODUCIBILITY MECHANICS block (lines 18-24 and 70-76), and 2.4, 2.6 and
      6.2B set their own seeds. Reword the rule and remove the duplicate block.
- [ ] 10. `part-5.3B-select-best-integration-method.R` banner says "STEP 5.3";
      make it "STEP 5.3B".
- [ ] 11. Donor/Patient naming: see the open item above.
