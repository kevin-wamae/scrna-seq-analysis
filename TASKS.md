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
      this is intended.
- [ ] `1_scripts/part-3_integration-and-clustering/part-3.3C-quantifying-batch-effects.R`,
      lines 24-25: resolve the two TODOs (match code headings to the file name;
      rework the transition notes to align previous and upcoming sections).
- [ ] Rename `part-4.2B-integration-method-2-RCPA.R` to `...-RPCA.R`, and number
      `part-4.2D-integration-method-3-FastMNN.R` as method 4 (`4.2C` is also
      "method-3"). Update references, including `part-3.0-dependencies.R`.
- [ ] `part-5.3B-select-best-integration-method.R` picks the method on sample
      mixing alone; condition separation is only printed. Check the winner's
      separation is not near zero, or decide whether it should affect ranking.
