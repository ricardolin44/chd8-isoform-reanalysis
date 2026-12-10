# Permutation null for rMATS

**Question.** How many genes would rMATS report as significantly spliced if the genotype labels carried no signal?
To find out, the same rMATS test is rerun many times on shuffled sample labels, and the counts are compared with
the count for the true labels.

**Why it is fast.** rMATS can be split into `--task prep` (read the BAMs, count junction reads) and `--task post`
(the statistics for one given grouping of samples). Prep runs once per dataset and stage. Every label draw then
runs only post against the cached counts, which takes minutes instead of re-reading all BAMs.

## Scripts

1. `run_prep_array.sh`: one task per (dataset, stage). Runs `rmats.py --task prep` over all BAMs of that stage and
   keeps the counts in a persistent `--tmp` folder on the shared filesystem. Node-local `/tmp` does not work: other
   compute nodes cannot see it.
2. `run_post_array.sh`: one task per label draw (the true labels or one shuffle). Runs `rmats.py --task post`
   against the cached counts, keeps events with FDR ≤ 0.05 and |ΔPSI| ≥ 0.2 (junction counts), writes one summary
   row (significant genes, significant events), and deletes its scratch output. If rMATS output is missing, the
   task fails: it never reports 0 hits.

## Joblists (CSV with a header row)

- `manifests/prep_stages.csv`: `project, project_dir, coldata_path, stage, libtype`
- `manifests/full_rmats_joblist.csv`: `project, project_dir, stage, tmp_dir_name, libtype, draw_type, group,
  draw_idx, fake_mutant, fake_wt`. `draw_type` says whether the row uses the true labels or a shuffle, and `group`
  says which subset of samples is compared. `fake_mutant` and `fake_wt` are the sample IDs of the two groups,
  separated by `;`.

The joblists were built from each dataset's sample sheet. The script that built them is not included.
