# ROTS continuation configs (101+)

These assignments were generated from `imports/results/config-097-ROTS.csv` through `config-100-ROTS.csv` on 2026-12-17.
An original job is considered complete only when both `default` and `norm_method-none` ROTS settings appear in its export.
The export field `sim_job_index` maps results back to original job IDs. Missing IDs are represented by exact, contiguous ranges; each config contains at most 1,000 jobs.

## Before launching

Stop the original ROTS runs for configs 097–100 before starting these configs. The old assignments still own the same missing job IDs, and running both sets at once would duplicate work. The imported exports do not include in-flight progress that was not exported; those jobs will be rerun.

Each new config writes to `results/assignments_101_ROTS/config-NNN-ROTS`. The two prior ROTS settings, `default` and `norm_method-none`, remain enabled under the `core` profile.

## Export coverage

| Original config | Jobs with any exported result | Fully complete jobs (both settings) | Jobs to rerun | Missing-ID intervals | New shards |
|---|---:|---:|---:|---:|---:|
| 097 | 21,218 | 21,214 | 12,806 | 23 | 35 |
| 098 | 9,190 | 9,186 | 24,834 | 20 | 41 |
| 099 | 2,820 | 2,817 | 31,203 | 29 | 59 |
| 100 | 4,689 | 4,686 | 29,334 | 18 | 42 |

Total: **177 configs**, numbered `101`–`277`. Each file is listed in `config/assignments_101_ROTS` and can be run with:

```powershell
Rscript --vanilla scripts/simulation_pipeline/run_machine.R --config config/assignments_101_ROTS/config-101.dcf
```

Use the corresponding config filename for each machine. Results are in a new output tree and should be included when the ROTS result exports are next combined.
