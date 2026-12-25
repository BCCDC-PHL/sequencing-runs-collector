# sequencing-runs-collector

Collects data from the output directories of our sequencers, and writes run and library-level data for each
sequencing run to CSV files.

It runs continuously as a service. In each scan, it looks for sequencing runs that haven't been collected yet, and
collects them one at a time. These instruments are supported:

| Instrument | Type | Model | Example run ID |
|---|---|---|---|
| MiSeq | `ILLUMINA` | `MISEQ` | `240101_M00123_0012_000000000-ABCDE` |
| NextSeq 2000 | `ILLUMINA` | `NEXTSEQ` | `240101_VH00123_12_AAAAAAAM5` |
| MiSeq i100 | `ILLUMINA` | `MISEQ_I100` | `20240101_SH00123_0012_ASC1234567-SC3` |
| GridION | `NANOPORE` | `GRIDION` | `20240101_1000_X2_FAA00001_1a2b3c4d` |
| PromethION 2 Solo | `NANOPORE` | `PROMETHION` | `20240101_1100_P2S_00099-B_PAA00002_5e6f7a8b` |

## Which runs are collected

A directory is collected if:

- it's directly inside one of the config's `run_parent_dirs`
- its whole name is a run ID in one of the formats above, so renamed copies like `<run_id>_old` are ignored
- it contains a file called `upload_complete.json`, which shows that the upload to the analysis server is complete. A run
  without it is skipped, and checked again in the next scan
- there's no output for that run ID yet

!!! note "Runs are only collected once"

    Changes to a run after it's been collected, like a new demultiplexing or a corrected samplesheet, aren't picked up.
    To collect a run again, delete its [output directory](reference/outputs.md).

## When something goes wrong

- If a run can't be collected, that's [logged](reference/logs.md) and no output is written for it. The scan carries on
  with the other runs, and it's tried again in the next scan.
- Some missing or invalid files don't stop the run from being collected. The values that come from them are left blank.
- If a run was collected but no libraries were found, `no_libraries_collected` is logged.
- The config is reloaded before each scan and each run. If it's invalid, the last valid one is used.
