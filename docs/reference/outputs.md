# Output files

Each run has its own directory in the config's `output_directory`. It's only created once the whole run has been
collected, so its files are always complete.

```
<output_directory>
├── illumina
│   └── <run_id>
│       ├── <run_id>_run_summary.csv
│       └── demultiplexings
│           └── <run_id>-DEMUX-<n>
│               ├── <run_id>-DEMUX-<n>_demultiplexing.csv
│               └── <run_id>-DEMUX-<n>_sequenced_libraries.csv
└── nanopore
    └── <run_id>
        ├── <run_id>_run_summary.csv
        ├── <run_id>_acquisitions.csv
        └── <run_id>_sequenced_libraries.csv
```

Values that aren't available are left blank.

## Illumina

### Run summary

One row. The metrics are for all non-index reads together, from the run's InterOp files.

| Column | Description |
|---|---|
| `sequencing_run_id` | Sequencing run ID |
| `flowcell_id` | Last part of the run ID |
| `run_date` | Date from the run ID |
| `instrument_id` | Instrument ID, from the run ID |
| `experiment_name` | Experiment name (MiSeq) or run name from the samplesheet |
| `num_cycles_r1`, `num_cycles_r2` | Number of cycles for each non-index read |
| `cluster_count`, `cluster_count_passed_filter` | Number of clusters |
| `error_rate` | Error rate, measured from PhiX |
| `first_cycle_intensity` | Intensity of the first cycle |
| `percent_aligned` | Percentage of reads that aligned to PhiX |
| `q30_percent` | Percentage of bases with a quality score of at least 30 |
| `projected_yield_gigabases`, `yield_gigabases` | Yield, in gigabases |
| `num_reads`, `num_reads_passed_filter` | Number of reads |
| `percent_clusters_passed_filter` | Percentage of clusters that passed filter |
| `cluster_density`, `cluster_density_passed_filter` | Cluster density, in thousands per mm². From the first read and lane |
| `percent_occupied` | Percentage of wells that are occupied |

### Demultiplexing

One row. A run has a directory for each time it was demultiplexed before it was collected.

| Column | Description |
|---|---|
| `sequencing_run_id` | Sequencing run ID |
| `demultiplexing_id` | `<run_id>-DEMUX-<n>` |
| `demultiplexing_num` | Number of the demultiplexing, starting from 1 |
| `samplesheet_path`, `fastq_dir_path` | Paths relative to the run directory |
| `timestamp_demultiplexing_started` | Start time. Not available for the MiSeq |

### Sequenced libraries

One row for each library on the samplesheet. Columns from `q30_percent_r1` on are only collected if `collect_fastq_stats`
is on.

| Column | Description |
|---|---|
| `sequencing_run_id`, `demultiplexing_id` | As above |
| `library_id` | Library ID. For the MiSeq, any `_` is replaced with `-`, as it is in the FASTQ filenames |
| `project_id_samplesheet` | Project ID from the samplesheet |
| `project_id_translated` | [Translated project ID](configuration.md#project-id-translations), or the original if there's no translation |
| `index`, `index2` | Index sequences |
| `fastq_filename_r1`, `fastq_filename_r2` | FASTQ filenames |
| `sample_number` | Number after `_S` in the FASTQ filename |
| `q30_percent_r1`, `q30_percent_r2` | Percentage of bases with a quality score of at least 30 |
| `q30_percent_last_25_bases_r1`, `q30_percent_last_25_bases_r2` | The same, for the last 25 bases of each read |
| `fastq_md5_r1`, `fastq_md5_r2` | MD5 checksum of the FASTQ file |
| `fastq_file_size_mb_r1`, `fastq_file_size_mb_r2` | Size of the FASTQ file, in MiB |
| `num_reads`, `num_bases` | Total over R1 and R2 |
| `q30_percent`, `q30_percent_last_25_bases` | As above, for R1 and R2 together |

## Nanopore

### Run summary

One row, from MinKNOW's run report and final summary.

| Column | Description |
|---|---|
| `sequencing_run_id` | Sequencing run ID |
| `flowcell_id`, `flowcell_product_code`, `flowcell_channel_count` | Flow cell details |
| `run_date` | Date from the run ID |
| `instrument_id` | Instrument ID. For a P2 Solo, this is the instrument that it's attached to |
| `instrument_position` | Flow cell position |
| `device_type` | Device type, according to MinKNOW |
| `experiment_name` | Experiment (protocol group) name |
| `protocol_id`, `protocol_run_id` | MinKNOW protocol, and its unique ID for this run |
| `sequencing_kit` | Sequencing kit |
| `minknow_version` | MinKNOW version |
| `basecalling_enabled` | Whether MinKNOW did basecalling during the run |
| `samplesheet_path` | Path relative to the run directory |
| `timestamp_acquisition_started`, `timestamp_acquisition_stopped`, `timestamp_processing_stopped` | Times from the final summary |
| `num_reads_total`, `num_reads_passed_filter` | Number of reads, over all acquisitions |
| `yield_bases`, `yield_gigabases` | Bases in reads that passed filter, over all acquisitions |

### Acquisitions

One row for each acquisition. A run usually has a short one for calibration or a platform check before the sequencing itself.

| Column | Description |
|---|---|
| `sequencing_run_id` | Sequencing run ID |
| `acquisition_run_id` | MinKNOW's ID for the acquisition |
| `purpose` | What it was for, eg. `SEQUENCING` or `CALIBRATION` |
| `state`, `stop_reason` | State, and why it stopped |
| `timestamp_acquisition_started`, `timestamp_acquisition_ended` | Start and end times |
| `num_reads_total`, `num_reads_passed_filter`, `num_reads_failed_filter`, `num_reads_skipped` | Number of reads |
| `percent_reads_passed_filter` | Percentage of all reads that passed filter |
| `num_bases_total`, `num_bases_passed_filter`, `num_bases_failed_filter` | Number of basecalled bases |
| `percent_bases_passed_filter` | Percentage of basecalled bases in reads that passed filter |
| `basecalling_enabled`, `basecalling_model_version` | Whether basecalling was done, and the model |
| `channel_count`, `sample_rate`, `events_to_base_ratio` | Acquisition settings |

### Sequenced libraries

One row for each library on the samplesheet. The `alias` must be in the format `<library_id>_<project_id>`. Rows where
it isn't are left out, and logged. Read stats are only collected if `collect_fastq_stats` is on.

| Column | Description |
|---|---|
| `sequencing_run_id` | Sequencing run ID |
| `library_id`, `project_id_samplesheet` | From the alias, split at the first `_` |
| `project_id_translated` | [Translated project ID](configuration.md#project-id-translations), or the original if there's no translation |
| `alias`, `barcode` | Alias and barcode from the samplesheet |
| `fastq_dir_path` | Path relative to the run directory |
| `num_reads_passed_filter`, `num_reads_failed_filter` | Number of reads |
| `num_bases_passed_filter`, `num_bases_failed_filter` | Number of bases |
| `read_n50_passed_filter` | N50 read length, for reads that passed filter |
| `mean_read_qscore_passed_filter` | Mean of the reads' quality scores, for reads that passed filter |
