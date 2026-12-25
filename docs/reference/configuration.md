# Configuration

The config is a JSON file:

```json
{
    "run_parent_dirs": [
        "/path/to/runs",
        "/path/to/more/runs"
    ],
    "output_directory": "/path/to/output",
    "project_id_translation_file": "/path/to/project_id_translation.csv",
    "scan_interval_seconds": 3600,
    "collect_fastq_stats": true,
    "num_fastq_stats_collection_processes": 16
}
```

| Key | Description |
|---|---|
| `run_parent_dirs` | List of directories that contain sequencing run directories. Ones that don't exist are skipped **(required)** |
| `output_directory` | Where to write the [output files](outputs.md) **(required)** |
| `project_id_translation_file` | [Project ID translations](#project-id-translations) |
| `scan_interval_seconds` | Time to wait between scans (default: 3600) |
| `collect_fastq_stats` | Collect per-library read and base counts, and quality. This reads every FASTQ file, or the sequencing summary for Nanopore runs, so it's slow (default: `false`) |
| `num_fastq_stats_collection_processes` | Number of FASTQ files to read in parallel, for Illumina runs (default: 1) |
| `budget_tracker` | See [Feeding the budget tracker](../guides/budget-tracker.md) |

Relative paths are relative to the directory that the collector is started from.

If the config is missing or invalid when the collector starts, it exits with status 1. After that, changes take effect
without restarting it. If the new config is invalid, `load_config_failed` is logged and the last valid one is used.

## Project ID translations

This optional file translates project IDs from samplesheets into the ones to use in the output. IDs that aren't in it
are left as they are.

```csv
samplesheet_project_id,translated_project_id
28,antibiotic_resistance
35,outbreak_investigation
```

If the setting is there but the file isn't, the config is invalid.
