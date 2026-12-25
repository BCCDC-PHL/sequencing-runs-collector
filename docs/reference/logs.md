# Logs

Logs are in [JSON Lines](https://jsonlines.org/) format: each line is a JSON object.

```json
{"timestamp": "2026-12-08T10:15:00.123", "level": "INFO", "module": "core", "function_name": "collect_and_write_run", "line_num": 560, "message": {"event_type": "run_data_written", "sequencing_run_id": "240101_VH00123_12_AAAAAAAM5"}}
```

`message` always has an `event_type`. Unexpected errors also have the traceback, under a top-level `exception` key.

## Events to watch for

| Event | Meaning |
|---|---|
| `load_config_failed` | The config is invalid. The last valid one is still being used, unless the collector has just started |
| `scan_failed` | The scan stopped early, eg. because the output directory isn't available. It's tried again at the next one |
| `run_parent_dir_unreadable` | A parent directory exists but can't be read, so its runs were skipped |
| `run_parent_dir_not_found` | A parent directory doesn't exist. This is expected for ones that are listed ahead of time |
| `collect_run_failed` | A run couldn't be collected. It's tried again at the next scan |
| `no_libraries_collected` | An Illumina run was collected, but without any libraries. This is usually because its samplesheet is missing, or isn't where it's expected to be. It won't be collected again unless you delete its output |
| `failed_to_find_samplesheet`, `failed_to_parse_samplesheet` | The same, for a Nanopore run |
| `interop_summary_failed` | An Illumina run's metrics couldn't be read, so they're blank |
| `fastq_stats_failed` | A FASTQ file couldn't be read, so that library's stats are blank |
| `budget_tracker_export_failed` | The budget tracker's files weren't updated. It's tried again after the next scan |
| `budget_tracker_legacy_mismatch` | A run's library counts differ from the older scripts' |
