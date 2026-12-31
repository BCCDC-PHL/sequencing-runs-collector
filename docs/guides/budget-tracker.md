# Feeding the budget tracker

The collector can also produce the data files for the
[sequencing budget tracker site](https://github.com/BCCDC-PHL/sequencing-budget-tracker-site):
`runs.json`, `libraries_by_month.json` and `libraries_by_run.json`. To turn this on, add a `budget_tracker` section to the config:

```json
{
    "budget_tracker": {
        "output_directory": "/path/to/budget-tracker-site/data",
        "legacy_counts_directory": "/path/to/summarize-sequenced-libraries/output",
        "instrument_types": ["ILLUMINA"]
    }
}
```

| Key                       | Required | Description |
|---------------------------|----------|-------------|
| `output_directory`        | yes      | Where to write the JSON files. Normally the `data` directory of the deployed site. |
| `legacy_counts_directory` | no       | `*_num_libraries_by_project_id.csv` files from the older `summarize-sequenced-libraries` scripts, for runs that the collector hasn't collected. |
| `instrument_types`        | no       | `ILLUMINA` and/or `NANOPORE`. Default: `["ILLUMINA"]`. |

The files are updated when the collector starts, after any scan that collects new runs, and when these settings
or the project ID translations change. They can also be written on demand, from runs that have already been collected:

```
export-budget-tracker -c config.json
export-budget-tracker -c config.json -o some/other/dir
```

How libraries are counted:

- Each run is counted once, using its latest demultiplexing that has any libraries.
- Project ID translations are applied at export time, so changes to the translation file also reach runs that were collected earlier.
- Libraries without a project ID are counted under `_NONE_`.
- `covid-19-wastewater_production` libraries whose IDs start with `YVR` are counted under `covid19-wastewater_production-yvr`.
- If a run is in both the collector's output and `legacy_counts_directory`, the collector's counts are used, unless it found
  no libraries. Any difference is logged as `budget_tracker_legacy_mismatch`.

Runs with no libraries (usually because no samplesheet was found) are logged as `budget_tracker_run_without_libraries`.

If instrument output is archived by year (e.g. `/path/to/archive/VH00123/26`), next year's directories can
be added to `run_parent_dirs` ahead of time. Directories that don't exist yet are ignored.
