# Running as a service

The repo includes a systemd user service file,
[`systemd/sequencing-runs-collector.service`](https://github.com/BCCDC-PHL/sequencing-runs-collector/blob/main/systemd/sequencing-runs-collector.service).
Check the paths in it, then install it:

```
mkdir -p ~/.config/systemd/user
cp systemd/sequencing-runs-collector.service ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable --now sequencing-runs-collector
```

For a user service to keep running after you log out, lingering must be enabled: `loginctl enable-linger`.

## Stopping

On `SIGTERM` (`systemctl --user stop`) or `SIGINT` (Ctrl-C), the collector finishes the current run and then exits.
A second signal stops it immediately.

Collecting FASTQ stats for a large run can take longer than the service file's `TimeoutStopSec`. If the collector is
killed partway through a run, nothing is lost: the partial output is discarded, and the run is collected again next time.

!!! warning "Keep `KillMode=mixed` in the service file"

    By default, systemd sends the stop signal to every process in the service. That would stop the processes that collect
    FASTQ stats, and the current run would fail instead of finishing.

## Logs

With `--log-file`, logs are appended to a file that's rotated at midnight, and kept for 90 days unless you set
`--log-retention-days`. Without it, they go to stderr. See [Logs](../reference/logs.md) for the format.
