# Local Phase 03 service trial

Only synthetic fixtures are supported. The default configuration starts with the DAG paused. Phase 06 receives no credentials or network. The service trial used a disposable rootless Docker engine inside WSL2.

## Reproduce without starting a service

From the repository root in Linux or WSL2, use the Python 3.12 environment pinned by [the workflow lock](../workflow/uv.lock), including Snakemake on PATH. Airflow stays in a separate image. Use a local Linux temporary directory with hard links and SQLite locking.

```sh
docker compose -f infra/compose/compose.yaml --profile storage --profile scheduler config -q
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
KS_TEST_CPU=1 taskset -c 0 python -B -m unittest discover -s infra/tests -v
```

The CPU test submits the same fixture twice, runs one physical job, checks all fixture statuses and reports the logical digest, file hash and ledger. The optional Airflow test requires the pinned Airflow environment. The credential test uses a disposable directory and never logs keys.

## Queue protocol

[The weekly DAG](dags/weekly_atlas.py) checks one pending snapshot per run. Both manual and scheduled triggers follow the same path. The first unverified entry in append-only changes.json blocks later entries until reconciliation. Each source hash names an immutable local input. The recipe binds the Phase 01 workflow, mapping policy, no-fold and no-seed declarations, lock, Python version, queue, worker and fixture expectations. The batch ID excludes trigger time. A single SQLite transaction inserts a unique run_ledger request. A conditional state transition gives one worker permission to run.

The [worker](worker.py) accepts one fresh synthetic fixture per queue. It runs outside Airflow and has no S3 client. In an isolated integration trial, stage once with `python -m infra.worker stage infra/compose/private/queue`. After the DAG submits a request, the native worker consumes it with `python -m infra.worker run infra/compose/private/queue`. The queue must be local to both processes. The task message contains only a batch ID, local URI and hashes. A quality task polls the audit receipt. The final task verifies input and output bytes and links a local candidate manifest before advancing the ledger. No publishing step exists.

If the worker disappears after claiming a job, inspect the workspace and reconcile the receipt before continuing. The test injects a worker exit, then supplies the recovered output. Blind resubmission is disabled. A missing receipt prevents advancement. A failed candidate leaves the previous verified candidate in place. The HTTP retry helper is independently simulated for future reads. The current feed never issues network requests. Neither the local hard-link protocol nor the mock responses demonstrate S3 behavior.

## Disposable service trial

Use a private WSL2 Linux filesystem with POSIX permissions. In rootless Docker, use the default Airflow UID and container group 0. The host user owns the 0700 private parent. Only the queue subdirectory is group-writable. Run `python -m infra.compose.provision` once on a new directory. Its secret files must never leave that directory. Provision the four empty buckets separately in the isolated engine, removing any temporary setup identity before testing. No bootstrap administrator is embedded.

| Role | Reads | Writes |
|---|---|---|
| ingest | ks-raw | ks-raw |
| worker | ks-raw, ks-staging | ks-staging |
| aggregate | ks-staging, ks-derived | ks-derived |
| release | ks-derived, ks-releases | ks-releases |
| anonymous, scheduler, Phase 06 | none | none |

The storage profile publishes only loopback TCP 8333 on a bridge. An internal-only bridge did not forward the port under rootless Docker 28.1.1. The scheduler uses an internal network with no published ports. Four collections exhausted the initial 16 volume slots. The trial uses 32 slots with a 64 MB growth threshold for small fixtures. Bucket write access alone does not establish immutability.

Run the following in a disposable copy on WSL2 with the project root as the current directory. Use Docker Compose with `--profile storage --profile scheduler`. Run only on a dedicated engine with private volumes and local test credentials. After bootstrap and storage restart, use boto3 1.45.3 in a separate Python environment. With `work` pointing to a fresh private directory, call `python infra/storage_trial.py stage infra/compose/private "$work"`, build the downloaded inputs there with the [Phase 01 command](../workflow/README.md), then call the same script with `interrupt`. Restart SeaweedFS on the same volume, then use `recover`. Compare the release manifest with the file-only build. This is a controlled interruption after writing the shard. It does not emulate a lost device.

For a live scheduler check, start PostgreSQL, migration, API, scheduler and DAG processor using the scheduler profile. Stage a fresh queue with the native worker as above. Enable the DAG only inside the trial, trigger once while a scheduled run is active and consume the queued batch with the worker. Verify the candidate, SQLite state, job count and task states. Pause or remove the trial services. Never remove shared volumes. The live trial used a manual permission repair before retrying the SQLite submission. The regression test now checks queue and database modes. The S3 roundtrip and scheduled local worker use separate paths.

The configuration follows the [SeaweedFS server flags](https://github.com/seaweedfs/seaweedfs/blob/4.17/weed/command/server.go), [S3 identity examples](https://github.com/seaweedfs/seaweedfs/blob/4.17/weed/command/s3.go), [Airflow configuration](https://airflow.apache.org/docs/apache-airflow/3.1.6/configurations-ref.html) and [Compose resolver](https://docs.docker.com/reference/cli/docker/compose/config/).
