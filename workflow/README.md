# Offline atlas fixture

Phase 01 exercises file handling on twelve synthetic responses. Distances are Euclidean distances between two invented points in angstroms. The fixture has no biological interpretation. Never place user cases in the working tree.

## Reproduce on Linux x86-64

Run from the repository root in Bash with uv installed. The workflow has a separate Python 3.12 lock. Use two available logical CPUs and a fresh local directory on the same filesystem for staging and final files.

~~~bash
root="$PWD"
export UV_PROJECT_ENVIRONMENT="$(mktemp -d)/venv"
uv sync --project workflow --locked
export PATH="$UV_PROJECT_ENVIRONMENT/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
work="$(mktemp -d)"
mkdir "$work/inputs"
cp workflow/fixtures/*.txt "$work/inputs/"
(
  cd "$work"
  taskset -c 0,1 snakemake --snakefile "$root/workflow/Snakefile" --profile "$root/profiles/local"
)
export KS_EVIDENCE="$(mktemp -d)"
taskset -c 0,1 pytest -q workflow/tests
~~~

Reissue the same Snakemake command in the same work directory for an incremental build or recovery. Change only files in the disposable inputs directory. The fixture loader rejects an altered content-addressed raw file. A clean rebuild in a new directory is the recovery path for corrupted storage. The profile permits two concurrent single-threaded jobs and 8192 MB of scheduled memory. DuckDB uses one thread per connection with a 256 MB memory setting. The workflow has no GPU or service requirement.

## Inspect a build

- The working directory name identifies a local run. Each raw response is stored under its own SHA-256 in `snapshots/{hash}/raw/`. The collection manifest in `snapshots/{collection}/snapshot_manifest.json` maps all twelve input IDs to hashes.
- Each feature task key covers the input ID, raw hash, workflow sources, profile, lock, Python version and fixed mapping contract. No fold or seed applies. A worker writes its Parquet file to a temporary sibling before rename. Each attempt receives a distinct receipt.
- A single validation process aggregates shards, checks the synthetic target catalog (integer IDs 1 through 12), and writes accounting, quarantine, attempt and commit tables to `staging/{run}/{atlas}/`. The missing fraction uses the distinct mapped targets as denominator. Duplicate responses are retained for accounting.
- For the synthetic fixture, use `kinasescout.atlas.read_release(folder, manifest_sha256=trusted_digest, atlas_id=expected_id, reference_hash=expected_reference)` with values pinned outside the release directory. It verifies the manifest, source scope, target order, reference, payload digest and size before returning arrays. Use `read_atlas` only with trusted files. The arrays contain ascending target IDs and distances. A missing structure retains its target with NaN. A shard digest covers its original row. The release logical digest covers all rows in input order after duplicate classification.
- In the test evidence directory, `workflow.dot` records the DAG. `resource_usage.csv` reports per-invocation elapsed time, peak summed process-tree RSS sampled about every 20 ms and net allocated file blocks in the work directory. Shared pages may be counted more than once and brief peaks can be missed. Inputs and the virtual environment are excluded from the disk delta. Cold builds use independent output roots and can share OS caches.
- A failed write is injected in one worker via the Linux file-size limit and SIGXFSZ. Logs for this case, schema, altered raw, invalid unit and repeated target tests intentionally show failures. The test suite checks that no candidate is published for invalid data.

Synthetic results support local software checks only. No model, probability, recommendation or external source is changed by this workflow.
