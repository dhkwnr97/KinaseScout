rule fetch:
    input:
        lambda w: source(w.item)
    output:
        "snapshots/{sha}/raw/{item}.txt"
    shell:
        "python {WORKER:q} fetch {wildcards.sha:q} {input:q} {output:q}"


rule normalize:
    input:
        lambda w: raw(KEYS[w.key])
    output:
        STAGE + "/{key}/normalized.json"
    shell:
        "python {WORKER:q} normalize {input:q} {output:q}"


rule map:
    input:
        STAGE + "/{key}/normalized.json"
    output:
        STAGE + "/{key}/mapped.json"
    shell:
        "python {WORKER:q} map {input:q} {output:q}"


rule features:
    input:
        STAGE + "/{key}/mapped.json"
    output:
        shard="derived/{key}/features.parquet",
        receipts="derived/{key}/attempts.json",
    params:
        item=lambda w: KEYS[w.key]
    shell:
        "python {WORKER:q} attempt {params.item:q} {input:q} {output.shard:q}"


rule validate:
    input:
        shards=expand("derived/{key}/features.parquet", key=list(KEYS)),
        receipts=expand("derived/{key}/attempts.json", key=list(KEYS)),
        sources=[raw(item) for item in ITEMS],
    output:
        rows=AUDIT + "/validated.json",
        quarantine=AUDIT + "/quarantine.parquet",
        attempts=AUDIT + "/task_attempts.parquet",
        commits=AUDIT + "/committed_outputs.parquet",
        manifest=f"snapshots/{SNAPSHOT}/snapshot_manifest.json"
    resources:
        mem_mb=1024
    shell:
        "python {WORKER:q} validate {output.rows:q} {output.manifest:q} {input.shards:q}"


rule pack:
    input:
        rows=rules.validate.output.rows,
        manifest=rules.validate.output.manifest
    output:
        arrays=RELEASE + "/atlas.npz",
        manifest=RELEASE + "/release_manifest.json"
    shell:
        "python {WORKER:q} pack {input.rows:q} {input.manifest:q} {output.arrays:q}"
