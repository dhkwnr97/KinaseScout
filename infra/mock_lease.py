"""Offline lease state machine. Amounts are synthetic integer cents. No network path."""

import csv
import json
import sys
from pathlib import Path

SCENARIOS = ("normal", "lost_response", "oom", "local_exit", "upload_failure", "cancel")
PUBLIC = ("synthetic-fixture", "trial-spec")


def estimate(seconds, period, rate, extras):
    if (
        len(extras) != 4
        or any(type(x) is not int or x < 0 for x in (seconds, period, rate, *extras))
        or not period
    ):
        raise ValueError("Use nonnegative integer units and a positive billing period")
    return ((seconds + period - 1) // period) * rate + sum(extras)


def simulate(scenario, cap, permission, files=PUBLIC):
    if scenario not in SCENARIOS or tuple(files) != PUBLIC:
        raise ValueError("Unknown trial or transfer set")
    quote = estimate(61, 60, 10, [1, 2, 3, 4])
    if type(cap) is not int or cap < quote or permission is not True:
        return dict(created=0, state="HOLD")
    resources = {"shared": ("external", "protected")}
    original = dict(resources)
    tag = ("simulator", scenario)
    events = []

    def find():
        return [key for key, value in resources.items() if value == tag]

    def request():
        if not find():
            events.append("created")
            resources["sim-" + scenario] = tag
        return find()[0]

    resource = request()
    if scenario == "lost_response":
        events.append("reconcile")
        resource = request()
    elapsed = 0
    for elapsed in range(1, 62):
        if elapsed == 2 and scenario in {"cancel", "oom"}:
            events.append(scenario)
            break
        if elapsed == 40 and scenario in {"normal", "lost_response"}:
            events.append("received")
            break
        if elapsed == 61:
            events.append("provider_expiry")
    for key in find():
        del resources[key]
    return dict(
        lease_id=scenario,
        provider_resource_id=resource,
        owner=tag[0],
        task_key=scenario,
        expiry_utc="2000-01-01T00:01:01Z",
        max_cost=cap,
        state="terminated",
        last_seen=f"2000-01-01T00:{elapsed // 60:02}:{elapsed % 60:02}Z",
        cleanup_status="verified_simulation" if not find() else "pending",
        created=events.count("created"),
        remaining=find(),
        elapsed_s=elapsed,
        foreign_changes=int(any(resources.get(k) != v for k, v in original.items())),
        events=events,
    )


def run(out):
    out.mkdir(parents=True)
    rows = [simulate(case, 30, True) for case in SCENARIOS]
    with (out / "lease_ledger.csv").open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    with (out / "output_receipts.jsonl").open("x") as f:
        for row in rows:
            f.write(
                json.dumps(
                    dict(
                        scenario=row["lease_id"],
                        public_inputs=PUBLIC,
                        mock_output="received" in row["events"],
                        uploaded_bytes=0,
                    )
                )
                + "\n"
            )
    (out / "cost_actual.csv").write_text("mode,leases,usd\nmock,0,0\n")
    (out / "estimate.json").write_text(
        json.dumps(
            dict(
                authorized_usd=0,
                mode="simulation",
                seconds_including_overhead=61,
                period_s=60,
                synthetic_cents_per_period=10,
                extras=dict(storage=1, backup=2, network=3, ip=4),
                total_mock_cents=estimate(61, 60, 10, [1, 2, 3, 4]),
            )
        )
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
