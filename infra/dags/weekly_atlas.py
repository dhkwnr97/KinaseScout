"""Paused by default. Local fixture candidates only. No publication task."""

from datetime import UTC, datetime, timedelta
from pathlib import Path

import atlas_queue
from airflow.exceptions import AirflowFailException, AirflowSkipException
from airflow.sdk import dag, task

QUEUE = Path("/opt/airflow/queue")


@dag(
    dag_id="kinasescout_weekly_atlas",
    start_date=datetime(2026, 1, 1, tzinfo=UTC),
    schedule="@weekly",
    catchup=False,
    max_active_runs=1,
)
def build():
    @task
    def changes():
        event = atlas_queue.discover(QUEUE)
        if event is None:
            raise AirflowSkipException("No unprocessed input")
        return event

    @task
    def snapshot(event):
        return atlas_queue.freeze(QUEUE, event)

    @task(retries=2, retry_delay=timedelta(minutes=1))
    def snakemake_request(event):
        return atlas_queue.submit(QUEUE, event)

    @task(retries=30, retry_delay=timedelta(minutes=1))
    def quality(event):
        try:
            return atlas_queue.audit(QUEUE, event)
        except (ValueError, KeyError, PermissionError) as exc:
            raise AirflowFailException("Invalid or inaccessible worker output") from exc

    @task
    def candidate(event):
        atlas_queue.candidate(QUEUE, event)

    candidate(quality(snakemake_request(snapshot(changes()))))


weekly_atlas = build()
