"""Generate local-only credentials in a new private Linux directory."""

import json
import secrets
from base64 import urlsafe_b64encode
from pathlib import Path

ACTIONS = {
    "ingest": ["Read:ks-raw", "Write:ks-raw"],
    "worker": ["Read:ks-raw", "Write:ks-staging", "Read:ks-staging"],
    "aggregate": ["Read:ks-staging", "Read:ks-derived", "Write:ks-derived"],
    "release": ["Read:ks-derived", "Read:ks-releases", "Write:ks-releases"],
}


def provision(path):
    """Keep the parent private and allow read-only secret mounts across container UIDs."""
    path.mkdir(mode=0o700)
    users = [
        {
            "name": role,
            "credentials": [
                {"accessKey": secrets.token_hex(10), "secretKey": secrets.token_hex(20)}
            ],
            "actions": actions,
        }
        for role, actions in ACTIONS.items()
    ]
    password = secrets.token_hex(24)
    values = {
        "db_password": password,
        "database_uri": f"postgresql+psycopg2://airflow:{password}@postgres:5432/airflow",
        "jwt": secrets.token_hex(32),
        "fernet": urlsafe_b64encode(secrets.token_bytes(32)).decode(),
        "s3.json": json.dumps({"identities": users}),
    }
    for name, value in values.items():
        file = path / name
        file.write_text(value)
        file.chmod(0o444)
    (path / "queue").mkdir(mode=0o700)
    # The private 0700 parent protects the mount. Airflow uses container GID 0,
    # mapped to the host user's primary group in the rootless trial.
    (path / "queue").chmod(0o770)


if __name__ == "__main__":
    provision(Path(__file__).resolve().parent / "private")
