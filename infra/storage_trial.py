"""Disposable Phase 03 loopback test. Never read cloud credentials or real cases."""

import hashlib
import json
import sys
from pathlib import Path

import boto3
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import ClientError


def clients(path):
    clients = {}
    for user in json.loads(path.read_bytes())["identities"] + [{"name": "anonymous"}]:
        credentials = user.get("credentials", [{}])[0]
        clients[user["name"]] = boto3.client(
            "s3",
            endpoint_url="http://127.0.0.1:8333",
            region_name="us-east-1",
            aws_access_key_id=credentials.get("accessKey", "unused"),
            aws_secret_access_key=credentials.get("secretKey", "unused"),
            config=Config(
                signature_version="s3v4" if credentials else UNSIGNED,
                s3={"addressing_style": "path"},
                proxies={},
                retries={"max_attempts": 0},
            ),
        )
    if set(clients) != {"worker", "release", "aggregate", "ingest", "anonymous"}:
        raise ValueError("Remove bootstrap identities first")
    return clients


def get(s, bucket, key):
    return s.get_object(Bucket=bucket, Key=key)["Body"].read()


def absent(s, bucket, key):
    try:
        get(s, bucket, key)
    except ClientError as exc:
        if exc.response["ResponseMetadata"]["HTTPStatusCode"] == 404:
            return True
        raise
    return False


def verified_put(s, bucket, key, data):
    if absent(s, bucket, key):
        s.put_object(Bucket=bucket, Key=key, Body=data, IfNoneMatch="*")
    if get(s, bucket, key) != data:
        raise ValueError("Immutable object mismatch")


def denied(call, **args):
    try:
        call(**args)
    except ClientError as exc:
        if exc.response["ResponseMetadata"]["HTTPStatusCode"] == 403:
            print("denied", call.__name__, args["Bucket"])
            return
        raise
    raise RuntimeError("Unexpected access grant")


def trial(stage, private, work):
    c = clients(private / "s3.json")
    inputs = work / "inputs"
    if stage == "stage":
        inputs.mkdir(parents=True)
    keys = []
    for i in range(1, 13):
        name = f"{i:02}.txt"
        data = (Path(__file__).parent.parent / "workflow/fixtures" / name).read_bytes()
        key = f"{hashlib.sha256(data).hexdigest()}/{name}"
        keys.append(key)
        if stage == "stage":
            verified_put(c["ingest"], "ks-raw", key, data)
        blob = get(c["worker"], "ks-raw", key)
        if blob != data:
            raise ValueError("Raw mismatch")
        if stage == "stage":
            (inputs / name).write_bytes(blob)
    print("raw verified", len(keys))
    if stage == "stage":
        denied(c["anonymous"].get_object, Bucket="ks-raw", Key=keys[0])
        denied(c["anonymous"].put_object, Bucket="ks-raw", Key="forbidden", Body=b"x")
        denied(c["worker"].put_object, Bucket="ks-releases", Key="forbidden", Body=b"x")
        return
    (manifest,) = work.glob("releases/*/release_manifest.json")
    info = json.loads(manifest.read_bytes())
    key = info["atlas_id"] + "/"
    blob = (manifest.parent / "atlas.npz").read_bytes()
    if hashlib.sha256(blob).hexdigest() != info["file_hashes"]["atlas.npz"]:
        raise ValueError("Corrupt candidate")
    marker = key + "release_manifest.json"
    publisher = c["release"]
    if stage == "interrupt":
        verified_put(c["worker"], "ks-staging", key + "atlas.npz", blob)
        if not absent(publisher, "ks-releases", marker):
            raise ValueError("Premature manifest")
        print("No manifest at injected interruption")
        return
    if stage != "recover":
        raise ValueError("Unknown stage")
    staged = get(c["aggregate"], "ks-staging", key + "atlas.npz")
    if staged != blob:
        raise ValueError("Staged mismatch")
    verified_put(c["aggregate"], "ks-derived", key + "atlas.npz", staged)
    payload = get(publisher, "ks-derived", key + "atlas.npz")
    if payload != blob or not absent(publisher, "ks-releases", marker):
        raise ValueError("Unsafe publication")
    verified_put(publisher, "ks-releases", key + "atlas.npz", payload)
    verified_put(publisher, "ks-releases", marker, manifest.read_bytes())
    print("recovered", info["logical_digest"])


if __name__ == "__main__":
    trial(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))
