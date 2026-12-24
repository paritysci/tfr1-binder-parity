"""Shared Parity Compute helper for rewritten TfR1 model-runner drivers.

Supports:
- Automatic loading of PARITY_API_KEY / PARITY_COMPUTE_URL / PARITY_BASE_URL from env or repo .env
- SHA-256 cached artifact uploads (`.parity_upload_cache.json`) -> `parity://uploads/...` URIs
- `--dry-run` / `DRY_RUN=1` payload inspection ($0 spent, no API call)
- Single-job & homogeneous batch submission with optional `max_budget_usd` cap
- Artifact download from signed URLs or inline `data_b64`
"""
from __future__ import annotations

import base64
import hashlib
import json
import os
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
UPLOAD_CACHE_FILE = REPO_ROOT / ".parity_upload_cache.json"


def load_dotenv_if_present(env_path: Path | None = None) -> None:
    path = env_path or (REPO_ROOT / ".env")
    if not path.is_file():
        return
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        key = k.strip()
        val = v.strip().strip('"').strip("'")
        if key and key not in os.environ:
            os.environ[key] = val


def is_dry_run(flag: bool = False) -> bool:
    return bool(flag or os.environ.get("DRY_RUN", "").strip() in ("1", "true", "TRUE", "yes"))


def get_base_url(base_url: str | None = None) -> str:
    load_dotenv_if_present()
    raw = (
        base_url
        or os.environ.get("PARITY_COMPUTE_URL")
        or os.environ.get("PARITY_BASE_URL")
        or "https://compute.paritysci.com"
    )
    return raw.strip().rstrip("/")


def get_max_budget_usd(override: float | None = None) -> float | None:
    if override is not None:
        return override
    load_dotenv_if_present()
    raw = os.environ.get("PARITY_MAX_BUDGET_USD", "").strip()
    if not raw:
        return None
    try:
        return float(raw)
    except ValueError:
        return None


def make_client(api_key: str | None = None, base_url: str | None = None, timeout: float = 120.0):
    from parity_cli.client import ParityComputeClient

    load_dotenv_if_present()
    resolved_url = get_base_url(base_url)
    return ParityComputeClient(api_key=api_key, base_url=resolved_url, timeout=timeout)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def upload_structure_cached(
    path: str | Path,
    *,
    client: Any | None = None,
    dry_run: bool = False,
    base_url: str | None = None,
) -> str:
    """Return a `parity://uploads/...` URI for a local file (cached by SHA-256 + base_url)."""
    p = Path(path).resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Structure file not found: {p}")
    digest = _sha256_file(p)
    resolved_url = get_base_url(base_url)
    cache_key = f"{resolved_url}::{digest}"

    if dry_run:
        return f"parity://uploads/dryrun_{digest[:12]}{p.suffix or '.pdb'}"

    cache: dict[str, str] = {}
    if UPLOAD_CACHE_FILE.is_file():
        try:
            cache = json.loads(UPLOAD_CACHE_FILE.read_text(encoding="utf-8"))
        except (ValueError, OSError):
            cache = {}
    if cache_key in cache:
        return cache[cache_key]

    owns = client is None
    cli = client or make_client(base_url=resolved_url)
    try:
        resp = cli.upload_artifact(p)
        uri = str(resp["uri"])
    finally:
        if owns:
            cli.close()

    cache[cache_key] = uri
    try:
        UPLOAD_CACHE_FILE.write_text(json.dumps(cache, indent=2, sort_keys=True), encoding="utf-8")
    except OSError:
        pass
    return uri


def structure_ref(
    target: str | Path,
    *,
    chains: list[str] | None = None,
    client: Any | None = None,
    dry_run: bool = False,
    base_url: str | None = None,
) -> dict[str, Any]:
    """Build a canonical StructureInputSchema URI reference object."""
    s = str(target)
    if s.startswith("parity://"):
        ref: dict[str, Any] = {"uri": s}
    else:
        uri = upload_structure_cached(s, client=client, dry_run=dry_run, base_url=base_url)
        ref = {"uri": uri}
    if chains:
        ref["chains"] = chains
    return ref


def download_job_artifacts(job: dict[str, Any], out_dir: str | Path) -> list[Path]:
    """Download all artifacts from a job dict (supports signed URL and inline data_b64)."""
    import httpx

    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []
    for art in job.get("artifacts") or []:
        name = Path(str(art.get("name") or "artifact.bin")).name
        target = dest / name
        if art.get("data_b64"):
            target.write_bytes(base64.b64decode(art["data_b64"]))
            saved.append(target)
        elif art.get("url"):
            with httpx.Client(follow_redirects=True, timeout=120.0) as hc:
                r = hc.get(str(art["url"]))
                r.raise_for_status()
                target.write_bytes(r.content)
            saved.append(target)
    return saved


def submit_and_wait(
    *,
    model: str,
    input_data: dict[str, Any],
    model_options: dict[str, Any] | None = None,
    dry_run: bool = False,
    base_url: str | None = None,
    api_key: str | None = None,
    timeout: float = 1800.0,
) -> dict[str, Any]:
    if is_dry_run(dry_run):
        payload = {"model": model, "input": input_data, "model_options": model_options or {}}
        print(json.dumps({"dry_run": True, **payload}, indent=2))
        return {"status": "dry_run", "payload": payload, "output": {}, "artifacts": []}

    cli = make_client(api_key=api_key, base_url=base_url, timeout=120.0)
    try:
        res = cli.submit_job(model=model, input_data=input_data, model_options=model_options or {}, wait=True)
        if res.get("status") not in ("succeeded", "failed", "canceled", "cancelled"):
            res = cli.wait_for_job(str(res["job_id"]), timeout=timeout)
        if res.get("status") != "succeeded":
            err = res.get("error") or {}
            raise RuntimeError(f"Parity job {res.get('job_id')} ({model}) {res.get('status')}: {err}")
        return res
    finally:
        cli.close()


def submit_batch_and_wait(
    *,
    model: str,
    items: list[dict[str, Any]],
    defaults: dict[str, Any] | None = None,
    max_budget_usd: float | None = None,
    concurrency: int | None = None,
    dry_run: bool = False,
    base_url: str | None = None,
    api_key: str | None = None,
    timeout: float = 3600.0,
) -> tuple[dict[str, Any], dict[str, Any]]:
    budget = get_max_budget_usd(max_budget_usd)
    if is_dry_run(dry_run):
        payload = {
            "model": model,
            "defaults": defaults or {},
            "items": items,
            "max_budget_usd": budget,
        }
        print(json.dumps({"dry_run": True, "batch": payload}, indent=2))
        return (
            {"status": "dry_run", "batch_id": "dryrun"},
            {"items": []},
        )

    cli = make_client(api_key=api_key, base_url=base_url, timeout=120.0)
    try:
        sub = cli.submit_batch(
            model=model,
            items=items,
            defaults=defaults,
            max_budget_usd=budget,
            concurrency=concurrency,
        )
        batch_id = str(sub["batch_id"])
        final = cli.wait_for_batch(batch_id, timeout=timeout)
        detail = cli.get_batch(batch_id, include_items=True, limit=max(100, len(items)))
        return final, detail
    finally:
        cli.close()
