# Copyright (c) 2026 Alberto Pessoa
# MIT License - see LICENSE in this directory.

"""BioMart data processing utilities.
~~~
BioMart query + cache management. DataFrame validation + HGNC mapping.
Exon sorting + numbering. JSON conversion + export.

Also hosts the robustness layer: atomic IO, run lock, stage accounting,
BioMart query timeout/retry wrapper, sanity gates, dated-only publishing with
retention, and the run manifest. All of this lives here by design: the
`apybiomart` fork stays minimal and is only wrapped, never edited.
"""
import contextlib
import fcntl
import os
import tempfile
import time
from datetime import datetime
from pathlib import Path

import json
import re

import numpy as np
import pandas as pd

from log import shared_log
from hgnc import hgnc_mapper

# HGNC mapper setup
hm = hgnc_mapper.HGNCMapper()

refseq_accession = hm.get_column_as_dict("refseq_accession")
refseq_to_hgnc = {r: k for k, v in refseq_accession.items() for r in v if r and r.strip() != ''}

mane_accession = hm.get_column_as_dict("mane_select")
mane_to_hgnc = {r: k for k, v in mane_accession.items() for r in v if r and r.strip() != '' and r.startswith("NM_")}
mane_to_hgnc = {r.split('.')[0]: k for r, k in mane_to_hgnc.items()}

# Update refseq_to_hgnc with mane_to_hgnc, giving precedence to MANE Select mappings
refseq_to_hgnc.update({k: v for k, v in mane_to_hgnc.items() if v is not None})


# ============================================================================
# Robustness layer
# ============================================================================

# Every runtime artifact lives under <repo>/data: the published datasets, the
# stage cache, the debug tree and the logs. Each root can be overridden with an
# environment variable when a deployment mounts them elsewhere.
PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("BIOMART_DATA_DIR", PROJECT_ROOT.parent / "data" / "biomart"))
CACHE_ROOT = Path(os.environ.get("BIOMART_CACHE_DIR", DATA_DIR / "cache"))
DEBUG_DIR = CACHE_ROOT / "debug"
LOG_DIR = Path(os.environ.get("BIOMART_LOG_DIR", DATA_DIR / "logs"))

# Retention: keep the newest N of each dataset family and the newest N log files.
# Retention runs only after a new dataset has been built and published.
MAX_DATASETS = 5
MAX_LOGS = 5

# Per-request BioMart timeout, retry count and backoff base (seconds).
# The clinical HG38 exon query is the slow one: it returns ~0.5M exon rows per
# chromosome, so a 5-chromosome chunk needs several minutes. The timeout is a
# hang guard, not a performance target, so it is generous.
QUERY_TIMEOUT = 900
QUERY_RETRIES = 3
QUERY_BACKOFF = 5

# Minimum spacing between BioMart requests. The GRCh37 endpoint throttles bursts:
# rapid back-to-back queries are answered with a short stub payload instead of
# data. A small pause between requests keeps the responses real.
QUERY_PAUSE = 8

# Time of the last BioMart request, used to enforce QUERY_PAUSE globally.
_LAST_REQUEST = [0.0]


def _throttle():
    """Sleep so that BioMart requests stay QUERY_PAUSE apart.

    Returns:
        None.
    """
    elapsed = time.time() - _LAST_REQUEST[0]
    if elapsed < QUERY_PAUSE:
        time.sleep(QUERY_PAUSE - elapsed)
    _LAST_REQUEST[0] = time.time()

# Minimum gene counts for a dataset to be considered plausible.
MIN_GENES_CLINICAL = 100
MIN_GENES_MANE = 1000

# Pointer file written into data/ on a successful publish.
MANIFEST_NAME = "manifest.json"
LOCK_NAME = ".biomart.lock"

# Dataset outcome markers (plain strings, no Enum needed).
STATUS_OK = "ok"
STATUS_FAILED = "failed"


def dataset_record(prefix, genome, **extra):
    """Build the dict describing one publishable dataset file.

    Args:
        prefix: Filename prefix ('' for merged, 'mane', 'clinical').
        genome: 'hg38' or 'hg19'.
        **extra: Optional overrides (path, genes, status, stage_state, error).

    Returns:
        dict: Mutable record updated in place by generate_json().
    """
    record = {
        "prefix": prefix,
        "genome": genome,
        "name": f"{prefix}{genome}.json" if prefix else f"{genome}.json",
        "path": None,
        "genes": 0,
        "status": STATUS_OK,
        "stage_state": {},
        "error": None,
    }
    record.update(extra)
    return record


def query_with_retries(query_func, attempts=3, backoff=QUERY_BACKOFF):
    """Run a BioMart query, retrying transient failures.

    BioMart endpoints intermittently error or return unusable payloads. A single
    failed attempt must not drop the slice permanently, so the query is retried
    with backoff before being given up on.

    Args:
        query_func: Zero-argument callable performing the BioMart query.
        attempts: Number of attempts before giving up.
        backoff: Base backoff between attempts, in seconds.

    Returns:
        The query result.

    Raises:
        Exception: The last error, if every attempt failed.
    """
    last_error = None
    for attempt in range(1, attempts + 1):
        try:
            _throttle()
            return query_with_timeout(query_func)
        except Exception as exc:  # noqa: BLE001 - retried, then re-raised
            last_error = exc
            if attempt < attempts:
                shared_log.logger.warning(
                    f"BioMart query attempt {attempt}/{attempts} failed ({exc}); retrying."
                )
                time.sleep(backoff * attempt)
    raise last_error if last_error is not None else RuntimeError("BioMart query failed")


def missing_chromosomes(obtained, requested):
    """Return the requested chromosomes that are absent from the result.

    Used as a completeness gate: a per-chromosome fetch that dropped slices must
    not be accepted as a whole-genome dataset.

    Args:
        obtained: Chromosome values present in the fetched data (any type).
        requested: Chromosomes that were asked for.

    Returns:
        list[str]: Requested chromosomes with no data, sorted.
    """
    seen = {str(value).strip() for value in obtained}
    return sorted(
        (c for c in requested if str(c).strip() not in seen),
        key=lambda c: (len(str(c)), str(c)),
    )


def stage_record(name, state, cache_path=None, cache_age_days=None, rows=None, error=None):
    """Build the dict describing the resolution of one BioMart stage.

    Args:
        name: Stage label (e.g. 'mane/01_refseq_select').
        state: 'fresh', 'stale' or 'missing'.
        cache_path: Cache file backing the stage, if any.
        cache_age_days: Age of the cache file in days, if known.
        rows: Row count served, if known.
        error: Failure reason when state is 'missing'.

    Returns:
        dict: JSON-safe stage record (absolute paths trimmed to basenames).
    """
    return {
        "state": state,
        "cache": Path(cache_path).name if cache_path else None,
        "cache_age_days": round(cache_age_days, 2) if cache_age_days is not None else None,
        "rows": rows,
        "error": error,
    }


# Module-level stage resolution registry. load_or_query records here; builders
# read it to annotate outputs. Values are stage_record() dicts.
STAGE_STATE = {}


def stage_states_map(stage_state=None):
    """Reduce a stage registry to a plain {stage: state-string} mapping.

    Args:
        stage_state: Registry dict (defaults to the module-level STAGE_STATE).

    Returns:
        dict: Mapping of stage name to 'fresh'/'stale'/'missing'.
    """
    source = STAGE_STATE if stage_state is None else stage_state
    return {k: (v.get("state") if isinstance(v, dict) else v) for k, v in source.items()}


def stages_available(stage_names, stage_state=None):
    """Check that every required stage resolved to usable data, logging failures.

    A stage is unusable when it resolved to 'missing' (no live data and no
    usable cache) or was never queried at all. Every unusable stage is named in
    the log so the cause is visible without reading the manifest.

    Args:
        stage_names: Iterable of stage labels that must be present.
        stage_state: Registry dict (defaults to the module-level STAGE_STATE).

    Returns:
        bool: True when every required stage is fresh or stale, False otherwise.
    """
    registry = STAGE_STATE if stage_state is None else stage_state
    unavailable = []
    for name in stage_names:
        record = registry.get(name)
        state = record.get("state") if isinstance(record, dict) else record
        if state != "fresh" and state != "stale":
            detail = record.get("error") if isinstance(record, dict) else None
            unavailable.append(f"{name} ({detail or 'not resolved'})")
    if unavailable:
        shared_log.logger.error(
            "Required stage(s) unavailable, no live data and no usable cache: "
            + "; ".join(unavailable)
        )
        return False
    return True


# --- Atomic IO -------------------------------------------------------------

def atomic_write_bytes(path, data):
    """Write bytes to path atomically (temp file in same dir, then replace).

    Args:
        path: Destination file path.
        data: Bytes to write.

    Returns:
        None.
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=target.parent, prefix=".tmp-", suffix=target.name)
    tmp_path = Path(tmp)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        tmp_path.replace(target)
    except BaseException:
        with contextlib.suppress(OSError):
            tmp_path.unlink()
        raise


def atomic_dataframe_to_csv(df, path, sep="\t"):
    """Write a DataFrame to CSV atomically.

    Args:
        df: DataFrame to persist.
        path: Destination file path.
        sep: Field separator (default: tab).

    Returns:
        None.
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=target.parent, prefix=".tmp-", suffix=target.name)
    os.close(fd)
    tmp_path = Path(tmp)
    try:
        df.to_csv(tmp_path, sep=sep, index=False)
        tmp_path.replace(target)
    except BaseException:
        with contextlib.suppress(OSError):
            tmp_path.unlink()
        raise


# --- Run lock --------------------------------------------------------------

@contextlib.contextmanager
def run_lock(lock_path):
    """Exclusive non-blocking lock so overlapping runs abort fast.

    Args:
        lock_path: Path to the lock file.

    Yields:
        None.

    Raises:
        RuntimeError: If another run already holds the lock.
    """
    directory = Path(lock_path)
    directory.parent.mkdir(parents=True, exist_ok=True)
    handle = directory.open("w")
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError as exc:
        handle.close()
        raise RuntimeError(f"Another biomart run already holds the lock: {lock_path}") from exc
    try:
        handle.write(str(os.getpid()))
        handle.flush()
        yield
    finally:
        with contextlib.suppress(Exception):
            fcntl.flock(handle, fcntl.LOCK_UN)
        handle.close()


# --- BioMart query wrapper (around the frozen fork) ------------------------

def domain_is_healthy(domain, timeout=30):
    """Check whether a BioMart domain serves the mart registry.

    The `useast` and `asia` aliases currently resolve to the same host as `www`
    but answer with an HTTP 503 HTML error page. The fork's query does not check
    the HTTP status, so such a page is fed to the CSV parser and surfaces as a
    confusing pandas tokenizing error. Probing the registry first lets a dead
    mirror be skipped with an accurate message.

    Args:
        domain: Ensembl domain name (e.g. 'www', 'grch37').
        timeout: Probe timeout in seconds.

    Returns:
        tuple: (healthy, detail) where healthy is bool and detail describes why.
    """
    import requests

    url = f"http://{domain}.ensembl.org/biomart/martservice"
    try:
        response = requests.get(url, params={"type": "registry"}, timeout=timeout)
    except Exception as exc:  # noqa: BLE001 - any failure means unusable
        return False, f"unreachable ({exc})"

    if response.status_code != 200:
        return False, f"HTTP {response.status_code}"
    if "<MartRegistry" not in response.text[:2000]:
        return False, "registry endpoint did not return a mart registry"
    return True, "ok"


def query_domain(domain, query_func, timeout=QUERY_TIMEOUT, attempts=2):
    """Run a query against one domain, retrying while the payload is invalid.

    A dead mirror is detected up front by domain_is_healthy so the caller gets an
    explicit reason rather than a pandas parse error, and a live domain that
    returns a truncated payload is retried.

    Args:
        domain: Ensembl domain name.
        query_func: Zero-argument callable performing the BioMart query.
        timeout: Per-attempt wall-clock limit in seconds.
        attempts: Number of attempts before giving up.

    Returns:
        tuple: (result, error) with exactly one of the two set.
    """
    healthy, detail = domain_is_healthy(domain)
    if not healthy:
        return None, f"domain '{domain}' unavailable: {detail}"

    last_error = None
    for attempt in range(1, attempts + 1):
        try:
            return query_with_timeout(query_func, timeout=timeout), None
        except Exception as exc:  # noqa: BLE001 - retried, then reported
            last_error = exc
            if attempt < attempts:
                shared_log.logger.warning(
                    f"Domain {domain} attempt {attempt}/{attempts} failed: {last_error}"
                )
    return None, f"domain '{domain}' failed: {last_error}"


def query_with_timeout(query_func, timeout=QUERY_TIMEOUT, retries=QUERY_RETRIES, backoff=QUERY_BACKOFF):
    """Run a BioMart query with a hard wall-clock timeout and bounded retries.

    The fork exposes no timeout, so each attempt runs in a worker thread and is
    abandoned if it exceeds `timeout`. Wrap-only: `apybiomart` is not modified.

    Args:
        query_func: Zero-argument callable performing the BioMart query.
        timeout: Per-attempt wall-clock limit in seconds.
        retries: Number of attempts before giving up.
        backoff: Base backoff between attempts, in seconds.

    Returns:
        The query result (typically a DataFrame).

    Raises:
        TimeoutError: If every attempt exceeds the timeout.
        Exception: The last query error if all attempts fail.
    """
    last_error = None
    for attempt in range(1, retries + 1):
        try:
            return _call_with_watchdog(query_func, timeout)
        except TimeoutError as exc:
            last_error = exc
            shared_log.logger.warning(
                f"BioMart query attempt {attempt}/{retries} timed out after {timeout}s."
            )
        except Exception as exc:  # noqa: BLE001 - retried, then re-raised
            last_error = exc
            shared_log.logger.warning(
                f"BioMart query attempt {attempt}/{retries} failed: {exc}"
            )
        if attempt < retries:
            time.sleep(backoff * attempt)
    if isinstance(last_error, TimeoutError):
        raise last_error
    raise last_error if last_error is not None else RuntimeError("BioMart query failed")


def _call_with_watchdog(func, timeout):
    """Execute func in a daemon thread, abandoning it if it exceeds timeout.

    Args:
        func: Zero-argument callable.
        timeout: Wall-clock limit in seconds.

    Returns:
        The callable's return value.

    Raises:
        TimeoutError: If the callable does not finish in time.
        Exception: Whatever the callable raised.
    """
    import threading

    box = {}

    def _worker():
        try:
            box["result"] = func()
        except BaseException as exc:  # noqa: BLE001 - relayed to caller
            box["error"] = exc

    thread = threading.Thread(target=_worker, daemon=True)
    thread.start()
    thread.join(timeout)
    if thread.is_alive():
        raise TimeoutError(f"query exceeded {timeout}s")
    if "error" in box:
        raise box["error"]
    return box.get("result")


# --- Run manifest ----------------------------------------------------------

def write_manifest(manifest, path):
    """Atomically write the run manifest into the output directory.

    Args:
        manifest: JSON-serializable manifest payload.
        path: Output directory.

    Returns:
        pathlib.Path: Path of the written manifest file.
    """
    directory = Path(path)
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / MANIFEST_NAME
    try:
        atomic_write_bytes(target, json.dumps(manifest, indent=2).encode("utf-8"))
    except OSError as exc:
        # Never let a manifest failure mask the build result already collected.
        shared_log.logger.error(f"Failed to write manifest {target}: {exc}")
        return None
    shared_log.logger.info(f"Manifest written to {target} (status: {manifest.get('status')}).")
    return target


def write_debug_tsv(df, filename, cache_dir, sep="\t"):
    """Write a step's intermediate DataFrame to the debug tree, atomically.

    Debug output lives in a `debug` tree beside the stage cache (never inside it),
    grouped by branch. The filename carries the step number, so the layout is
    `debug/<branch>/<step>_<name>.tsv` with no redundant per-step directory.

    Args:
        df: DataFrame to persist.
        filename: Filename carrying the step number (e.g. '09_hg38_final.tsv').
        cache_dir: Stage cache directory; the debug root is its sibling `debug`,
            and its own name is the branch (e.g. `cache/mane` -> `debug/mane`).
        sep: Field separator (default: tab).

    Returns:
        pathlib.Path: Path of the written file.
    """
    cache_dir = Path(cache_dir)
    target = cache_dir.parent / "debug" / cache_dir.name / filename
    atomic_dataframe_to_csv(df, target, sep=sep)
    shared_log.logger.debug(f"Debug output written to {target}")
    return target


def prune_datasets(path=DATA_DIR, keep=MAX_DATASETS):
    """Keep only the newest `keep` dated datasets of each family.

    A family is every dated file sharing the same dataset name, e.g.
    `mane_hg38_2026-10-12.json` and `mane_hg38_2026-10-05.json`. Older datasets
    are deleted; there is no age limit, only a count. Retention is destructive
    and is therefore only called after a new dataset has been built and
    published.

    Args:
        path: Directory holding the published datasets.
        keep: Number of newest datasets to retain per family.

    Returns:
        list[pathlib.Path]: Paths of the deleted files.
    """
    directory = Path(path)
    pattern = re.compile(r"^(?P<family>[A-Za-z0-9_]+)_(?P<date>\d{4}-\d{2}-\d{2})\.json$")

    try:
        entries = [entry.name for entry in directory.iterdir()]
    except OSError:
        return []

    families = {}
    for name in entries:
        match = pattern.match(name)
        if match:
            families.setdefault(match.group("family"), []).append(
                (match.group("date"), directory / name)
            )

    deleted = []
    for family, files in families.items():
        if len(files) <= keep:
            continue
        files.sort(key=lambda item: item[0])
        for _, file_path in files[:-keep]:
            try:
                file_path.unlink()
                deleted.append(file_path)
            except OSError as exc:
                shared_log.logger.warning(f"Could not prune {file_path}: {exc}")
        if len(files) > keep:
            shared_log.logger.info(
                f"Retention: {family} — kept newest {keep}, removed {len(files) - keep} older dataset(s)."
            )
    return deleted


def prune_logs(path=LOG_DIR, keep=MAX_LOGS):
    """Keep only the newest `keep` log files.

    Log filenames end with an ISO date suffix, e.g. `full_hg38_2026-10-12.log`,
    which is what retention sorts on. There is no age limit, only a count, and
    retention only runs after a dataset has been built.

    Args:
        path: Directory holding log files.
        keep: Number of newest log files to retain.

    Returns:
        list[pathlib.Path]: Paths of the deleted files.
    """
    directory = Path(path)
    pattern = re.compile(r"^(?P<family>.+)_(?P<date>\d{4}-\d{2}-\d{2})\.log$")

    try:
        entries = [entry.name for entry in directory.iterdir()]
    except OSError:
        return []

    families = {}
    for name in entries:
        match = pattern.match(name)
        if match:
            families.setdefault(match.group("family"), []).append(
                (match.group("date"), directory / name)
            )

    deleted = []
    for family, files in families.items():
        if len(files) <= keep:
            continue
        files.sort(key=lambda item: item[0])
        for _, file_path in files[:-keep]:
            try:
                file_path.unlink()
                deleted.append(file_path)
            except OSError as exc:
                shared_log.logger.warning(f"Could not prune {file_path}: {exc}")
        if len(files) > keep:
            shared_log.logger.info(
                f"Retention: {family} logs — kept newest {keep}, removed {len(files) - keep} older log(s)."
            )
    return deleted


# Set to 1 by record_failure(); read in main() to choose the process exit code.
EXIT_CODE = 0

FAILURES = []

# Genomes the current build was asked to produce; set by the builders so the
# manifest reflects the request rather than a hard-coded pair.
REQUESTED_GENOMES = ['hg38', 'hg19']


def set_requested_genomes(genomes):
    """Record which genomes the current build was asked to produce.

    Args:
        genomes: Iterable of genome names (e.g. ['hg38']) or a genome selector.

    Returns:
        list[str]: The normalized list that was stored.
    """
    if genomes in ('hg38', 'hg19'):
        resolved = [genomes]
    elif genomes == 'both':
        resolved = ['hg38', 'hg19']
    else:
        resolved = list(genomes)
    REQUESTED_GENOMES[:] = resolved
    return resolved


def record_failure(dataset, genome, detail=""):
    """Flag a failed dataset and remember it for the manifest and exit code.

    Args:
        dataset: Dataset label (e.g. 'clinical').
        genome: 'hg38' or 'hg19'.
        detail: Failure reason.

    Returns:
        None.
    """
    global EXIT_CODE
    EXIT_CODE = 1
    FAILURES.append({"dataset": dataset, "genome": genome, "detail": str(detail)})
    shared_log.logger.error(f"Dataset {dataset}:{genome} failed: {detail}")


def reset_run_state():
    """Reset exit code, failure list and stage registry for a new build.

    Returns:
        None.
    """
    global EXIT_CODE
    EXIT_CODE = 0
    FAILURES.clear()
    STAGE_STATE.clear()


def run_manifest(stage, path, genomes=None):
    """Build and persist the run manifest, then return the exit code.

    Args:
        stage: Pipeline label ('mane' | 'clinical' | 'transcripts').
        path: Output directory for the manifest.
        genomes: Genomes the run was asked to produce (defaults to the set
            recorded by set_requested_genomes).

    Returns:
        int: 0 when every requested dataset published cleanly, else 1.
    """
    failures = list(FAILURES)
    resolved_genomes = list(genomes) if genomes is not None else list(REQUESTED_GENOMES)
    payload = {
        "stage": stage,
        "timestamp": datetime.now().isoformat(timespec="seconds"),
        "retention": {"max_datasets": MAX_DATASETS, "max_logs": MAX_LOGS},
        "genomes": resolved_genomes,
        "status": STATUS_OK if EXIT_CODE == 0 else STATUS_FAILED,
        "failures": failures,
        "stages": dict(STAGE_STATE),
    }

    for failure in failures:
        shared_log.logger.error(
            f"Run summary — {failure['dataset']}:{failure['genome']} failed ({failure['detail']})."
        )
    write_manifest(payload, path)
    return EXIT_CODE


def normalize_hgnc_id(value):
    """Normalize HGNC ID to HGNC:[int] format.
    
    Handles: HGNC:1234, HGNC:1234.0, 1234, 1234.0
    Returns: HGNC:1234 or None if invalid.
    
    Args:
        value: HGNC ID in various formats
    
    Returns:
        str: Normalized HGNC:[int] format, or None if invalid/empty
    """
    if pd.isna(value) or value == '' or (isinstance(value, str) and value.strip() == ''):
        return None
    
    value_str = str(value).strip()
    
    # Extract integer from any format using regex
    # Pattern matches: HGNC: prefix (optional), then any digits, optionally followed by .0 or similar
    match = re.search(r'HGNC[:\s]*([0-9]+)', value_str, re.IGNORECASE)
    
    if match:
        num = match.group(1)
        return f"HGNC:{num}"
    
    # Try to extract just digits (handles plain "1234" or "1234.0")
    match = re.search(r'^([0-9]+)', value_str)
    if match:
        num = match.group(1)
        return f"HGNC:{num}"
    
    return None


def validate_chromosome(value):
    """Clean chromosome name. Handle "19.0" → "19", keep X/Y/MT.
    
    Handles: "19", "19.0"
    Returns: Chromosome name without decimal suffix. None if invalid/empty.
    
    Args:
        value: Chromosome name in various formats
    
    Returns:
        str: Cleaned chromosome format, or None if invalid/empty
    """
    if pd.isna(value) or value == '':
        return None
    
    value_str = str(value).strip()
    if value_str == '':
        return None
    
    # Extract chromosome (digits or X/Y/MT) before decimal point
    match = re.match(r'^([0-9]+|X|Y|MT)(?:\.\d+)?$', value_str, re.IGNORECASE)
    
    if match:
        return match.group(1)
    
    return None


def is_valid_biomart_result(df, expected_columns=None):
    """Validate a BioMart query result: data present, no html, expected columns.

    BioMart intermittently returns truncated or error payloads that parse into a
    small DataFrame with the wrong columns instead of raising. Checking for the
    columns the query asked for catches those responses before they are cached.

    Args:
        df: DataFrame result from BioMart query.
        expected_columns: Column names the query must have produced.

    Returns:
        bool: True when the DataFrame has data, no html artifacts and, if
            requested, every expected column.
    """
    if df is None or df.empty:
        return False

    if expected_columns:
        missing = [col for col in expected_columns if col not in df.columns]
        if missing:
            shared_log.logger.warning(
                "BioMart response is missing expected column(s): " + ", ".join(missing)
            )
            return False

    # Check for html in column names
    for col in df.columns:
        if '<html>' in str(col).lower():
            return False

    # Check for html in values
    try:
        for col in df.select_dtypes(include=['object']).columns:
            if df[col].astype(str).str.contains('<html>', case=False, na=False).any():
                return False
    except Exception:
        pass

    return True


def load_or_query(cache_filename, query_func, save_cache=True, cache_dir="cache",
                  stage=None, expected_columns=None, attempts=3, validator=None):
    """Query BioMart. Cache if valid. Fall back to cache if query invalid.

    Priority: 1. Valid BioMart query result (saved to cache if save_cache=True).
              2. Cached file (if exists and query failed).
              3. None (if query failed and no cache).

    The query is retried while it keeps failing or returning an invalid payload
    (truncated/error responses that parse into the wrong columns). `validator` is
    applied to both the live result and any cached fallback, so an incomplete
    payload is never accepted from either source. Stage resolution is recorded in
    the module-level STAGE_STATE registry: 'fresh' for a live result or 'stale'
    for a cache fallback. Cached data has no age limit: a cache is used whenever
    the live query cannot supply usable data.

    Args:
        cache_filename: TSV filename in cache_dir.
        query_func: Function that returns BioMart query DataFrame.
        save_cache: Save valid results to cache (default: True).
        cache_dir: Cache directory path (default: "cache").
        stage: Optional stage label for the registry (defaults to cache_filename stem).
        expected_columns: Column names a valid response must contain.
        attempts: Number of times to try the live query before falling back.
        validator: Optional callable taking the DataFrame and returning bool.
            Anything it rejects is treated as unusable.

    Returns:
        pd.DataFrame | None: Valid query result or cached data; None when neither
            a live result nor a usable cache is available.
    """
    key = stage or Path(cache_filename).stem
    cache_file = Path(cache_dir) / cache_filename

    def _usable(frame):
        if not is_valid_biomart_result(frame, expected_columns):
            return False
        if validator is not None and not validator(frame):
            return False
        return True

    query_error = None
    result = None
    for attempt in range(1, attempts + 1):
        try:
            result = query_with_timeout(query_func)
        except Exception as exc:  # noqa: BLE001 - converted to cache fallback
            query_error = exc
            result = None
        if _usable(result):
            break
        if attempt < attempts:
            shared_log.logger.warning(
                f"Invalid BioMart result for stage '{key}' (attempt {attempt}/{attempts}); retrying."
            )

    # If query successful, save and return
    if _usable(result):
        if save_cache:
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            atomic_dataframe_to_csv(result, cache_file, sep="\t")
            shared_log.logger.info(f"Valid data retrieved and cached to {cache_file}")
        STAGE_STATE[key] = stage_record(key, "fresh", cache_path=cache_file, rows=len(result))
        return result

    reason = query_error if query_error is not None else "empty or html artifacts"

    # Query failed - try to use cache (no age limit: any cached data beats nothing)
    if cache_file.exists():
        mtime = cache_file.stat().st_mtime
        age = (time.time() - mtime) / 86400.0
        mtime_str = datetime.fromtimestamp(mtime).strftime('%Y-%m-%d %H:%M:%S')
        cached = pd.read_csv(cache_file, sep="\t")
        if not _usable(cached):
            shared_log.logger.error(
                f"BioMart query failed ({reason}) and the cached file {cache_file} is itself "
                f"unusable (incomplete or malformed); refusing to use it for stage '{key}'."
            )
            STAGE_STATE[key] = stage_record(
                key, "missing", cache_path=cache_file,
                cache_age_days=age, error=f"unusable cache: {reason}",
            )
            return None
        shared_log.logger.warning(
            f"BioMart query failed ({reason}). Using cached file {cache_file} "
            f"(last updated: {mtime_str}, {age:.1f} days old)"
        )
        STAGE_STATE[key] = stage_record(
            key, "stale", cache_path=cache_file, cache_age_days=age, rows=len(cached),
        )
        return cached

    # No valid data and no cache
    STAGE_STATE[key] = stage_record(key, "missing", cache_path=None, error=str(reason))
    shared_log.logger.error(f"BioMart query failed ({reason}) and no cache file exists: {cache_file}")
    return None


def validate_hgnc(df, refseq_col, validate_refseq_ids=False):
    """Fill missing HGNC IDs and symbols using RefSeq mapping.

    Fills empty/invalid HGNC IDs from RefSeq column via HGNC mapper.
    Fills missing HGNC symbols from mapped HGNC IDs.
    Optionally validates + filters rows based on HGNC ID and RefSeq pairing validity.

    Args:
        df: DataFrame with columns: 'HGNC ID', 'HGNC symbol', and refseq_col.
        refseq_col: Name of RefSeq column for mapping (e.g., 'mane_select', 'RefSeq mRNA ID').
        validate_refseq_ids: If True, keep only rows where HGNC ID + RefSeq pairing valid in refseq_to_hgnc (default: False).

    Returns:
        pd.DataFrame: DataFrame with filled HGNC data, validated RefSeq pairings.
    """
    if df is None or df.empty:
        return df
    
    df = df.copy()
    
    # Normalize HGNC IDs to HGNC:[int] format
    df['HGNC ID'] = df['HGNC ID'].apply(normalize_hgnc_id)
    
    # Check for entries with invalid/missing HGNC IDs
    missing_hgnc = df['HGNC ID'].isna()
    
    if missing_hgnc.any():
        shared_log.logger.info(f"Filling missing HGNC IDs for {missing_hgnc.sum()} entries using RefSeq column '{refseq_col}'")
        
        refseq_base = df.loc[missing_hgnc, refseq_col].fillna('').astype(str).str.split('.').str[0]
        mapped_ids = refseq_base.map(refseq_to_hgnc)
        
        df.loc[missing_hgnc, 'HGNC ID'] = mapped_ids
    
    entries_to_drop = []

    for idx in df.index:
        hgnc_id = df.at[idx, 'HGNC ID']
        if pd.notna(hgnc_id):
            df.at[idx, 'HGNC symbol'] = hm.hgnc_to_gene(hgnc_id)
        hgnc_symbol = df.at[idx, 'HGNC symbol']
        if pd.isna(hgnc_symbol) and pd.notna(hgnc_id):
            shared_log.logger.warning(f"HGNC ID {hgnc_id} has no symbol mapping and was likely withdrawn from HGNC. Dropping entry at index {idx}.")
            entries_to_drop.append(idx)
        
    if entries_to_drop:
        shared_log.logger.warning(f"Dropping {len(entries_to_drop)} entries with unmapped HGNC IDs.")
        df = df.drop(index=entries_to_drop).reset_index(drop=True)

    if validate_refseq_ids and refseq_col in df.columns:
        entries_to_drop_refseq = []
        for idx in df.index:
            hgnc_id = df.at[idx, 'HGNC ID']
            gene_symbol = df.at[idx, 'HGNC symbol']
            if pd.notna(gene_symbol) and gene_symbol.startswith("MT-"):
                # Miochondrial genes don't have a RefSeq mRNA ID, so we skip the validation for these genes
                continue
            refseq_raw = df.at[idx, refseq_col]
            
            if pd.isna(hgnc_id) or pd.isna(refseq_raw):
                entries_to_drop_refseq.append(idx)
                continue
            
            # Extract base RefSeq ID (remove version suffix)
            refseq_base = str(refseq_raw).strip().split('.')[0]
            
            # Check if pairing exists in refseq_to_hgnc
            expected_hgnc = refseq_to_hgnc.get(refseq_base)
            if expected_hgnc != hgnc_id:
                entries_to_drop_refseq.append(idx)
        
        if entries_to_drop_refseq:
            shared_log.logger.warning(f"Dropping {len(entries_to_drop_refseq)} entries with invalid HGNC symbol + RefSeq pairing.")
            df = df.drop(index=entries_to_drop_refseq).reset_index(drop=True)

    if refseq_col in df.columns and 'HGNC ID' in df.columns:
        keep_indices = []
        for hgnc_id, group in df.groupby('HGNC ID', dropna=False):
            if pd.isna(hgnc_id) or len(group) < 2:
                keep_indices.extend(group.index.tolist())
                continue

            mane_values = mane_accession.get(hgnc_id, [])
            if isinstance(mane_values, str):
                mane_values = [mane_values]

            target_accessions = {
                str(value).strip().split('.')[0]
                for value in mane_values
                if pd.notna(value) and str(value).strip()
            }

            matched_idx = None
            for idx in group.index:
                refseq_raw = df.at[idx, refseq_col]
                if pd.isna(refseq_raw):
                    continue

                refseq_base = str(refseq_raw).strip().split('.')[0]
                if refseq_base in target_accessions:
                    shared_log.logger.info(
                        f"Keeping MANE-matching RefSeq accession {refseq_base} for HGNC ID {hgnc_id} at index {idx}."
                    )
                    matched_idx = idx
                    break

            if matched_idx is None:
                shared_log.logger.warning(
                    f"No MANE-matching RefSeq accession found for HGNC ID {hgnc_id}. "
                    f"Keeping the first occurrence at index {group.index[0]}."
                )
                matched_idx = group.index[0]

            keep_indices.append(matched_idx)

        if len(keep_indices) != len(df.index):
            df = df.loc[keep_indices].reset_index(drop=True)

    return df


def sort(df):
    """Sort DataFrame by transcript ID and exon start position (5' to 3').

    Converts exon coordinates to numeric. Handles empty strings → NaN.
    Groups by transcript ID, sorts by exon start within each transcript.

    Args:
        df: DataFrame with columns: 'Transcript stable ID', 'Exon region start (bp)',
            'Exon region end (bp)'.

    Returns:
        pd.DataFrame: Sorted DataFrame. None if input empty or None.
    """
    if df is None or df.empty:
        shared_log.logger.warning("DataFrame is None or empty")
        return None

    # Convert empty strings to NaN and ensure numeric columns are numeric
    df = df.replace('', np.nan)
    
    # Convert exon coordinates to numeric
    if 'Exon region start (bp)' in df.columns:
        df['Exon region start (bp)'] = pd.to_numeric(df['Exon region start (bp)'], errors='coerce')
    if 'Exon region end (bp)' in df.columns:
        df['Exon region end (bp)'] = pd.to_numeric(df['Exon region end (bp)'], errors='coerce')

    # Sorted by Transcript ID because one gene can have more than one transcript, this way it guarantees that every exon of each
    # transcript is sorted together; and then inside the transcript, it's sorted by exon start
    sorted_df = df.sort_values(
        by=["Transcript stable ID", "Exon region start (bp)"],
        ascending=[True, True]
    ).reset_index(drop=True)

    return sorted_df


def exon_number(df: pd.DataFrame) -> pd.DataFrame:
    """Number exons per transcript in 5' to 3' order, respecting strand.

    Forward strand: 1, 2, 3... (left to right).
    Reverse strand: N, N-1, N-2... (right to left in genomic coords).
    Exon coordinates are left in genomic ascending order on both strands, so
    the JSON cache contract (``exon['start'] < exon['end']``) holds; orientation
    is carried by ``gene['strand']``. The numbering itself is strand-aware via
    ``exon_num_rev``, which is why no coordinate flip is needed here.
    Fills UTR bounds per transcript from all exons.

    Args:
        df: DataFrame with columns: 'Transcript stable ID', 'Exon region start (bp)',
            'Exon region end (bp)', 'Strand', "5' UTR start", "5' UTR end",
            "3' UTR start", "3' UTR end".

    Returns:
        pd.DataFrame: DataFrame with added 'Exon number' column and updated UTRs.
                     Exon coordinates stay in genomic ascending order.
    """
    df = df.copy()

    # Convert empty strings to NaN for all numeric columns
    for col in df.columns:
        if df[col].dtype == 'object':
            df[col] = df[col].replace('', np.nan)

    # Identify correct UTR bounds per transcript, respecting strand,
    # but keeping BioMart 5'/3' labels unchanged
    def utr_bounds(group, utr_type):
        utr_col_start = f"{utr_type} start"
        utr_col_end = f"{utr_type} end"
        
        # Convert to numeric, coercing errors to NaN
        if utr_col_start in group.columns:
            group[utr_col_start] = pd.to_numeric(group[utr_col_start], errors='coerce')
        if utr_col_end in group.columns:
            group[utr_col_end] = pd.to_numeric(group[utr_col_end], errors='coerce')
        
        valid = group[[utr_col_start, utr_col_end]].notna().any(axis=1)
        if not valid.any():
            return pd.Series([np.nan, np.nan])
        
        starts = group.loc[valid, utr_col_start].min()
        ends = group.loc[valid, utr_col_end].max()
        return pd.Series([starts, ends])

    utr5 = (
        df.groupby('Transcript stable ID')
        .apply(lambda g: utr_bounds(g, "5' UTR"))
        .rename(columns={0: "utr5_start", 1: "utr5_end"})
    )

    utr3 = (
        df.groupby('Transcript stable ID')
        .apply(lambda g: utr_bounds(g, "3' UTR"))
        .rename(columns={0: "utr3_start", 1: "utr3_end"})
    )

    exon_count = df.groupby('Transcript stable ID').size().rename('exon_total')

    meta = pd.concat([exon_count, utr5, utr3], axis=1)
    df = df.merge(meta, on='Transcript stable ID', how='left')

    df = df.sort_values(
        by=['Transcript stable ID', 'Exon region start (bp)'],
        kind='mergesort'
    )

    df['exon_num_fwd'] = df.groupby('Transcript stable ID').cumcount() + 1
    df['exon_num_rev'] = df['exon_total'] - df.groupby('Transcript stable ID').cumcount()

    df['Exon number'] = df.apply(
        lambda r: r['exon_num_fwd'] if r['Strand'] == 1 else r['exon_num_rev'],
        axis=1
    )

    # Assign inferred UTRs exactly as labeled by BioMart, without strand swapping
    df["5' UTR start"] = df['utr5_start']
    df["5' UTR end"] = df['utr5_end']
    df["3' UTR start"] = df['utr3_start']
    df["3' UTR end"] = df['utr3_end']

    df = df.drop(
        columns=[
            'exon_num_fwd',
            'exon_num_rev',
            'exon_total',
            'utr5_start',
            'utr5_end',
            'utr3_start',
            'utr3_end'
        ]
    )

    return df.reset_index(drop=True)


def df_to_json(df):
    """Convert DataFrame to JSON-compatible gene structure.

    Groups by HGNC symbol. For each gene: chromosome, strand, UTRs, RefSeq ID → exons.
    One dict entry per gene with all exons for primary RefSeq.

    Args:
        df: DataFrame with columns: 'HGNC symbol', 'Chromosome/scaffold name', 'Strand',
            "5' UTR start", "5' UTR end", "3' UTR start", "3' UTR end",
            'RefSeq mRNA ID', 'Exon number', 'Exon region start (bp)', 'Exon region end (bp)'.

    Returns:
        dict: {gene_symbol: {chromosome, strand, 5'UTR, 3'UTR, RefSeq: [{exons}]}}.
              Empty dict if input empty.
    """
    if df is None or df.empty:
        return {}

    result = {}
    skipped = 0

    for gene_name, group in df.groupby('HGNC symbol'):
        # A row with an unmapped HGNC symbol would otherwise become a keyless
        # entry; skip it and report how many were dropped.
        if gene_name is None or (isinstance(gene_name, float) and pd.isna(gene_name)) or not str(gene_name).strip():
            skipped += 1
            continue

        group = group.sort_values('Exon region start (bp)')
        chromosome = str(group['Chromosome/scaffold name'].iloc[0])
        strand = int(group['Strand'].iloc[0])

        # Dealing with NA
        def_convert = lambda x: int(x) if pd.notna(x) else None

        utr5_start = def_convert(group["5' UTR start"].iloc[0])
        utr5_end   = def_convert(group["5' UTR end"].iloc[0])
        utr3_start = def_convert(group["3' UTR start"].iloc[0])
        utr3_end   = def_convert(group["3' UTR end"].iloc[0])

        refseq_id = group['RefSeq mRNA ID'].iloc[0]
        group = group[group['RefSeq mRNA ID'] == refseq_id]
        
        exons = []

        for _, row in group.iterrows():
            exons.append({
                    "exon_number": int(row['Exon number']),
                    "start": int(row['Exon region start (bp)']),
                    "end": int(row['Exon region end (bp)'])
                })

        # Creating an entry for each gene
        if gene_name not in result:
            result[gene_name] = {
                "chromosome": chromosome,
                "strand": strand,
                "5' UTR start": utr5_start,
                "5' UTR end": utr5_end,
                "3' UTR start": utr3_start,
                "3' UTR end": utr3_end,
                refseq_id: [
                    {"exons": exons}
                ]
        }

    if skipped:
        shared_log.logger.warning(
            f"df_to_json: skipped {skipped} gene group(s) with an empty HGNC symbol."
        )

    return result


def generate_json(hg38_df, hg19_df, path, prefix="mane", stage_state=None,
                  artifacts=None, manifest_stage=None, required_stages=None,
                  min_gene_gate=None, publish_genomes=None):
    """Convert DataFrames to JSON and write to disk atomically.

    Converts HG38 + HG19 DataFrames to JSON format (one per genome).
    Filenames: {prefix}_hg38_{date}.json, {prefix}_hg19_{date}.json.

    A genome is published only when it produced data, all of its required stages
    are usable, the JSON is non-empty and the gene count passes the sanity gate.
    Otherwise the problem is logged, the failure is recorded for the exit code and
    nothing is written. Output is always a dated file; the write is atomic, and
    retention (keep newest N per family) runs after all genomes are published.

    Args:
        hg38_df: HG38 processed DataFrame.
        hg19_df: HG19 processed DataFrame.
        path: Output directory (created if missing).
        prefix: Filename prefix (default: "mane"). Empty string -> no prefix.
        stage_state: Optional stage resolution dict used for the stage check.
        artifacts: Optional list of dataset_record() dicts updated in place.
        manifest_stage: Pipeline label used in failure records.
        required_stages: Mapping of genome -> stage labels that must be usable
            before that genome may be published.
        min_gene_gate: Override for the minimum gene count (default: the module
            constant for the dataset kind). Pass 0 to disable the gate.
        publish_genomes: Genomes this call is expected to publish. A genome
            outside this set is skipped silently rather than recorded as a
            failure (default: both are expected).

    Returns:
        list[dict] | None: The dataset records (updated in place) when provided.
    """
    output_dir = Path(path)
    output_dir.mkdir(parents=True, exist_ok=True)
    today = datetime.today().strftime('%Y-%m-%d')
    file_prefix = f"{prefix}_" if prefix and prefix != '' else ''

    required_by_genome = required_stages or {}
    expected = set(publish_genomes) if publish_genomes is not None else {"hg38", "hg19"}
    by_name = {a["genome"]: a for a in artifacts} if artifacts else {}
    stage_label = manifest_stage or (prefix or "transcripts")
    states = stage_states_map(stage_state)
    written = []

    for genome, frame in (("hg38", hg38_df), ("hg19", hg19_df)):
        artifact = by_name.get(genome)
        required_stages = required_by_genome.get(genome)
        if genome not in expected:
            shared_log.logger.info(f"{file_prefix}{genome}: not requested this run; nothing to publish.")
            continue
        if frame is None or frame.empty:
            shared_log.logger.error(
                f"{file_prefix}{genome}: no data produced for this genome; skipping publish."
            )
            record_failure(stage_label, genome, "no data produced")
            if artifact is not None:
                artifact["status"] = STATUS_FAILED
                artifact["error"] = "no data produced"
            continue

        if required_stages and not stages_available(required_stages, stage_state):
            shared_log.logger.error(
                f"{file_prefix}{genome}: required stages unavailable; skipping publish."
            )
            record_failure(stage_label, genome, "required stages unavailable")
            if artifact is not None:
                artifact["status"] = STATUS_FAILED
                artifact["error"] = "required stages unavailable"
            continue

        payload = df_to_json(frame)
        if not payload:
            shared_log.logger.error(
                f"{file_prefix}{genome}: empty JSON payload; skipping publish."
            )
            record_failure(stage_label, genome, "empty JSON payload")
            if artifact is not None:
                artifact["status"] = STATUS_FAILED
                artifact["error"] = "empty JSON payload"
            continue

        minimum = min_gene_gate
        if minimum is None:
            minimum = MIN_GENES_CLINICAL if "clinical" in file_prefix else MIN_GENES_MANE
        if len(payload) < minimum:
            detail = f"{len(payload)} genes < sanity gate {minimum}"
            shared_log.logger.error(
                f"{file_prefix}{genome}: {detail}; skipping publish."
            )
            record_failure(stage_label, genome, detail)
            if artifact is not None:
                artifact["status"] = STATUS_FAILED
                artifact["error"] = detail
            continue

        dated = output_dir / f"{file_prefix}{genome}_{today}.json"
        serialized = json.dumps(payload, indent=2).encode("utf-8")
        atomic_write_bytes(dated, serialized)
        written.append(genome)

        if artifact is not None:
            artifact["path"] = dated
            artifact["genes"] = len(payload)
            artifact["stage_state"] = dict(states)

    shared_log.logger.info(f"Exported JSON files for {', '.join(written) or 'no genome'}.")
    if written:
        # Retention only runs after a new dataset has been built and published.
        prune_datasets(output_dir)
    return artifacts
