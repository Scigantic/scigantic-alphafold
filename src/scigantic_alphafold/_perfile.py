"""The per-file fallback: one structure, PAE or confidence file from EBI's per-file endpoint.

Used for accessions that are in no bulk tar, and by :func:`pae` and :func:`confidence`.
File URLs are never guessed. The prediction API
(``https://alphafold.ebi.ac.uk/api/prediction/<id>``) names them (``cifUrl``,
``pdbUrl``, ``paeDocUrl``, ``plddtDocUrl``), and some entries are not named
``AF-<accession>-F1-model_v6``: on 2026-11-28 ``Q6GZX4`` was served as
``AF-0000000365776990-model_v1.cif``.

This path costs two requests per file (API, then file), so it is deliberately slow:

* every request, from every thread, waits until at least ``MIN_INTERVAL`` seconds
  after the previous per-file request, so ``fetch_many`` effectively runs the fallback
  sequentially;
* ``429`` and ``503`` answers are retried after the server's ``Retry-After`` (up to
  ``MAX_RETRY_AFTER`` seconds; a longer request makes the call fail), and every other
  thread waits as well;
* timeouts, dropped connections and 5xx answers are retried with exponential backoff,
  four attempts in all, like the bulk reader. Other 4xx answers are never retried.

Every request carries the library's honest User-Agent. On 2026-11-28 the per-file URLs
answered 403 to curl's default User-Agent and 200 to a descriptive one; if a 403 comes
back anyway, the error says so and nothing is done to get around it.
"""

from __future__ import annotations

import email.utils
import http.client
import json
import os
import random
import re
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from typing import Any

from . import _api, _index
from ._errors import AmbiguousEntryError, FetchError, InvalidIdError, NotFoundError
from ._version import USER_AGENT

ENV_FALLBACK = "SCIGANTIC_ALPHAFOLD_PER_FILE_FALLBACK"
FILES_BASE_URL = "https://alphafold.ebi.ac.uk/files/"

DEFAULT_TIMEOUT = 60.0
MIN_INTERVAL = 1.0
MAX_RETRY_AFTER = 120.0
MAX_BYTES = 256 * 1024 * 1024

_MAX_ATTEMPTS = 4
_BACKOFF_BASE = 0.5
_BACKOFF_MAX = 8.0
_sleep = time.sleep
_clock = time.monotonic

_lock = threading.Lock()
_last_request = float("-inf")
_not_before = float("-inf")

_FILE_NAME_RE = re.compile(r"AF-[A-Za-z0-9][A-Za-z0-9-]*-(?:model|confidence|predicted_aligned_error)_v\d+\.(?:cif|pdb|json)")

_OFF = {"0", "false", "no", "off"}


def enabled(fallback: bool | None) -> bool:
    """The keyword wins; otherwise the environment variable; otherwise on."""
    if fallback is not None:
        return bool(fallback)
    return os.environ.get(ENV_FALLBACK, "").strip().lower() not in _OFF


def _pace() -> None:
    global _last_request
    with _lock:
        wait = max(_last_request + MIN_INTERVAL, _not_before) - _clock()
        if wait > 0:
            _sleep(wait)
        _last_request = _clock()


def _hold_everyone(seconds: float) -> None:
    global _not_before
    with _lock:
        _not_before = max(_not_before, _clock() + seconds)


def _retry_after(value: str | None) -> float | None:
    if not value:
        return None
    value = value.strip()
    if value.isdigit():
        return float(value)
    try:
        when = email.utils.parsedate_to_datetime(value)
    except (TypeError, ValueError):
        return None
    return max(0.0, when.timestamp() - time.time())


class _Missing(Exception):
    """The server answered 404."""


def _get(url: str, timeout: float, accept: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": accept, "Accept-Encoding": "identity"})
    failure = ""
    for attempt in range(_MAX_ATTEMPTS):
        pause: float | None = None
        _pace()
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                body: bytes = response.read(MAX_BYTES + 1)
        except urllib.error.HTTPError as exc:
            code = exc.code
            wanted = _retry_after(exc.headers.get("Retry-After")) if exc.headers else None
            exc.close()
            if code == 404:
                raise _Missing from None
            if code in (429, 503) or code >= 500:
                failure = f"HTTP {code}"
                if wanted is not None:
                    if wanted > MAX_RETRY_AFTER:
                        raise FetchError(
                            f"{url} answered HTTP {code} and asked for a wait of {wanted:g} s, more than the "
                            f"{MAX_RETRY_AFTER:g} s this library will wait. Try again later.",
                            status=code,
                        ) from None
                    pause = wanted
                elif code == 429:
                    pause = min(_BACKOFF_BASE * 2**attempt * 4, _BACKOFF_MAX)
            elif code == 403:
                raise FetchError(
                    f"HTTP 403 for {url}. On 2026-11-28 EBI's per-file endpoint refused curl's default "
                    f"User-Agent and accepted a descriptive one; this request already sent {USER_AGENT!r}, "
                    "so the endpoint is refusing this client. It is not retried and not worked around.",
                    status=403,
                ) from None
            else:
                raise FetchError(f"HTTP {code} for {url} (not retried)", status=code) from None
        except (OSError, http.client.HTTPException) as exc:
            failure = str(exc) or type(exc).__name__
        else:
            if len(body) > MAX_BYTES:
                raise FetchError(f"{url} is larger than {MAX_BYTES} bytes; not read")
            return body
        if attempt + 1 < _MAX_ATTEMPTS:
            delay = pause if pause is not None else min(_BACKOFF_BASE * 2**attempt, _BACKOFF_MAX) * (1.0 + random.random() / 4)
            if pause is not None:
                _hold_everyone(delay)
            _sleep(delay)
    raise FetchError(f"Gave up on {url} after {_MAX_ATTEMPTS} attempts: {failure}")


@dataclass(frozen=True)
class Fetched:
    """One structure from the per-file endpoint: ``stem`` is the file name without its extension."""

    stem: str
    fmt: str
    text: bytes


def _parse(id: str) -> _index.ParsedId:
    parsed = _index.parse_id_full(id)
    if parsed.version is not None and parsed.version != "6":
        raise InvalidIdError(f"{id.strip()!r} names version {parsed.version}; this library handles v6 files")
    return parsed


def _record(id: str, timeout: float) -> dict[str, Any]:
    """The prediction API's record for ``id``, or NotFoundError / AmbiguousEntryError."""
    parsed = _parse(id)
    accession = parsed.accession
    wanted_entry = f"AF-{accession}-F{parsed.fragment}" if parsed.fragment is not None else None
    url = f"{_api.API_BASE_URL}/prediction/{urllib.parse.quote(wanted_entry or accession, safe='')}"
    try:
        body = _get(url, timeout, "application/json")
    except _Missing:
        raise NotFoundError(f"{id.strip()} has no prediction in AlphaFold DB (the prediction API answered 404)") from None
    try:
        rows = json.loads(body)
    except ValueError:
        raise FetchError(f"{url} did not return JSON") from None
    if not isinstance(rows, list) or not rows or not all(isinstance(r, dict) for r in rows):
        raise NotFoundError(f"{id.strip()} has no prediction in AlphaFold DB (the prediction API returned no records)")
    rows = list(rows)
    if wanted_entry is not None:
        rows = [r for r in rows if str(r.get("entryId", "")).upper() == wanted_entry]
        if not rows:
            raise NotFoundError(f"{wanted_entry} is not one of the entries the prediction API lists for it")
        found: dict[str, Any] = rows[0]
        return found
    own = re.compile(rf"^AF-{re.escape(accession)}-F[0-9]+$", re.IGNORECASE)
    canonical = [r for r in rows if own.match(str(r.get("entryId", "")))]
    if len(canonical) == 1:
        return dict(canonical[0])
    if not canonical and len(rows) == 1:
        # Entries that are not named after the accession (AF-0000000365776990).
        return dict(rows[0])
    names = [str(r.get("entryId")) for r in (canonical or rows)]
    raise AmbiguousEntryError(
        f"{accession} has several entries in AlphaFold DB; ask for one by its entry id: {', '.join(names)}", names
    )


def _checked(url: Any, what: str, id: str) -> str:
    if not isinstance(url, str) or not url:
        raise NotFoundError(f"The prediction API lists no {what} for {id.strip()}")
    if not url.startswith(FILES_BASE_URL) and not _index.allow_any_host():
        raise FetchError(
            f"The prediction API named {url} for {id.strip()}, which is not under {FILES_BASE_URL}. Refused. "
            f"For a private mirror or a test server, set {_index.ENV_ALLOW_ANY_HOST}=1."
        )
    name = urllib.parse.urlsplit(url).path.rsplit("/", 1)[-1]
    if not _FILE_NAME_RE.fullmatch(name):
        raise FetchError(f"The prediction API named a file {name!r} that does not look like an AlphaFold DB file")
    return url


def _file(id: str, key: str, what: str, timeout: float) -> tuple[str, bytes]:
    record = _record(id, timeout)
    url = _checked(record.get(key), what, id)
    try:
        return url, _get(url, timeout, "*/*")
    except _Missing:
        raise NotFoundError(f"EBI lists {url} for {id.strip()} but answered 404 for it") from None


def structure(id: str, fmt: str, timeout: float) -> Fetched:
    url, body = _file(id, "cifUrl" if fmt == "cif" else "pdbUrl", f"{fmt} file", timeout)
    name = urllib.parse.urlsplit(url).path.rsplit("/", 1)[-1]
    stem, _, ext = name.rpartition(".")
    if ext != fmt:
        raise FetchError(f"Asked for {fmt}, the API named {name}")
    return Fetched(stem, fmt, body)


def document(id: str, key: str, what: str, timeout: float) -> Any:
    _, body = _file(id, key, what, timeout)
    try:
        return json.loads(body)
    except ValueError:
        raise FetchError(f"The {what} for {id.strip()} is not JSON") from None
