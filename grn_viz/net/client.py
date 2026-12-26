"""Rate-limited, privacy-minimal HTTP client with strict offline gating."""

from __future__ import annotations

import os
import threading
import time
from collections.abc import Callable, Mapping
from typing import Any
from urllib.parse import urlparse

import requests

DEFAULT_USER_AGENT = (
    "GRN-Visualization/0.2 (+https://github.com/Anjaney10/GRN-Visualization)"
)

# Conservative per-host spacing (seconds between requests) staying comfortably
# below documented public API limits:
# - HGNC: 10 req/s max -> 4 req/s here (0.25s)
# - Europe PMC: ~10 req/s guideline -> ~2.8 req/s here (0.35s)
# - NCBI E-utilities: 3 req/s keyless -> 2 req/s here (0.50s)
# - OpenAlex: daily budget / polite pool -> 2 req/s here (0.50s)
# - OmniPath: open academic server -> 2 req/s here (0.50s)
# - GRNpedia (TRRUST): academic server -> 1 req/s here (1.00s)
HOST_MIN_INTERVALS: dict[str, float] = {
    "rest.genenames.org": 0.25,
    "www.ebi.ac.uk": 0.35,
    "eutils.ncbi.nlm.nih.gov": 0.50,
    "api.openalex.org": 0.50,
    "omnipathdb.org": 0.50,
    "www.grnpedia.org": 1.00,
}

_RETRYABLE_STATUSES = {429, 500, 502, 503, 504}


class OfflineModeError(RuntimeError):
    """Raised when an outbound request is attempted while offline mode is active."""


class RateLimitError(RuntimeError):
    """Raised when an API continues returning HTTP 429 after retries."""


class RateLimiter:
    """Thread-safe per-host spacing limiter with injectable clock/sleep."""

    def __init__(
        self,
        host_intervals: Mapping[str, float] | None = None,
        *,
        default_interval: float = 0.5,
        clock: Callable[[], float] = time.monotonic,
        sleeper: Callable[[float], None] = time.sleep,
    ) -> None:
        self._intervals = dict(HOST_MIN_INTERVALS)
        if host_intervals:
            self._intervals.update(host_intervals)
        self._default_interval = default_interval
        self._clock = clock
        self._sleeper = sleeper
        self._lock = threading.Lock()
        self._next_allowed: dict[str, float] = {}

    def wait(self, host: str) -> float:
        """Sleep as needed before issuing a request to ``host``."""
        min_gap = self._intervals.get(host.lower(), self._default_interval)
        slept = 0.0
        with self._lock:
            now = self._clock()
            allowed_at = self._next_allowed.get(host.lower(), now)
            if allowed_at > now:
                slept = allowed_at - now
                self._sleeper(slept)
                now = self._clock()
            self._next_allowed[host.lower()] = now + min_gap
        return slept

    def defer(self, host: str, seconds: float) -> None:
        """Push back the next allowed request time (e.g., on Retry-After)."""
        if seconds <= 0:
            return
        with self._lock:
            now = self._clock()
            target = now + seconds
            current = self._next_allowed.get(host.lower(), now)
            if target > current:
                self._next_allowed[host.lower()] = target


def _parse_retry_after(header_value: str | None) -> float | None:
    if not header_value:
        return None
    try:
        delay = float(header_value.strip())
        return delay if delay >= 0 else None
    except ValueError:
        return None


class PoliteHttpClient:
    """HTTP GET wrapper enforcing offline mode, minimal headers, and backoff."""

    def __init__(
        self,
        *,
        offline: bool = False,
        timeout: float = 20.0,
        max_retries: int = 2,
        rate_limiter: RateLimiter | None = None,
        session: requests.Session | None = None,
        user_agent: str = DEFAULT_USER_AGENT,
        sleeper: Callable[[float], None] = time.sleep,
    ) -> None:
        self.offline = offline
        self.timeout = timeout
        self.max_retries = max_retries
        self.rate_limiter = rate_limiter or RateLimiter(sleeper=sleeper)
        self._session = session or requests.Session()
        self._user_agent = user_agent
        self._sleeper = sleeper

    def get(
        self,
        url: str,
        *,
        params: Mapping[str, Any] | None = None,
        headers: Mapping[str, str] | None = None,
        timeout: float | None = None,
    ) -> requests.Response:
        """Issue a polite HTTP GET request or raise ``OfflineModeError``."""
        if self.offline:
            raise OfflineModeError(
                f"Blocked outbound request to {urlparse(url).netloc} while offline mode is enabled."
            )

        host = urlparse(url).netloc.lower()
        merged_headers = {"User-Agent": self._user_agent}
        if headers:
            merged_headers.update(headers)

        req_timeout = self.timeout if timeout is None else timeout
        last_exc: Exception | None = None

        for attempt in range(self.max_retries + 1):
            self.rate_limiter.wait(host)
            try:
                response = self._session.get(
                    url,
                    params=params,
                    headers=merged_headers,
                    timeout=req_timeout,
                )
            except requests.RequestException as exc:
                last_exc = exc
                if attempt >= self.max_retries:
                    raise
                self._sleeper(min(8.0, 2.0 ** attempt))
                continue

            if response.status_code == 200:
                return response

            if response.status_code in _RETRYABLE_STATUSES:
                retry_after = _parse_retry_after(response.headers.get("Retry-After"))
                backoff = retry_after if retry_after is not None else min(10.0, 1.5 * (2 ** attempt))
                self.rate_limiter.defer(host, backoff)
                if attempt >= self.max_retries:
                    if response.status_code == 429:
                        raise RateLimitError(
                            f"HTTP 429 rate limit exceeded for {host} after {self.max_retries + 1} attempts."
                        )
                    response.raise_for_status()
                self._sleeper(backoff)
                continue

            response.raise_for_status()

        if last_exc is not None:
            raise last_exc
        raise RuntimeError(f"Request failed unexpectedly for {url}")

    def get_json(
        self,
        url: str,
        *,
        params: Mapping[str, Any] | None = None,
        headers: Mapping[str, str] | None = None,
        timeout: float | None = None,
    ) -> Any:
        merged = {"Accept": "application/json"}
        if headers:
            merged.update(headers)
        return self.get(url, params=params, headers=merged, timeout=timeout).json()

    def get_text(
        self,
        url: str,
        *,
        params: Mapping[str, Any] | None = None,
        headers: Mapping[str, str] | None = None,
        timeout: float | None = None,
    ) -> str:
        resp = self.get(url, params=params, headers=headers, timeout=timeout)
        return resp.text


def get_optional_env(name: str) -> str | None:
    """Return stripped env var value if non-empty (used for optional API keys/mailto)."""
    value = os.environ.get(name, "").strip()
    return value or None
