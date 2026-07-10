"""Utility functions: rate-limited HTTP client, logging setup, helpers."""
import logging
import time
from typing import Any, Optional

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from src.config import (
    MAX_RETRIES,
    REQUEST_DELAY_SECONDS,
    REQUEST_TIMEOUT,
    RETRY_BACKOFF_FACTOR,
)

logger = logging.getLogger("pdb_curator")


def setup_logging(level: int = logging.INFO) -> None:
    """Configure structured logging for the pipeline."""
    logging.basicConfig(
        level=level,
        format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def _build_session() -> requests.Session:
    """Build a requests.Session with automatic retries on transient errors."""
    session = requests.Session()
    retry_strategy = Retry(
        total=MAX_RETRIES,
        backoff_factor=RETRY_BACKOFF_FACTOR,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET", "POST"],
    )
    adapter = HTTPAdapter(max_retries=retry_strategy)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session


# Module-level session (reused across calls for connection pooling)
_session: Optional[requests.Session] = None
_last_request_time: float = 0.0


def get_session() -> requests.Session:
    """Get or create the shared HTTP session."""
    global _session
    if _session is None:
        _session = _build_session()
    return _session


def rate_limited_get(url: str, params: Optional[dict] = None) -> Optional[dict]:
    """Perform a rate-limited GET request, returning JSON or None on 404.

    Respects RCSB's rate limits by enforcing a minimum delay between requests.
    Returns None for HTTP 404 (resource not found).
    Raises requests.HTTPError for other error status codes.
    """
    global _last_request_time
    
    # Enforce rate limit
    elapsed = time.time() - _last_request_time
    if elapsed < REQUEST_DELAY_SECONDS:
        time.sleep(REQUEST_DELAY_SECONDS - elapsed)
    
    session = get_session()
    try:
        response = session.get(url, params=params, timeout=REQUEST_TIMEOUT)
        _last_request_time = time.time()
        
        if response.status_code == 404:
            logger.debug(f"404 Not Found: {url}")
            return None
        
        response.raise_for_status()
        return response.json()
    except requests.exceptions.RequestException as e:
        logger.warning(f"Request failed for {url}: {e}")
        raise


def rate_limited_post(url: str, json_data: dict) -> Optional[dict]:
    """Perform a rate-limited POST request, returning JSON.

    Used for the PDB Search API which accepts POST with JSON payloads.
    """
    global _last_request_time
    
    elapsed = time.time() - _last_request_time
    if elapsed < REQUEST_DELAY_SECONDS:
        time.sleep(REQUEST_DELAY_SECONDS - elapsed)
    
    session = get_session()
    try:
        response = session.post(url, json=json_data, timeout=REQUEST_TIMEOUT)
        _last_request_time = time.time()
        response.raise_for_status()
        return response.json()
    except requests.exceptions.RequestException as e:
        logger.warning(f"POST request failed for {url}: {e}")
        raise
