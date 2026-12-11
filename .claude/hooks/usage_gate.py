#!/usr/bin/env python3
"""
Project-scoped Claude Code PreToolUse hook.

Before every tool call: if the 5-hour usage window is at or above THRESHOLD %,
block (sleep) until it falls below THRESHOLD, then let the tool call through.
Claude simply waits mid-task and carries on in the same session.

Uses the undocumented endpoint that /usage and community tools call:
  GET https://api.anthropic.com/api/oauth/usage
  Authorization: Bearer <Claude Code OAuth token>
  anthropic-beta: oauth-2025-04-20
Response contains five_hour.utilization (0-100) and five_hour.resets_at (ISO 8601).

Stdlib only. Fails OPEN (allows the call) if usage can't be read, so a broken
endpoint never freezes the project; set FAIL_CLOSED = True to invert that.
"""
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

THRESHOLD = 70.0          # pause at >= this %, resume when below
POLL_S = 120              # recheck interval while paused (if reset time unknown)
CACHE_S = 30              # reuse a reading for this long (hook fires on every tool call)
FAIL_CLOSED = False
ENDPOINT = "https://api.anthropic.com/api/oauth/usage"
CACHE = Path(tempfile.gettempdir()) / "claude_usage_gate_cache.json"


def log(msg):
    print(f"[usage-gate] {msg}", file=sys.stderr, flush=True)


def get_token():
    tok = os.environ.get("CLAUDE_CODE_OAUTH_TOKEN")
    if tok:
        return tok
    cred = Path.home() / ".claude" / ".credentials.json"   # Linux / Windows / WSL
    if cred.exists():
        try:
            return json.loads(cred.read_text())["claudeAiOauth"]["accessToken"]
        except Exception:
            pass
    if sys.platform == "darwin":                            # macOS keeps it in Keychain
        try:
            raw = subprocess.run(
                ["security", "find-generic-password", "-s", "Claude Code-credentials", "-w"],
                capture_output=True, text=True, timeout=5, check=True,
            ).stdout
            return json.loads(raw)["claudeAiOauth"]["accessToken"]
        except Exception:
            pass
    return None


def fetch_usage(use_cache=True):
    """Return (utilization_pct, resets_at_datetime_or_None) or None on failure."""
    if use_cache and CACHE.exists():
        try:
            c = json.loads(CACHE.read_text())
            if time.time() - c["t"] < CACHE_S:
                return c["u"], (datetime.fromisoformat(c["r"]) if c["r"] else None)
        except Exception:
            pass
    tok = get_token()
    if not tok:
        return None
    req = urllib.request.Request(ENDPOINT, headers={
        "Authorization": f"Bearer {tok}",
        "anthropic-beta": "oauth-2025-04-20",
    })
    try:
        with urllib.request.urlopen(req, timeout=5) as r:
            data = json.load(r)
        fh = data.get("five_hour") or {}
        u = float(fh.get("utilization", 0.0))
        r_raw = fh.get("resets_at")
        reset = datetime.fromisoformat(r_raw.replace("Z", "+00:00")) if r_raw else None
    except Exception as e:
        log(f"could not read usage: {e}")
        return None
    try:
        CACHE.write_text(json.dumps({"t": time.time(), "u": u,
                                     "r": reset.isoformat() if reset else None}))
    except Exception:
        pass
    return u, reset


def main():
    if os.environ.get("USAGE_GATE_OFF") == "1":
        return 0
    res = fetch_usage()
    if res is None:
        return 2 if FAIL_CLOSED else 0
    u, reset = res
    if u < THRESHOLD:
        return 0

    log(f"5h usage {u:.0f}% >= {THRESHOLD:.0f}%: pausing until it drops below.")
    while True:
        if reset:
            wait = (reset - datetime.now(timezone.utc)).total_seconds() + 30
            wait = max(30, min(wait, POLL_S * 5))
        else:
            wait = POLL_S
        time.sleep(wait)
        res = fetch_usage(use_cache=False)
        if res is None:
            if FAIL_CLOSED:
                continue
            log("usage unreadable while paused; resuming (fail-open).")
            return 0
        u, reset = res
        if u < THRESHOLD:
            log(f"5h usage now {u:.0f}%: resuming.")
            return 0


if __name__ == "__main__":
    sys.exit(main())
