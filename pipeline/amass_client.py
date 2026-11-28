"""Logged, cached client for the Amass API. Every request is written to a query log and its raw."""
import hashlib
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

BASE = "https://api.amass.tech/api/v1/cores"


class Amass:
    def __init__(self, store):
        self.store = Path(store)
        (self.store / "raw").mkdir(parents=True, exist_ok=True)
        self.log = self.store / "query_log.jsonl"
        self.key = os.environ.get("AMASS_API_KEY", "")
        if not self.key or self.key == "amass_YOUR_KEY":
            raise SystemExit("AMASS_API_KEY is not set (or is still the placeholder).")
        self.remaining = None

    def _call(self, method, core, path, params=None, body=None, note=""):
        query = urllib.parse.urlencode(params or {}, doseq=True)
        url = f"{BASE}/{core}/{path}" + (f"?{query}" if query else "")
        ident = json.dumps({"m": method, "u": url, "b": body}, sort_keys=True)
        h = hashlib.sha256(ident.encode()).hexdigest()[:16]
        raw = self.store / "raw" / f"{core}_{h}.json"
        entry = {"time": datetime.now(timezone.utc).isoformat(timespec="seconds"), "method": method, "url": url,
                 "body": body, "note": note, "response_file": f"raw/{raw.name}"}
        if raw.exists():
            data = json.loads(raw.read_text())
            entry.update(cached=True, status=200)
        else:
            if self.remaining is not None and self.remaining < 3:
                time.sleep(20)                        # stay under 60 requests / minute
            req = urllib.request.Request(url, method=method, data=json.dumps(body).encode() if body is not None else None,
                                         headers={"Authorization": f"Bearer {self.key}", "Content-Type": "application/json"})
            for attempt in range(5):
                try:
                    with urllib.request.urlopen(req, timeout=90) as r:
                        self.remaining = int(r.headers.get("X-RateLimit-Remaining", "60"))
                        data = json.load(r)
                    break
                except urllib.error.HTTPError as e:
                    if e.code == 429 and attempt < 4:
                        time.sleep(int(e.headers.get("Retry-After", "20")))
                        continue
                    entry.update(cached=False, status=e.code, error=e.read().decode(errors="replace")[:500])
                    self._write(entry)
                    raise
            raw.write_text(json.dumps(data))
            entry.update(cached=False, status=200)
        d = data.get("data")
        entry["n_results"] = len(d) if isinstance(d, list) else (1 if d else 0)
        entry["sha256"] = hashlib.sha256(raw.read_bytes()).hexdigest()
        self._write(entry)
        return d

    def _write(self, entry):
        with open(self.log, "a") as f:
            f.write(json.dumps(entry) + "\n")

    def get(self, core, path, params=None, note=""):
        return self._call("GET", core, path, params=params, note=note)

    def lookup(self, core, items, note=""):
        return self._call("POST", core, "records/lookup", body={"items": items}, note=note)
