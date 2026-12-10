#!/usr/bin/env python3
"""
download_code15.py — Zero-loss HTTP-206 range downloader & on-the-fly shard processor
for CODE-15% (Zenodo 4916206).

Uses exact byte sizes and MD5 checksums verified directly against
https://zenodo.org/api/records/4916206.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = REPO_ROOT / "data" / "raw" / "code-15-1.0.0"
TMP_CHUNK_DIR = RAW_DIR / ".tmp_chunks"

CHUNK_SIZE = 16 * 1024 * 1024  # 16 MB logical chunks
MAX_WORKERS = 10               # Strictly below CERN/Zenodo per-IP limit_conn threshold (2 streams x 5 remaining FST nodes)
MIN_REQ_INTERVAL_SEC = 0.55    # <= 109 req/min (Zenodo limit is 133/min)

# Exact byte sizes and MD5 checksums queried directly from https://zenodo.org/api/records/4916206
SHARDS: dict[int, tuple[int, str]] = {
    17: (782633664,  "6e9ac2e36197c4d301df91d7dc6877c0"),
    0:  (2672786404, "2bed0dc753d16beef8c2f7627e2b6ea4"),
    1:  (2668177892, "b32446cdb93247d07550509a204a061d"),
    2:  (2675394813, "e2862a75eeb6245b148c6c520245c0e0"),
    3:  (2676107654, "623e073c1e1323cb69a219e5f9bedaf3"),
    4:  (2673870870, "e5f958b7c31bd82a6bc76fcf6aed5713"),
    5:  (2673013182, "2730cb080d03d61681ded6609c18c9d8"),
    6:  (2667377774, "4cd7537330f0a62ffcc6cc40c63774eb"),
    7:  (2671653394, "aec8d97e8dde9ac15f5c671c168fdfbe"),
    8:  (2666112083, "96adb16ee032e4e41528c04fd7b582ee"),
    9:  (2668370881, "8d74d7032396298304b51e447b73d40f"),
    10: (2672404916, "26bf9e387289dabbb140c0453853872b"),
    11: (2665653597, "dd99137b6c199c9558bc2c2b6ae0e4dc"),
    12: (2674194718, "c25b38260fb46edff089fa56eb442ddb"),
    13: (2667409911, "5472ba3186e39bd03e888e486143bf7a"),
    14: (2671739754, "0a0458779f5e795df20cb07db6e50682"),
    15: (2695359122, "cf99b9c54cf7c15b9b683511cd5e6d5a"),
    16: (2725249232, "64c210e19cf1c0abac3e643f88708ebd"),
}

SHARD_ORDER = [17] + list(range(17))

_rate_lock = threading.Lock()
_last_req_ts = 0.0
_state_lock = threading.Lock()
_live_partial_bytes = 0


def wait_rate_limit() -> None:
    global _last_req_ts
    with _rate_lock:
        now = time.time()
        wait = (_last_req_ts + MIN_REQ_INTERVAL_SEC) - now
        if wait > 0:
            time.sleep(wait)
        _last_req_ts = time.time()


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            buf = f.read(16 * 1024 * 1024)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


class ShardState:
    def __init__(self, part_idx: int, total_size: int, expected_md5: str):
        self.part_idx = part_idx
        self.total_size = total_size
        self.expected_md5 = expected_md5
        self.hdf5_path = RAW_DIR / f"exams_part{part_idx}.hdf5"
        self.part_path = RAW_DIR / f"exams_part{part_idx}.zip.part"
        self.meta_path = RAW_DIR / f"exams_part{part_idx}.chunks16.json"
        self.n_chunks = (total_size + CHUNK_SIZE - 1) // CHUNK_SIZE
        self.done_chunks: set[int] = set()
        self.already_extracted = self.hdf5_path.exists() and self.hdf5_path.stat().st_size > 100_000_000
        self.fd: int | None = None

        if not self.already_extracted:
            self._init_files()

    def _init_files(self) -> None:
        if self.meta_path.exists():
            data = json.loads(self.meta_path.read_text(encoding="utf-8"))
            self.done_chunks = set(int(x) for x in data.get("done_chunks", []) if 0 <= int(x) < self.n_chunks)
        else:
            self._save_meta()

        fd = os.open(str(self.part_path), os.O_CREAT | os.O_RDWR, 0o644)
        os.ftruncate(fd, self.total_size)
        self.fd = fd

    def _save_meta(self) -> None:
        tmp = self.meta_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps({"done_chunks": sorted(self.done_chunks)}), encoding="utf-8")
        tmp.replace(self.meta_path)

    def chunk_bounds(self, c_idx: int) -> tuple[int, int]:
        start = c_idx * CHUNK_SIZE
        end = min(self.total_size - 1, start + CHUNK_SIZE - 1)
        return start, end

    def completed_bytes(self) -> int:
        if self.already_extracted:
            return self.total_size
        tot = 0
        for c_idx in self.done_chunks:
            s, e = self.chunk_bounds(c_idx)
            tot += (e - s + 1)
        return tot

    def write_slice(self, data: bytes, offset: int) -> None:
        assert self.fd is not None
        w = os.pwrite(self.fd, data, offset)
        if w != len(data):
            raise IOError(f"Short pwrite on part{self.part_idx} at {offset}: {w} != {len(data)}")

    def mark_chunk_complete(self, c_idx: int) -> bool:
        with _state_lock:
            self.done_chunks.add(c_idx)
            self._save_meta()
            return len(self.done_chunks) == self.n_chunks

    def finalize_and_extract(self) -> None:
        if self.fd is not None:
            os.fsync(self.fd)
            os.close(self.fd)
            self.fd = None
        got_md5 = md5_file(self.part_path)
        if got_md5 != self.expected_md5:
            # Never unlink a multi-GB .part file on mismatch; raise loudly so chunks can be audited
            raise RuntimeError(f"MD5 mismatch on part{self.part_idx}: {got_md5} != {self.expected_md5}")

        print(f"  [MD5 OK] Extracting exams_part{self.part_idx}.hdf5...", flush=True)
        with zipfile.ZipFile(self.part_path, "r") as zf:
            zf.extractall(RAW_DIR)
        self.part_path.unlink(missing_ok=True)
        self.meta_path.unlink(missing_ok=True)
        self.already_extracted = True
        print(f"  [READY] exams_part{self.part_idx}.hdf5 ({self.hdf5_path.stat().st_size/1e9:.2f} GB) -> running shard signal extraction...", flush=True)
        subprocess.run(
            [sys.executable, "-I", str(REPO_ROOT / "code" / "preprocessing" / "extract_code15_full_r1.py"), "--available-only"],
            check=True,
        )


def download_chunk_zeroloss(st: ShardState, c_idx: int) -> tuple[int, int, bool]:
    global _live_partial_bytes
    start, end = st.chunk_bounds(c_idx)
    cur_pos = start
    chunk_saved_in_partial = 0
    if c_idx % 2 == 0:
        url = f"https://zenodo.org/records/4916206/files/exams_part{st.part_idx}.zip?download=1"
    else:
        url = f"https://zenodo.org/api/records/4916206/files/exams_part{st.part_idx}.zip/content"
    tmp_file = TMP_CHUNK_DIR / f"p{st.part_idx}_c{c_idx}.bin"

    empty_failures = 0
    while cur_pos <= end:
        rem_expected = end - cur_pos + 1
        wait_rate_limit()
        tmp_file.unlink(missing_ok=True)
        cmd = [
            "curl", "-fSL", "-s",
            "-w", "%{http_code}",
            "--connect-timeout", "25",
            "--speed-limit", "4096",
            "--speed-time", "30",
            "-r", f"{cur_pos}-{end}",
            "-o", str(tmp_file),
            url,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        http_code = (res.stdout or "").strip()
        if http_code == "416":
            tmp_file.unlink(missing_ok=True)
            raise RuntimeError(f"HTTP 416 Range Not Satisfiable on part{st.part_idx} range {cur_pos}-{end} (total={st.total_size})")

        got_len = tmp_file.stat().st_size if tmp_file.exists() else 0
        if 0 < got_len <= rem_expected:
            data = tmp_file.read_bytes()
            tmp_file.unlink(missing_ok=True)
            st.write_slice(data, cur_pos)
            cur_pos += got_len
            with _state_lock:
                _live_partial_bytes += got_len
                chunk_saved_in_partial += got_len
            empty_failures = 0
        else:
            tmp_file.unlink(missing_ok=True)
            empty_failures += 1
            time.sleep(min(30.0, 3.0 * empty_failures))

    with _state_lock:
        _live_partial_bytes -= chunk_saved_in_partial
    is_complete = st.mark_chunk_complete(c_idx)
    return st.part_idx, c_idx, is_complete


def main() -> int:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(TMP_CHUNK_DIR, ignore_errors=True)
    TMP_CHUNK_DIR.mkdir(parents=True, exist_ok=True)

    states: dict[int, ShardState] = {}
    per_shard_queues: dict[int, list[int]] = {}
    for p_idx in SHARD_ORDER:
        sz, md5_hex = SHARDS[p_idx]
        st = ShardState(p_idx, sz, md5_hex)
        states[p_idx] = st
        if not st.already_extracted:
            if len(st.done_chunks) == st.n_chunks:
                st.finalize_and_extract()
            else:
                rem = [c_idx for c_idx in range(st.n_chunks) if c_idx not in st.done_chunks]
                if rem:
                    per_shard_queues[p_idx] = rem

    # Interleave chunks round-robin across remaining shards so workers spread evenly across Zenodo EOS FST nodes
    work_items: list[tuple[ShardState, int]] = []
    max_len = max((len(q) for q in per_shard_queues.values()), default=0)
    active_p = list(per_shard_queues.keys())
    for k in range(max_len):
        for p_idx in active_p:
            q = per_shard_queues[p_idx]
            if k < len(q):
                work_items.append((states[p_idx], q[k]))

    tot_target = sum(sz for sz, _ in SHARDS.values())
    init_bytes = sum(st.completed_bytes() for st in states.values())
    n_init_rdy = sum(1 for s in states.values() if s.already_extracted)
    print(
        f"Zero-loss HTTP-206 downloader initialized: {init_bytes/1e9:.2f} / {tot_target/1e9:.2f} GB ({n_init_rdy}/18 HDF5 ready), "
        f"{len(work_items)} chunks (16 MB each) queued across {MAX_WORKERS} workers.",
        flush=True,
    )

    t0 = time.time()
    extract_pool = ThreadPoolExecutor(max_workers=1)
    extract_futs = []

    if work_items:
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as pool:
            fut_map = {pool.submit(download_chunk_zeroloss, st, c_idx): (st.part_idx, c_idx) for st, c_idx in work_items}

            def monitor() -> None:
                while any(not f.done() for f in fut_map):
                    time.sleep(60)
                    with _state_lock:
                        lp = _live_partial_bytes
                    cur_b = sum(s.completed_bytes() for s in states.values()) + lp
                    n_rdy = sum(1 for s in states.values() if s.already_extracted)
                    dt = max(time.time() - t0, 1.0)
                    net_rate = max(0.0, (cur_b - init_bytes) / dt / 1e6)
                    pct = 100.0 * cur_b / tot_target
                    rem_min = ((tot_target - cur_b) / max((cur_b - init_bytes) / dt, 1e4)) / 60.0
                    print(
                        f"[{dt/60:5.1f}m] {cur_b/1e9:5.2f} / {tot_target/1e9:.2f} GB ({pct:5.1f}%), "
                        f"{n_rdy}/18 HDF5 ready, net {net_rate:.2f} MB/s, ETA ~{rem_min:.0f}m",
                        flush=True,
                    )

            mon_thread = threading.Thread(target=monitor, daemon=True)
            mon_thread.start()

            for fut in as_completed(fut_map):
                p_idx, _, is_complete = fut.result()
                if is_complete:
                    extract_futs.append(extract_pool.submit(states[p_idx].finalize_and_extract))

    for ef in extract_futs:
        ef.result()
    extract_pool.shutdown(wait=True)
    shutil.rmtree(TMP_CHUNK_DIR, ignore_errors=True)

    print("\nAll 18 CODE-15% HDF5 shards verified! Assembling full 345,779-exam table & running longitudinal/QTc models...", flush=True)
    subprocess.run([sys.executable, "-I", str(REPO_ROOT / "code" / "preprocessing" / "extract_code15_full_r1.py")], check=True)
    subprocess.run([sys.executable, "-I", str(REPO_ROOT / "code" / "analysis" / "run_code15_longitudinal_and_qtc.py")], check=True)
    print(f"Complete CODE-15% raw download + 345,779-exam extraction + longitudinal/QTc modeling finished in {(time.time()-t0)/60:.1f} min!", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
