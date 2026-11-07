#!/usr/bin/env python3
"""Run sv-caller over whole chromosomes as padded BAM tiles; no truth coordinates used.

Tile cores have unique ownership of calls by VCF anchor (POS-1). The raw VCF from
 each successful caller invocation is retained, as is the owned-per-core VCF.
Tile BAMs are removed only after caller success, VCF validation, ownership extraction,
and a durable success manifest update. Failed tile BAMs/logs remain for diagnosis.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import math
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

PIPELINE_VERSION = "2"
MANIFEST_NAME = "run-manifest.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def stat_identity(path: Path) -> dict:
    st = path.stat()
    return {"path": str(path.resolve()), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def atomic_json(path: Path, value: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".partial")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def bam_contigs(samtools: str, bam: Path) -> dict[str, int]:
    p = subprocess.run([samtools, "view", "-H", str(bam)], check=True,
                       text=True, stdout=subprocess.PIPE)
    result = {}
    for line in p.stdout.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        fields = dict(x.split(":", 1) for x in line.split("\t")[1:] if ":" in x)
        if "SN" in fields and "LN" in fields:
            result[fields["SN"]] = int(fields["LN"])
    if not result:
        raise RuntimeError("could not find @SQ SN/LN entries in BAM header")
    return result


def write_owned_vcf(raw_vcf: Path, owned_vcf: Path, contig: str,
                    core_start: int, core_end: int) -> int:
    header = []
    count = 0
    seen = {}
    with raw_vcf.open("rt") as inp, owned_vcf.open("wt") as out:
        for line in inp:
            if line.startswith("#"):
                header.append(line)
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise RuntimeError(f"malformed VCF record in {raw_vcf}: {line[:160]!r}")
            if fields[0] != contig:
                continue
            anchor0 = int(fields[1]) - 1
            if not core_start <= anchor0 < core_end:
                continue
            # IDs are stable across runs and independent of the source ID field.
            fingerprint = "\t".join(fields[:2] + fields[3:]).encode()
            digest = hashlib.sha256(fingerprint).hexdigest()[:20]
            duplicate_index = seen.get(digest, 0)
            seen[digest] = duplicate_index + 1
            fields[2] = f"sv_{digest}_{duplicate_index + 1}"
            out.write("\t".join(fields) + "\n")
            count += 1
    if not header or not any(x.startswith("#CHROM\t") for x in header):
        raise RuntimeError(f"caller output is not a complete VCF: {raw_vcf}")
    return count


class Runner:
    def __init__(self, args):
        self.args = args
        self.out = Path(args.out).resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        self.bam = Path(args.bam).resolve()
        self.reference = Path(args.reference).resolve()
        bai_candidates = [Path(str(self.bam) + ".bai"), self.bam.with_suffix(".bai")]
        self.bam_index = next((x.resolve() for x in bai_candidates if x.is_file()), None)
        if self.bam_index is None:
            raise FileNotFoundError(f"BAM index required; tried {bai_candidates}")
        fai = Path(str(self.reference) + ".fai")
        if not fai.is_file():
            raise FileNotFoundError(f"reference FASTA index required: {fai}")
        self.fai = fai.resolve()
        self.caller = Path(args.caller).resolve()
        self.lock = threading.Lock()
        self.samtools = shutil.which(args.samtools) or args.samtools
        self.bcftools = shutil.which(args.bcftools) or args.bcftools
        self.prlimit = shutil.which("prlimit")
        if not self.prlimit:
            raise RuntimeError("GNU prlimit is required to enforce the caller address-space cap")
        for path in (self.bam, self.reference, self.caller):
            if not path.is_file():
                raise FileNotFoundError(path)
        self.lengths = bam_contigs(self.samtools, self.bam)
        fai_lengths = {}
        with self.fai.open("rt") as fai_in:
            for line in fai_in:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 2:
                    fai_lengths[fields[0]] = int(fields[1])
        missing_ref = [c for c in args.contig if c not in fai_lengths]
        if missing_ref:
            raise ValueError(f"requested contig(s) absent from reference .fai: {missing_ref}")
        mismatched = {c: (self.lengths.get(c), fai_lengths[c]) for c in args.contig
                      if self.lengths.get(c) != fai_lengths[c]}
        if mismatched:
            raise ValueError(f"BAM/reference contig length mismatch: {mismatched}")
        missing = [c for c in args.contig if c not in self.lengths]
        if missing:
            raise ValueError(f"requested contig(s) absent from BAM header: {missing}")
        self.tiles = []
        for contig in args.contig:
            length = self.lengths[contig]
            core_start = args.start
            core_end = length if args.end is None else args.end
            if not 0 <= core_start < core_end <= length:
                raise ValueError(f"invalid core scope {core_start}:{core_end} for {contig}")
            for start in range(core_start, core_end, args.tile_size):
                end = min(start + args.tile_size, core_end)
                pad_start = max(0, start - args.padding)
                pad_end = min(length, end + args.padding)
                self.tiles.append({"contig": contig, "start": start, "end": end,
                                   "pad_start": pad_start, "pad_end": pad_end})
        self.bam_id = stat_identity(self.bam)
        self.bam_index_id = stat_identity(self.bam_index)
        self.ref_id = stat_identity(self.reference)
        self.fai_id = stat_identity(self.fai)
        self.caller_sha = sha256_file(self.caller)
        self.models = {c: (args.insert_median, args.insert_sigma) for c in args.contig}
        for spec in args.insert_model:
            try:
                contig, values = spec.split("=", 1)
                median_text, sigma_text = values.split(",", 1)
                median, sigma = float(median_text), float(sigma_text)
            except ValueError as e:
                raise ValueError(f"invalid --insert-model {spec!r}; expected contig=median,sigma") from e
            if contig not in self.models or not all(math.isfinite(v) and v > 0 for v in (median, sigma)):
                raise ValueError(f"invalid --insert-model {spec!r}; contig must be requested and values positive")
            self.models[contig] = (median, sigma)
        self.config = {
            "pipeline_version": PIPELINE_VERSION,
            "bam": self.bam_id,
            "bam_index": self.bam_index_id,
            "reference": self.ref_id,
            "reference_fai": self.fai_id,
            "caller": str(self.caller),
            "caller_sha256": self.caller_sha,
            "samtools": self.samtools,
            "bcftools": self.bcftools,
            "contigs": args.contig,
            "contig_lengths_from_bam_header": {c: self.lengths[c] for c in args.contig},
            "core_start": args.start,
            "core_end": args.end,
            "tile_size": args.tile_size,
            "padding": args.padding,
            "insert_models_by_contig": {c: self.models[c] for c in args.contig},
            "read_length": args.read_length,
            "min_sv_len": args.min_sv_len,
            "sample": args.sample,
            "as_limit_gb": args.as_limit_gb,
        }
        self.config_sha = hashlib.sha256(json.dumps(
            self.config, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        self.manifest_path = self.out / MANIFEST_NAME
        self.manifest = self._load_manifest()

    def _load_manifest(self):
        if self.manifest_path.exists():
            old = json.loads(self.manifest_path.read_text())
            if old.get("config_sha256") != self.config_sha:
                raise RuntimeError("existing manifest has different inputs/options; use a new output directory")
            return old
        return {"config": self.config, "config_sha256": self.config_sha,
                "created_unix": time.time(), "tiles": {}}

    def save_manifest(self):
        with self.lock:
            atomic_json(self.manifest_path, self.manifest)

    def tile_id(self, tile):
        return f"{tile['contig']}.{tile['start']:012d}-{tile['end']:012d}"

    def run_tile(self, tile):
        tid = self.tile_id(tile)
        tdir = self.out / "tiles" / tid
        tdir.mkdir(parents=True, exist_ok=True)
        bam_tile = tdir / "reads.tile.bam"
        bam_partial = tdir / "reads.tile.bam.partial"
        raw_vcf = tdir / "caller.raw.vcf"
        owned_vcf = tdir / "caller.owned.vcf"
        log_path = tdir / "run.log"
        region = f"{tile['contig']}:{tile['pad_start'] + 1}-{tile['pad_end']}"
        extract_cmd = [self.samtools, "view", "-b", "-o", str(bam_partial), str(self.bam), region]
        median, sigma = self.models[tile["contig"]]
        caller_cmd = [self.prlimit, f"--as={int(self.args.as_limit_gb * 1024**3)}", "--",
                      str(self.caller), "call", "--bam", str(bam_tile),
                      "--reference", str(self.reference), "--out", str(raw_vcf),
                      "--insert-median", str(median),
                      "--insert-sigma", str(sigma),
                      "--read-length", str(self.args.read_length),
                      "--sample", self.args.sample,
                      "--min-sv-len", str(self.args.min_sv_len)]
        tile_command = {"extract": extract_cmd, "caller": caller_cmd,
                        "core": [tile["contig"], tile["start"], tile["end"]],
                        "padded": [tile["pad_start"], tile["pad_end"]],
                        "caller_sha256": self.caller_sha}
        cmd_sha = hashlib.sha256(json.dumps(tile_command, sort_keys=True,
                                             separators=(",", ":")).encode()).hexdigest()
        with self.lock:
            old = self.manifest["tiles"].get(tid, {})
            if (old.get("status") == "success" and old.get("command_sha256") == cmd_sha
                    and raw_vcf.is_file() and owned_vcf.is_file()
                    and old.get("raw_vcf_sha256") == sha256_file(raw_vcf)
                    and old.get("owned_vcf_sha256") == sha256_file(owned_vcf)):
                return {"tile": tid, "status": "resumed", "records": old.get("owned_records", 0)}
            self.manifest["tiles"][tid] = {"status": "running", "command_sha256": cmd_sha,
                                            "commands": tile_command, "started_unix": time.time()}
            atomic_json(self.manifest_path, self.manifest)
        started = time.time()
        try:
            with log_path.open("ab") as log:
                log.write(("\n=== extract: " + " ".join(extract_cmd) + " ===\n").encode())
                subprocess.run(extract_cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
                os.replace(bam_partial, bam_tile)
                log.write(("\n=== caller: " + " ".join(caller_cmd) + " ===\n").encode())
                log.flush()
                subprocess.run(caller_cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
            n_owned = write_owned_vcf(raw_vcf, owned_vcf, tile["contig"],
                                      tile["start"], tile["end"])
            completed = {"status": "success", "command_sha256": cmd_sha,
                         "commands": tile_command, "core": [tile["start"], tile["end"]],
                         "padded": [tile["pad_start"], tile["pad_end"]],
                         "raw_vcf": str(raw_vcf), "owned_vcf": str(owned_vcf),
                         "raw_vcf_sha256": sha256_file(raw_vcf),
                         "owned_vcf_sha256": sha256_file(owned_vcf),
                         "owned_records": n_owned, "log": str(log_path),
                         "finished_unix": time.time(), "wall_seconds": time.time() - started}
            with self.lock:
                self.manifest["tiles"][tid] = completed
                atomic_json(self.manifest_path, self.manifest)
            # Keep BAMs when any preceding operation failed; only successful tiles
            # reach this cleanup point, after the success manifest is safely written.
            bam_tile.unlink(missing_ok=True)
            return {"tile": tid, "status": "success", "records": n_owned}
        except Exception as e:
            with self.lock:
                current = self.manifest["tiles"].get(tid, {})
                current.update({"status": "error", "error": repr(e),
                                "tile_bam": str(bam_tile), "log": str(log_path),
                                "failed_unix": time.time()})
                self.manifest["tiles"][tid] = current
                atomic_json(self.manifest_path, self.manifest)
            raise

    def merge(self):
        missing = [self.tile_id(t) for t in self.tiles
                   if self.manifest["tiles"].get(self.tile_id(t), {}).get("status") != "success"]
        if missing:
            raise RuntimeError(f"tiles are incomplete: {missing[:10]}")
        owned = [self.out / "tiles" / self.tile_id(t) / "caller.owned.vcf" for t in self.tiles]
        merged = self.out / "caller.owned.merged.vcf"
        header = None
        with merged.open("wt") as out:
            for path in owned:
                with path.open("rt") as f:
                    for line in f:
                        if line.startswith("#"):
                            if header is None:
                                out.write(line)
                                if line.startswith("#CHROM\t"):
                                    header = True
                            continue
                        out.write(line)
        if header is None:
            raise RuntimeError("no VCF header found in owned tile outputs")
        sorted_vcf = self.out / "caller.chr.full.sorted.vcf.gz"
        sort_cmd = [self.bcftools, "sort", "-Oz", "-o", str(sorted_vcf), str(merged)]
        with (self.out / "merge.log").open("ab") as log:
            log.write(("\n=== " + " ".join(sort_cmd) + " ===\n").encode())
            subprocess.run(sort_cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
        index_cmd = [self.bcftools, "index", "-f", str(sorted_vcf)]
        subprocess.run(index_cmd, check=True)
        self.manifest["merge"] = {"status": "success", "command": sort_cmd,
                                  "command_sha256": hashlib.sha256(json.dumps(sort_cmd).encode()).hexdigest(),
                                  "vcf": str(sorted_vcf), "vcf_sha256": sha256_file(sorted_vcf),
                                  "finished_unix": time.time()}
        self.save_manifest()
        return sorted_vcf


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam", required=True, help="coordinate-sorted, indexed, whole-genome BAM")
    p.add_argument("--reference", required=True, help="exact GRCh38 reference used to align BAM")
    p.add_argument("--caller", required=True, help="frozen sv-caller executable")
    p.add_argument("--out", required=True, help="new or resumable output directory")
    p.add_argument("--contig", action="append", required=True,
                   help="requested full chromosome; repeat option (e.g. --contig chr19 --contig chr20)")
    p.add_argument("--start", type=int, default=0, help="optional 0-based core start, single contig only")
    p.add_argument("--end", type=int, help="optional exclusive core end, single contig only")
    p.add_argument("--insert-median", type=float, required=True)
    p.add_argument("--insert-sigma", type=float, required=True)
    p.add_argument("--insert-model", action="append", default=[], metavar="CONTIG=MEDIAN,SIGMA",
                   help="optional per-contig model override; repeat for multiple contigs")
    p.add_argument("--read-length", type=int, default=150)
    p.add_argument("--min-sv-len", type=int, default=50)
    p.add_argument("--tile-size", type=int, default=1_000_000)
    p.add_argument("--padding", type=int, default=250_000)
    p.add_argument("--workers", type=int, choices=(1, 2), default=2)
    p.add_argument("--as-limit-gb", type=float, default=3.0)
    p.add_argument("--sample", default="HG002")
    p.add_argument("--samtools", default="samtools")
    p.add_argument("--bcftools", default="bcftools")
    p.add_argument("--no-merge", action="store_true", help="run/resume tiles without final merge")
    args = p.parse_args()
    if args.tile_size <= 0 or args.padding < 0 or args.as_limit_gb <= 0:
        p.error("tile-size/as-limit must be positive and padding non-negative")
    if not all(math.isfinite(v) and v > 0 for v in (args.insert_median, args.insert_sigma, args.as_limit_gb)) or args.read_length <= 0 or args.min_sv_len <= 0:
        p.error("insert model and read length must be positive")
    if len(set(args.contig)) != len(args.contig):
        p.error("duplicate contigs would give overlapping ownership")
    if (args.start != 0 or args.end is not None) and len(args.contig) != 1:
        p.error("--start/--end require exactly one contig")
    runner = Runner(args)
    print(f"{len(runner.tiles)} chromosome tiles; workers={args.workers}; caller AS cap={args.as_limit_gb} GiB")
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(runner.run_tile, tile): tile for tile in runner.tiles}
        for future in concurrent.futures.as_completed(futures):
            tile = futures[future]
            try:
                result = future.result()
                print(f"{result['status']:8s} {result['tile']} owned_records={result['records']}", flush=True)
            except Exception as e:
                failures.append((tile, e))
                print(f"FAILED   {runner.tile_id(tile)}: {e}", file=sys.stderr, flush=True)
    if failures:
        raise SystemExit(f"{len(failures)} tile(s) failed; see per-tile run.log and {runner.manifest_path}")
    if not args.no_merge:
        print(f"merged VCF: {runner.merge()}")


if __name__ == "__main__":
    main()
