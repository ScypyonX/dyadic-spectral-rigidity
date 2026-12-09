#!/usr/bin/env python3
"""Regenerate one degree with exhaustive final Arb acceptance."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from flint import ctx

from assemble import assemble


def shard(propose, checker, n, i, workers, out, manifest):
    args = [propose, str(n), str(i), str(workers)] if manifest is None else [propose, "--subset", str(n), manifest]
    verify = [checker] if manifest is None else [checker, manifest]
    target = out / f"shard-{i}.json"
    with target.open("xb") as result, (out / f"shard-{i}.stderr").open("xb") as log:
        producer = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=log)
        try:
            consumer = subprocess.Popen(verify, stdin=producer.stdout, stdout=result, stderr=log)
        finally:
            producer.stdout.close()
        status = consumer.wait(), producer.wait()
        if status != (0, 0):
            raise RuntimeError(f"Shard {i} failed: verifier/proposer exit {status}")
    return json.loads(target.read_text())


def main(args):
    args.output.mkdir()
    n = args.degree
    begin = perf_counter()
    if n in (128, 256) and args.manifest is None:
        program = args.geometry_dir / "certify-dyadic.py"
        extra = ["--pruned-256"] if n == 256 else []
        call = [sys.executable, "-B", program, "--sparse-roots", *extra, str(n)]
        env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}
        with (args.output / "certificate.json").open("xb") as result:
            subprocess.run(call, check=True, stdout=result, env=env)
        certificate = json.loads((args.output / "certificate.json").read_text())
        assert certificate["degree"] == n and not certificate["unresolved"]
        elapsed = {"authoritative_replay_seconds": perf_counter() - begin}
    else:
        workers = 1 if args.manifest else args.workers
        with ThreadPoolExecutor(max_workers=workers) as executor:
            futures = [executor.submit(shard, args.proposer, args.checker, n, i, workers,
                                       args.output, args.manifest) for i in range(workers)]
            rows = [future.result() for future in futures]
        after_stream = perf_counter()
        ctx.prec = 128
        manifest = [tuple(map(int, row.split())) for row in args.manifest.read_text().splitlines()] if args.manifest else None
        certificate = assemble(n, rows, manifest)
        with (args.output / "certificate.json").open("x") as result:
            print(json.dumps(certificate, indent=2), file=result)
        elapsed = {"stream_seconds": after_stream - begin, "fallback_seconds": perf_counter() - after_stream}
    (args.output / "timings.json").write_text(json.dumps(elapsed, indent=2) + "\n")
    print(json.dumps({"degree": n, **elapsed}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degree", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("--geometry-dir", type=Path)
    parser.add_argument("--proposer", type=Path)
    parser.add_argument("--checker", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if not 128 <= args.degree <= 262144 or args.degree & (args.degree - 1) or not 1 <= args.workers <= 32:
        parser.error("degree must be dyadic in [128,262144]; workers must be in [1,32]")
    if args.degree in (128, 256) and args.manifest is None:
        if args.geometry_dir is None:
            parser.error("--geometry-dir is required for 128 and 256 without a manifest")
    elif args.proposer is None or args.checker is None:
        parser.error("--proposer and --checker are required for stream verification")
    for arg in ("proposer", "checker"):
        path = getattr(args, arg)
        if path is not None:
            setattr(args, arg, path.resolve())
    main(args)
