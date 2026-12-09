#!/usr/bin/env python3
"""Exercise the strict stream, indexing and manifest checks."""

import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def verify(proposer, checker):
    raw = subprocess.check_output([proposer, "512", "0", "1", "4"])
    assert len(raw) == 28 + 4 * 40

    def check(data, *arguments):
        return subprocess.run([checker, *arguments], input=data, capture_output=True)

    passed = check(raw)
    assert passed.returncode == 0
    result = json.loads(passed.stdout)
    assert result["expected_pairs"] == result["arb_certified_pairs"] == 4
    corruptions = {
        "bad_magic": b"NO" + raw[2:],
        "truncated": raw[:-1],
        "trailing": raw + b"\x00",
        "swapped": raw[:28] + raw[68:108] + raw[28:68] + raw[108:],
        "duplicate": raw[:68] + raw[28:68] + raw[108:],
        "too_small_count": raw[:20] + (3).to_bytes(8, "little") + raw[28:],
        "wrong_shard": raw[:12] + (1).to_bytes(4, "little") + raw[16:],
    }
    for data in corruptions.values():
        assert check(data).returncode != 0
    zero_center = raw[:36] + bytes(32) + raw[68:]
    pending = check(zero_center)
    assert pending.returncode == 0
    row = json.loads(pending.stdout)
    assert row["unresolved"] == [[1, 2, 1]] and row["arb_certified_pairs"] == 3

    with TemporaryDirectory() as tmp:
        manifest = Path(tmp) / "supports.txt"
        manifest.write_text("1 2\n1 3\n")
        subset = subprocess.check_output([proposer, "--subset", "512", manifest])
        assert check(subset).returncode != 0
        accepted = check(subset, manifest)
        assert accepted.returncode == 0 and json.loads(accepted.stdout)["subset"]
        for malformed in ("1 2\n1 4\n", "1 2\n1 2\n", "1 3\n1 2\n", "1 429496729600\n"):
            manifest.write_text(malformed)
            assert check(subset, manifest).returncode != 0
    return {"incorrect_binary_streams_rejected": len(corruptions), "invalid_manifests_rejected": 4,
            "zero_center_reported_unresolved": True, "canonical_subset_accepted": True}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proposer", type=Path)
    parser.add_argument("checker", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.proposer, args.checker), indent=2))
