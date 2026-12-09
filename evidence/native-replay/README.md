# Native replay provenance

The original reference outputs predate a change to the optional subset manifest reader and the addition of a choice between FLINT header layouts. The complete-stream replay below uses the supplied sources and works directly from the expected support indices.

The native programs were rebuilt from the package sources after a new download and configuration of FLINT 3.6.0 headers. The library was from the matching python-flint 0.9.0 wheel. The commands below run from the package root on the macOS wheel configuration.

```sh
sh checks/finite/build-macos-wheel.sh certificates/proof native-checkers flint-build-deps
python3 -B checks/finite/verify-format.py native-checkers/propose native-checkers/verify-arb
for degree in 512 1024 2048 4096 8192; do
  python3 -B checks/finite/replay.py "$degree" "finite-$degree" \
    --proposer native-checkers/propose --checker native-checkers/verify-arb --workers 2
  for entry in certificate.json shard-0.json shard-1.json; do
    cmp "finite-$degree/$entry" "evidence/finite/arb-$degree/$entry"
  done
done
```

All fifteen `cmp` comparisons succeeded. The reference certificates and original timing records remain in their original locations. The source hashes, output checksums and separate replay timings are in [manifest.json](manifest.json). The negative tests are in [format-validation.json](format-validation.json). The replay timings describe this run and will vary with machine load.
