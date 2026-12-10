# Spectral Rigidity of Algebraic Power Bases

This package accompanies the manuscript of the same title by Wojciech Michałowski. The finite proof is exhaustive through core degree 4096. The uniform phase certificate begins at degree 8192, where the package also includes the results of a complete point-by-point check in Arb. The acceptance predicates use exact arithmetic or real and complex ball enclosures. The native search for proposed disk centers can use ordinary floating-point arithmetic.

## Archived copy

The manuscript and release v1.2 of this package are archived at Zenodo under DOI [10.5281/zenodo.25039132](https://doi.org/10.5281/zenodo.25039132). The DOI [10.5281/zenodo.25039131](https://doi.org/10.5281/zenodo.25039131) resolves to the latest archived version. Release v1.3 adds this section and otherwise changes only the checksum of this file. The manuscript cites release v1.2.

## Package contents

| Path | Contents |
| --- | --- |
| `manuscript.pdf` | Manuscript |
| `manuscript/` | LaTeX source and proof sections |
| `checks/` | Exact relation coverage and the final rational endpoint check |
| `checks/finite/` | Native witness producer, independent Arb verifier, finite certificate finalizer and the Arb check of the sparse families removed analytically |
| `certificates/geometry/` and `certificates/proof/` | Source routines for exact enumeration, interval estimates and candidate generation |
| `evidence/` | Reference outputs for the finite degrees and the uniform proof |
| `SHA256SUMS` | Checksums of the package files |

## Reproduction

Use Python 3.12 with `python-flint` and NumPy and C11 and C++20 compilers. The integer checker needs the `__int128` extension. The reference replay used python-flint 0.9.0. The optional manuscript build uses Tectonic. All commands below run from the root of the extracted package.

### Build the native checkers

For a system FLINT 3 installation, check that `pkg-config --modversion flint` succeeds. Package managers can supply the library and headers. On macOS with Homebrew, the packages are `flint` and `pkgconf`. If FLINT was installed under a separate prefix, include its `lib/pkgconfig` directory in `PKG_CONFIG_PATH`.

```sh
python3 -B checks/finite/build.py --proof-dir certificates/proof --output native-checkers
```

On macOS, the source-header alternative uses the `python-flint==0.9.0` wheel with bundled FLINT 3.6.0, Apple Command Line Tools, and preinstalled Homebrew `gmp`, `mpfr` and `m4`. The script downloads the official FLINT 3.6.0 archive, checks the pinned SHA-256 digest and configures the headers in the supplied directory. It links the C verifier against the matching wheel library. It accepts `DYADIC_DEVELOPER_DIR` and `DYADIC_HOMEBREW_PREFIX` for nonstandard installations.

```sh
sh checks/finite/build-macos-wheel.sh certificates/proof native-checkers flint-build-deps
```

### Verify the computations

```sh
shasum -a 256 -c SHA256SUMS
python3 -B checks/finite/verify-sparse-proof-constants.py
python3 -B certificates/proof/verify-degrees-2-4-8.py
python3 -B certificates/geometry/certify-dyadic.py 16 32 64
python3 -B checks/finite/verify-format.py native-checkers/propose native-checkers/verify-arb
for degree in 128 256; do
  python3 -B checks/finite/replay.py "$degree" "finite-$degree" \
    --geometry-dir certificates/geometry
done
for degree in 512 1024 2048 4096 8192; do
  python3 -B checks/finite/replay.py "$degree" "finite-$degree" \
    --proposer native-checkers/propose --checker native-checkers/verify-arb --workers 2
done
python3 -B checks/finite/verify-sparse-families.py 256 512 1024 2048 4096 8192 --output sparse-families
python3 -B checks/verify-phase.py certificates/proof uniform-8192
(cd manuscript && tectonic dyadic-spectral-rigidity.tex)
```

Use fresh output directories for confirmation runs. The finite builder lists further options for specific headers, library and SDK paths. Pass a compiler and optional SDK arguments directly to `verify-phase.py` using `--cxx`. The exhaustive point check at 8192 corroborates the uniform argument at its first degree. The finite certificate lists the number of tested reciprocal pairs and records every support that needed a second search. The phase logs record exact relation counts and final coverage of both orientations. Runtime and proposed centers can vary with platform. [Native replay provenance](evidence/native-replay/README.md)

The stream verifier covers the two tetranomial families that remain after Section 3 of the manuscript. `verify-sparse-families.py` cross-checks the three families removed analytically in the six dyadic core degrees from 256 through 8192. It certifies an outer and an inner root for every primitive trinomial, negative-constant tetranomial and mixed-sign tetranomial with complementary exponents. It compares the residue-zero row norms and tests the constants from Section 3. The analytic proof applies throughout the finite and infinite ranges. The script exits with failure if any exclusion or additional constant check fails. The reference outputs round each reported lower bound down on conversion from Arb. Runtime and the last digits of the bounds can vary. [Sparse-family outputs](evidence/finite/sparse-families/)

For prior work and the exact scope of the literature check, see `priority-and-citations.md`. The article uses the spectral condition number throughout.

## License

The programs and their reference outputs in `checks/`, `certificates/` and `evidence/` are under the MIT License in `LICENSE`. The manuscript and the documentation are under the Creative Commons Attribution 4.0 International License, as stated in `LICENSE-TEXT.md`.
