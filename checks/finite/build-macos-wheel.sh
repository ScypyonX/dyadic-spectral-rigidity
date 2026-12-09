#!/bin/sh
# Build the proof executables using the FLINT library in a macOS python-flint wheel.
set -eu
if [ "$#" -ne 3 ] || [ "$(uname -s)" != Darwin ]; then
    printf 'Usage on macOS: sh build-macos-wheel.sh PROOF_DIRECTORY NEW_BIN_DIRECTORY NEW_DEPS_DIRECTORY\n' >&2
    exit 2
fi
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
prove_dir=$1
output_dir=$2
mkdir -- "$3"
dependency_dir=$(CDPATH= cd -- "$3" && pwd)
flint_archive="$dependency_dir/flint-3.6.0.tar.gz"
flint_source="$dependency_dir/flint-3.6.0"
flint_digest=b95e2c7792f5eea4a1c8d2d42c4098434756832e57a094b295eb5dfdc9b4c36b
curl -fLSs 'https://github.com/flintlib/flint/releases/download/v3.6.0/flint-3.6.0.tar.gz' -o "$flint_archive"
printf '%s  %s\n' "$flint_digest" "$flint_archive" | shasum -a 256 -c -
tar -xzf "$flint_archive" -C "$dependency_dir"
wheel_library=$(python3 -B - <<'PY'
from pathlib import Path
import flint

if flint.__version__ != '0.9.0' or flint.__FLINT_VERSION__ != '3.6.0':
    raise SystemExit('Use the python-flint 0.9.0 wheel with FLINT 3.6.0.')
package = Path(flint.__file__).resolve().parent
library, = (package / '.dylibs').glob('libflint.*.dylib')
print(library)
PY
)
clt_dir=${DYADIC_DEVELOPER_DIR:-/Library/Developer/CommandLineTools}
cc_bin="$clt_dir/usr/bin/clang"
cxx_bin="$clt_dir/usr/bin/clang++"
sdk_dir="$clt_dir/SDKs/MacOSX.sdk"
if [ "$(uname -m)" = arm64 ]; then
    default_brew=/opt/homebrew
else
    default_brew=/usr/local
fi
brew_dir=${DYADIC_HOMEBREW_PREFIX:-$default_brew}
gmp_dir="$brew_dir/opt/gmp"
mpfr_dir="$brew_dir/opt/mpfr"
m4_dir="$brew_dir/opt/m4"
test -r "$gmp_dir/include/gmp.h" && test -r "$mpfr_dir/include/mpfr.h" && test -x "$m4_dir/bin/m4" || {
    printf 'Install the Homebrew gmp, mpfr and m4 packages or set DYADIC_HOMEBREW_PREFIX.\n' >&2
    exit 2
}
wheel_name=$("$clt_dir/usr/bin/otool" -D "$wheel_library" | sed -n '2p')
test -n "$wheel_name"
(
    cd -- "$flint_source"
    PATH="$m4_dir/bin:$PATH" CC="$cc_bin" SDKROOT="$sdk_dir" \
        ./configure --with-gmp="$gmp_dir" --with-mpfr="$mpfr_dir" > "$dependency_dir/configure.log"
)
CC="$cc_bin" CXX="$cxx_bin" python3 -B "$here/build.py" --proof-dir "$prove_dir" --output "$output_dir" \
    --sysroot "$sdk_dir" --flint-include "$flint_source/src" --flint-include "$gmp_dir/include" \
    --flint-include "$mpfr_dir/include" --flint-source-layout --flint-library "$wheel_library" \
    --wheel-install-name "$wheel_name"
