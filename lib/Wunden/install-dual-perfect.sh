#!/usr/bin/env bash
# Build the optional HAP helper on Linux. No root privileges required.
set -euo pipefail

version=v0.1.0
revision=013a6ea137fd3ded86483b32a0c18ef3d3a1d915
nauty=cb9dc822f9d1aa3a02b1dcb7a18dd9609d838b1e
program=PERF_DualPerfectComputation
prefix=$HOME/.local

usage() {
    echo "Usage: $0 [--prefix DIR]"
    echo "Install $program $version into DIR/bin (default: ~/.local/bin)."
    echo "Requires Git, Make, CMake >= 3.18, C and C++20 compilers, Eigen3, GMP and Boost Serialization."
    echo "Debian/Ubuntu: sudo apt install git build-essential cmake libeigen3-dev libgmp-dev libboost-serialization-dev"
}
case $# in
    0) ;;
    1) if [[ $1 == --help || $1 == -h ]]; then usage; exit 0; fi; usage >&2; exit 2 ;;
    2) if [[ $1 != --prefix || -z $2 ]]; then usage >&2; exit 2; fi; prefix=$2 ;;
    *) usage >&2; exit 2 ;;
esac
for tool in git make cmake ctest cc c++ install mktemp; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; usage >&2; exit 1; }
done
mkdir -p -- "$prefix/bin"
bindir=$(cd -- "$prefix/bin" && pwd -P)
dest=$bindir/$program
if [[ ! -w $bindir || -d $dest ]]; then
    echo "Cannot install to $dest. Choose a writable --prefix." >&2
    exit 1
fi
work=$(mktemp -d)
pending=
cleanup() {
    if [[ -n $pending ]]; then rm -f -- "$pending"; fi
    rm -rf -- "$work"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
echo "Downloading dual-perfect $version and nauty..."
git clone --quiet --depth 1 --branch "$version" https://github.com/fred1728/dual-perfect.git "$work/source"
if [[ $(git -C "$work/source" rev-parse HEAD) != "$revision" ]]; then
    echo "Unexpected commit for $version. Stopping before build." >&2
    exit 1
fi
git init -q "$work/nauty"
git -C "$work/nauty" fetch --quiet --depth 1 https://github.com/MathieuDutSik/nauty.git "$nauty"
git -C "$work/nauty" checkout --quiet --detach "$nauty"

cmake -S "$work/source" -B "$work/build" \
    -DNAUTY_INCLUDE="$work/nauty" -DNAUTY_LIB="$work/nauty/.libs/libnauty.a"
echo "Building nauty..."
(cd "$work/nauty" && ./configure && make -j2 libnauty.la)
echo "Building and testing $program..."
cmake --build "$work/build"
(cd "$work/build" && ctest --output-on-failure)
pending=$(mktemp "$bindir/.$program.XXXXXXXX")
install -m 755 "$work/build/$program" "$pending"
mv -fT -- "$pending" "$dest"
pending=
echo "Installed $version at $dest"
if [[ $(type -P "$program" || true) != "$dest" ]]; then
    echo 'Before starting GAP, run this in your shell:'
    printf 'export PATH=%q:"$PATH"\n' "$bindir"
fi
