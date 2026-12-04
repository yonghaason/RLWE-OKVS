#!/usr/bin/env bash
# Build public dependencies and the protocol in an isolated, user-writable tree.
set -euo pipefail

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
variant=${1:-all}
if [[ $# -gt 1 || ! $variant =~ ^(all|prime|crt32)$ ]]; then
    echo "Usage: BUILD_DIR=... JOBS=4 scripts/build.sh [all|prime|crt32]" >&2
    exit 2
fi
cmake_options=(-DCMAKE_BUILD_TYPE=Release -DCMAKE_FIND_USE_PACKAGE_REGISTRY=OFF -DCMAKE_FIND_USE_SYSTEM_PACKAGE_REGISTRY=OFF)
jobs=${JOBS:-4}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || { echo "JOBS must be a positive integer" >&2; exit 2; }
mkdir -p -- "${BUILD_DIR:-$root/build}"
output=$(cd -- "${BUILD_DIR:-$root/build}" && pwd -P)
src="$output/deps/src"
obj="$output/deps/obj"
prefix="$output/deps/install"
mkdir -p -- "$src" "$obj" "$prefix"

# Fetch the exact revision. Subsequent builds reuse it without resetting changes.
checkout() {
    local dir=$1 url=$2 revision=$3
    if [[ ! -d "$dir/.git" ]]; then
        git init -q "$dir"
        git -C "$dir" remote add origin "$url"
    fi
    if ! git -C "$dir" cat-file -e "$revision^{commit}" 2>/dev/null; then
        git -C "$dir" fetch --depth=1 origin "$revision"
    fi
    git -C "$dir" checkout --quiet --detach "$revision"
}

install_cmake() {
    local source=$1 build=$2 dest=$3
    shift 3
    cmake -S "$source" -B "$build" "${cmake_options[@]}" \
        -DCMAKE_INSTALL_PREFIX="$dest" "$@"
    cmake --build "$build" --parallel "$jobs"
    cmake --install "$build"
}

checkout "$src/xxHash" https://github.com/Cyan4973/xxHash.git 82cead715cbfddd9e6093db8df95155077ce6e64
install_cmake "$src/xxHash/build/cmake" "$obj/xxhash" "$prefix/common" \
    -DBUILD_SHARED_LIBS=OFF -DXXHASH_BUILD_XXHSUM=OFF

checkout "$src/libOTe" https://github.com/osu-crypto/libOTe.git d5c01fcb6afdec6a01f7e7a1433ed8d86868c85a
git -C "$src/libOTe" submodule update --init --recursive --depth=1
install_cmake "$src/libOTe" "$src/libOTe/out/build/linux" "$prefix/common" \
    -DFETCH_AUTO=ON -DSUDO_FETCH=OFF -DPARALLEL_FETCH="$jobs" \
    -DENABLE_ALL_OT=ON -DENABLE_CIRCUITS=ON -DENABLE_LOGVOLE=OFF \
    -DENABLE_BOOST=ON -DFETCH_BOOST=ON -DENABLE_SODIUM=ON -DFETCH_SODIUM=ON

variants=("$variant")
if [[ $variant == all ]]; then variants=(prime crt32); fi
for current in "${variants[@]}"; do
    seal="$src/SEAL-$current"
    checkout "$seal" https://github.com/microsoft/SEAL.git 356f2e6dcc0520dc9fc14e98674d9a56cba6018c
    if [[ $current == crt32 ]]; then
        patch="$root/patches/seal-crt32.patch"
        if ! git -C "$seal" apply --reverse --check "$patch" 2>/dev/null; then
            git -C "$seal" apply "$patch"
        fi
    fi
    install_cmake "$seal" "$obj/seal-$current" "$prefix/seal-$current" \
        -DSEAL_USE_INTEL_HEXL=ON -DSEAL_BUILD_DEPS=ON
    cmake -S "$root" -B "$output/$current" "${cmake_options[@]}" \
        -DRLWE_VARIANT="$current" \
        -DSEAL_DIR="$prefix/seal-$current/lib/cmake/SEAL-4.4" \
        -DCMAKE_PREFIX_PATH="$prefix/seal-$current;$prefix/common"
    cmake --build "$output/$current" --parallel "$jobs"
done
