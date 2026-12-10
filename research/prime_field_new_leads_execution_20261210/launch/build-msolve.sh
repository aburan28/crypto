#!/usr/bin/env bash
# Build the pinned external msolve reference in the EKS runtime's OS.
set -euo pipefail
[[ $# == 2 ]] || { echo 'Usage: build-msolve.sh OUTPUT_DIR REVISION' >&2; exit 2; }
output=$(realpath "$1")
revision=$2
[[ "$revision" =~ ^[a-f0-9]{40}$ ]]
mkdir -p "$output"
DOCKER=${DOCKER:-docker}
$DOCKER run --rm \
  --volume "$output:/out" \
  --env REVISION="$revision" \
  amazonlinux:2023 \
  bash -euo pipefail -c '
    dnf install -y -q gcc gcc-c++ make git autoconf automake libtool gmp-devel mpfr-devel diffutils
    git clone -q --depth 1 --branch v3.0.1 https://github.com/flintlib/flint.git /flint
    cd /flint
    ./bootstrap.sh
    ./configure --disable-shared
    make -j2
    make install
    ldconfig
    git clone -q https://github.com/algebraic-solving/msolve.git /src
    git -C /src fetch -q --depth 1 origin "$REVISION"
    git -C /src checkout -q FETCH_HEAD
    cd /src
    ./autogen.sh
    ./configure --disable-shared
    make -j2
    install -m755 msolve /out/msolve
    mkdir -p /out/runtime
    ldd msolve
    for library in $(ldd msolve | awk '/=> \// {print $3}'); do
      case "$library" in
        *libmpfr.so*|*libgmp.so*|*libgomp.so*|*libstdc++.so*|*libgcc_s.so*)
          cp -L "$library" /out/runtime/
          ;;
      esac
    done
    git rev-parse HEAD > /out/source-revision.txt
  '
test "$(cat "$output/source-revision.txt")" = "$revision"
sha256sum "$output/msolve" > "$output/msolve.sha256"
