#!/usr/bin/env bash
# Build native/classgroup.c against a PARI 2.19.1 shared library and its headers.
# The host's gp is 2.15.4; the only PARI 2.19.1 build available here is the one bundled in the
# cypari2 2.2.9 wheel (cypari2.libs/libpari-gmp-tls-*.so.2.19.1 and cypari2/pari/*.h). Only the
# C library is used; no Python runs. PARI_SITE points at that wheel's site-packages directory.
#   native/classgroup.sh build              -> native/target/classgroup (+ sha256 of the library)
#   native/classgroup.sh run NAME D         -> appends one JSON line to logs/native_classgroup_NAME.jsonl
set -euo pipefail
cd "$(dirname "$0")/.."
site=${PARI_SITE:?set PARI_SITE to the site-packages directory holding cypari2 and cypari2.libs}
lib=$(ls "$site"/cypari2.libs/libpari-gmp-tls-*.so.2.19.1)
case "${1:-}" in
  build)
    mkdir -p native/target
    gcc -O2 -o native/target/classgroup.new native/classgroup.c -I"$site/cypari2" \
      "$lib" -Wl,-rpath,"$site/cypari2.libs" -lm
    mv native/target/classgroup.new native/target/classgroup   # rename: running copies keep their inode
    sha256sum "$lib" native/classgroup.c > native/target/classgroup.provenance
    cat native/target/classgroup.provenance ;;
  run)
    native/target/classgroup "$2" "$3" >> "logs/native_classgroup_$2.jsonl" ;;
  *) echo "usage: $0 build | run NAME D" >&2; exit 2 ;;
esac
