#!/bin/sh
# Run from reports/. Check the entire archived payload, including the stdout.
set -eu
cd ..
for id in C E J; do
    case "$id" in
        J) replay=first-K-portable/ ;;
        *) replay=first-G-portable/$id- ;;
    esac
    for file in first-"$id"-native/actual-*.stdout first-"$id"-native/data/*; do
        other=$replay${file#*/}
        cmp "$file" "$other"
        sha256sum "$file" "$other"
    done
done
