#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=$1
mkdir -p "$out"
# Export the reusable routines preceding the historical CLI, without editing
# the frozen source in its historical evidence directory.
sed '/^int main(/,$d' "$src/../census.cc" > "$out/census_support.hh"
c++ -std=c++20 -O2 -Wall -Wextra -Wpedantic -Werror -I "$out"     "$src/coordinate.cc" -o "$out/coordinate"
