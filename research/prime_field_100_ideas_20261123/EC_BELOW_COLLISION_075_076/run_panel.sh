#!/bin/sh
set -u
root=research/prime_field_100_ideas_20261123/EC_BELOW_COLLISION_075_076
for target in 0 1 2 3; do
  for seed in 0 1 2; do
    for kind in walk independent; do
      name=t${target}_s${seed}_${kind}
      timeout 60 /tmp/ec_below_collision_075_076_20261128.bin "$target" "$seed" "$kind" > "$root/$name.stdout" 2> "$root/$name.stderr"
      status=$?
      printf '%s\n' "$status" > "$root/$name.exit"
      if [ "$status" -ne 0 ]; then
        printf 'failed %s exit=%s\n' "$name" "$status"
        exit "$status"
      fi
      printf 'completed %s\n' "$name"
    done
  done
done
