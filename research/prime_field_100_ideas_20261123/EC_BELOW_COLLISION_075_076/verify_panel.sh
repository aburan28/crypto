#!/bin/sh
set -u
root=research/prime_field_100_ideas_20261123/EC_BELOW_COLLISION_075_076
for target in 0 1 2 3; do
  for seed in 0 1 2; do
    for kind in walk independent; do
      name=t${target}_s${seed}_${kind}
      timeout 60 /tmp/ec_below_collision_verify_075_076_20261128.bin "$target" "$seed" "$kind" > "$root/$name.verify.stdout" 2> "$root/$name.verify.stderr"
      status=$?
      printf '%s\n' "$status" > "$root/$name.verify.exit"
      if [ "$status" -ne 0 ]; then
        printf 'failed %s verify_exit=%s\n' "$name" "$status"
        exit "$status"
      fi
      printf 'verified %s\n' "$name"
    done
  done
done
