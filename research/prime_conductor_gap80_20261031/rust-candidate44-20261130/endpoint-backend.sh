# Source this helper from the guarded endpoint/analysis driver.
check_endpoint_backend() {
  local out=$1 expected file actual
  local compiled_source=f13aa43879aa642f9f23e895d0d009bbb45655c4
  printf 'compiled_endpoint_source=%s\n' "$compiled_source" > "$out/endpoint-compiled-source.txt"
  while read -r expected file; do
    case "$file" in
      src/*|research/prime_conductor_gap80_20261031/rust-bench-20261130/*)
        actual=$(git show "$compiled_source:$file" | sha256sum | cut -d' ' -f1)
        test "$actual" = "$expected" || { echo "frozen endpoint source mismatch: $file" >&2; return 2; }
        printf '%s@%s: OK\n' "$file" "$compiled_source" >> "$out/backend-check.txt" ;;
      *) printf '%s  %s\n' "$expected" "$file" | sha256sum -c - >> "$out/backend-check.txt" ;;
    esac
  done < research/prime_conductor_gap80_20261031/rust-bench-20261130/backend.sha256
}
