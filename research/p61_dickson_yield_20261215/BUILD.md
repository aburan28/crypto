# Frozen executable record for the first public panel

The panel and rules are pinned at cf59e7ce5055b92881405e86cdb69a898e24a48f. This commit fixes both program sources before running either full panel. FROZEN binds seeds.csv and ranks.inc. Verify it and sources.sha256 and reuse.sha256 first. The file build.sha256 pins the four first-run hashes below. Executable hashes can depend on build paths, flags and compiler versions. Compare mathematical outputs by exact bytes.

Debian GNU/Linux 13 (trixie), x86-64, Intel Xeon Platinum 8573C, CPU quota 4, 16 GiB cgroup memory. Rust 1.100.1 (20ddd0171, LLVM 23.1.5), g++ Debian 14.2.0-19 and OpenMP. The seed extractor used rustc --edition 2021 -O -D warnings -C overflow-checks=yes seed.rs. From the study directory with Bash, GNU utilities and the listed compilers in PATH, the first run used these steps.

```sh
set -euo pipefail; d=$(mktemp -d);echo "$d";sha256sum -c FROZEN;sha256sum -c sources.sha256;base=../p61_dickson_coefficients_20261215
sed '/^use std::io/d; /^fn main()/,$d' ../p61_dickson_m7_20261127/p61_audit.rs > "$d/combined.rs"
sed '/^#\[derive(Default, Clone, Debug, PartialEq)\]/,$d' "$base/coefficients.rs" >> "$d/combined.rs"
sed -n '/^fn visit(/,/^fn first(/p' ../p61_dickson_batch_20261215/proof.rs | sed '$d' >> "$d/combined.rs"
cp seeds.csv "$d/"
cat image.rs >> "$d/combined.rs"
rs=(--edition 2021 -O -C overflow-checks=yes -D warnings -A dead-code)
sed '/^Panel fixed(/,$d' "$base/independent.cpp" > "$d/combined.cpp"
cp ranks.inc "$d/"
cat audit.cpp >> "$d/combined.cpp"
cpp=(-std=c++20 -O3 -fopenmp -Wall -Wextra -Werror)
sha256sum -c reuse.sha256;sha256sum image.rs audit.cpp FROZEN sources.sha256 reuse.sha256 ranks.inc seeds.csv > "$d/inputs";cd "$d";export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE OMP_THREAD_LIMIT=4
rustc "${rs[@]}" --cfg small combined.rs -o tiny
g++ "${cpp[@]}" -DSMALL combined.cpp -o small
./tiny > tiny.csv;./small > small.csv;cmp tiny.csv small.csv
sha256sum tiny.csv small.csv > tiny.sha256; cat tiny.sha256
rustc "${rs[@]}" combined.rs -o primary
g++ "${cpp[@]}" combined.cpp -o audit
chmod 500 primary audit;sha256sum combined.rs combined.cpp primary audit > binaries;cat binaries


for job in primary audit; do
   sha256sum -c binaries
   (ulimit -c 0; ulimit -v 14680064; timeout 2400 "./$job") > "$job.csv" 2> "$job.log"
   sha256sum -c binaries
done
cmp primary.csv audit.csv
```

The full programs have no runtime input streams. Each contains the frozen ordered ranks. The study uses the first result per row. A second calculation of the same inputs checks the results and gives no new random trials. [pcc:unverified]
