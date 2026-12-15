//! Standalone verifier for frozen evidence. Compile from the repository root.
//! Every invocation gets an empty directory and retains both successful and
//! failed stages. Commands below use literal whitespace-separated arguments,
//! never a shell parser. @ always means the new output directory.
use std::{
    env,
    fs::{self, File},
    path::{Path, PathBuf},
    process::Command,
};

struct Replay {
    root: PathBuf,
    dir: PathBuf,
}
impl Replay {
    fn timed(&self, name: &str) -> Command {
        eprintln!("verifying {name}");
        let mut cmd =
            Command::new(env::var_os("GNU_TIME").unwrap_or_else(|| "/usr/bin/time".into()));
        cmd.args(["-f", &format!("{name} %e %U %S %M %x"), "-ao"])
            .arg(self.dir.join("cost.txt"));
        cmd.stderr(File::create(self.dir.join(format!("{name}.err"))).unwrap());
        cmd
    }
    fn run(&self, name: &str, c: &mut Command) {
        let status = c.status().unwrap();
        assert!(
            status.success(),
            "{name} failed ({status}), see {} and stage logs",
            self.dir.display()
        );
    }
    fn stage(&self, name: &str, spec: &str) {
        let expand = |s: &str| s.replace('@', self.dir.to_str().unwrap());
        let (args, dest) = spec.split_once(" > ").unwrap_or((spec, ""));
        let mut c = self.timed(name);
        c.args(args.split_ascii_whitespace().map(expand));
        let log = if dest.is_empty() {
            self.dir.join(format!("{name}.log"))
        } else {
            PathBuf::from(expand(dest))
        };
        c.stdout(File::create(log).unwrap());
        self.run(name, &mut c);
    }
    fn cycles(&self, cache: Option<PathBuf>) {
        let git = fs::read_to_string(self.dir.join("gitdir.txt")).unwrap();
        let mut archived = self.timed("replay8056");
        archived
            .env("TMPDIR", &self.dir)
            .env("GIT_DIR", git.trim())
            .env("GIT_WORK_TREE", &self.root)
            .arg("bash")
            .arg(self.dir.join("replay.sh"))
            .stdout(File::create(self.dir.join("8056.out")).unwrap());
        if let Some(cache) = cache {
            archived.arg(cache);
        }
        self.run("replay8056", &mut archived);
        let output = fs::read_to_string(self.dir.join("8056.out")).unwrap();
        let path = Path::new(
            output
                .lines()
                .next()
                .unwrap()
                .strip_prefix("Replay directory ")
                .unwrap(),
        );
        assert_eq!(path.parent(), Some(self.dir.as_path()));
        self.run(
            "signed",
            self.timed("signed")
                .current_dir(path)
                .arg(self.dir.join("signed"))
                .stdout(File::create(self.dir.join("signed.txt")).unwrap()),
        );
    }
}

fn main() {
    let mut args = env::args_os().skip(1);
    let mode = args.next().expect("all, core or cycles");
    assert!(mode == "core" || mode == "cycles" || mode == "all");
    let out = PathBuf::from(args.next().expect("new output directory"));
    let cache = args.next().map(|p| fs::canonicalize(p).unwrap());
    assert!(args.next().is_none());
    fs::create_dir(&out).unwrap();
    let r = Replay {
        root: env::current_dir().unwrap(),
        dir: fs::canonicalize(out).unwrap(),
    };
    fs::create_dir(r.dir.join("km")).unwrap();
    r.stage("rev", "git rev-parse HEAD > @/source.txt");
    r.stage(
        "hashes",
        "sha256sum -c research/p192_quartic_trace_rigidity_20261213/inputs.sha256",
    );
    r.stage("trees", "git diff --exit-code 9f6534992b6ac61c4855916848c33c189d390259 -- research/nist_cover_three_tests_20261116 research/p192_quartic_cubic_bicontact_20261209 taskq/deploy/eks-karpenter/p192-tangent-relations/accepted-result.json5");
    r.stage("buildSigned", "c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I research/nist_cover_three_tests_20261116/collection_preflight_20261124 research/p192_quartic_trace_rigidity_20261213/signed.cpp -lgmpxx -lgmp -lcrypto -o @/signed");
    if mode != "cycles" {
        r.stage("unpack", "tar -xzf research/nist_cover_three_tests_20261116/evidence/kernel3-resume-v1.tar.gz -C @ kernel3-resume-v1/replay/nist_cover_three_tests_20261116");
        r.stage("buildId", "rustc --edition 2021 -D warnings --test research/p192_quartic_trace_rigidity_20261213/identities.rs -o @/identities");
        r.stage(
            "checkId",
            "@/identities --nocapture --test-threads=1 > @/identities.txt",
        );
        r.stage("census", "gzip -dc research/p192_quartic_cubic_bicontact_20261209/evidence/local-20261210-v1/census/result.json.gz > @/census.json");
        r.stage("relations", "gzip -dc research/p192_quartic_cubic_bicontact_20261209/evidence/local-20261210-v1/relations/result.json.gz > @/relations.json");
        r.stage("build7702", "c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I research/nist_cover_three_tests_20261116/evidence/opaque-km-primary-v2/source research/p192_quartic_cubic_bicontact_20261209/cubic_checker.cpp -lgmpxx -lgmp -lcrypto -o @/cubic");
        r.stage("verify7702", "@/cubic research/nist_cover_three_tests_20261116/evidence/p192-d7-kernel3-plane-quartic.json research/nist_cover_three_tests_20261116/evidence/elliptic-backmap-v1/result.json taskq/deploy/eks-karpenter/p192-tangent-relations/accepted-result.json5 @/census.json @/relations.json > @/verified7702.json");
        r.stage("kernel", "research/nist_cover_three_tests_20261116/check-actual-kernel.sh @/kernel3-resume-v1/replay/nist_cover_three_tests_20261116 evidence/global-correspondence-v2/result.json evidence/formal-series-v1/result.json evidence/generic-bridge-v1/result.json @/members");
        r.stage("polar", "research/nist_cover_three_tests_20261116/check-degree-polarization.sh @/kernel3-resume-v1/replay/nist_cover_three_tests_20261116 evidence/global-correspondence-v2/result.json evidence/formal-series-v1/result.json @/members/result.json evidence/generic-bridge-v1/result.json @/polar");
        r.stage("height", "research/nist_cover_three_tests_20261116/check-height-rank.sh @/kernel3-resume-v1/replay/nist_cover_three_tests_20261116 evidence/global-correspondence-v2/result.json @/polar/result.json @/height");
        r.stage(
            "km1",
            "research/nist_cover_three_tests_20261116/check-relation-pipeline.sh @/km/relations",
        );
        r.stage("km2", "research/nist_cover_three_tests_20261116/check-relation-transfer.sh @/km/relations @/km/transfer");
        r.stage("separate", "sed /^int.main(/,$d research/nist_cover_three_tests_20261116/separate_divisor_20261124/check.cpp > @/separate_base.hpp");
        r.stage("correspondence", "sed /^int.main(/,$d research/nist_cover_three_tests_20261116/correspondence_audit_20261124/check.cpp > @/correspondence_base.hpp");
        r.stage("projective", "sed /^int.main(/,$d research/nist_cover_three_tests_20261116/projective_verification_20261126/check.cpp > @/projective_base.hpp");
        r.stage("buildreference", "c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I @ -I research/nist_cover_three_tests_20261116/collection_preflight_20261124 research/nist_cover_three_tests_20261116/composition_verification_20261126/references.cpp -lcrypto -o @/reference");
        r.stage("reference", "@/reference research/nist_cover_three_tests_20261116/evidence/p192-d7-kernel3-plane-quartic.json research/nist_cover_three_tests_20261116/evidence/global-correspondence-v2/result.json @/km/relations/input/evidence/destination-relations-v2/result.json research/nist_cover_three_tests_20261116/evidence/formal-series-v1/result.json > @/reference.json");
        r.stage("buildcomposition", "c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -I @ -I research/nist_cover_three_tests_20261116/collection_preflight_20261124 research/nist_cover_three_tests_20261116/composition_verification_20261126/check.cpp -lcrypto -o @/composition");
        r.stage("composition", "@/composition research/nist_cover_three_tests_20261116/evidence/p192-d7-kernel3-plane-quartic.json research/nist_cover_three_tests_20261116/evidence/elliptic-backmap-v1/result.json research/nist_cover_three_tests_20261116/evidence/global-correspondence-v2/result.json > @/composition.json");
    }
    if mode != "core" {
        r.stage("cycles", "git archive 7ab753a30fd330b4305d16c89b462ced71896adc:research/p192_section_cycles_20261213 -o @/cycles.tar");
        r.stage("extract", "tar -xf @/cycles.tar -C @");
        r.stage("gitdir", "git rev-parse --absolute-git-dir > @/gitdir.txt");
        r.cycles(cache);
    }
    println!("All checks passed. Evidence in {}", r.dir.display());
}
