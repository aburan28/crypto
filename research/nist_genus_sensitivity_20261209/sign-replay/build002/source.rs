use std::collections::BTreeSet;
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

type Result<T> = std::result::Result<T, String>;
const PRIME: &str = "26959946667150639794667015087019630673557916260026308143510066298881";

struct Case {
    candidate: u32,
    p: String,
    opposite: String,
    expected: Vec<u32>,
}
fn cases(s: &str) -> Result<Vec<Case>> {
    let mut out = Vec::new();
    let mut ids = BTreeSet::new();
    for line in s.lines() {
        let v: Vec<_> = line.split('\t').collect();
        if v.len() != 5 {
            return Err("wrong case width".into());
        }
        let candidate: u32 = v[0].parse().map_err(|_| "bad candidate")?;
        if ![777, 1485, 5736, 7026].contains(&candidate)
            || !ids.insert(candidate)
            || v[1] != PRIME
            || v[2].is_empty()
            || !v[2].bytes().all(|x| x.is_ascii_digit())
            || v[3] != format!("-{}", v[2])
        {
            return Err("case identity mismatch".into());
        }
        let expected: Vec<u32> = v[4]
            .split(',')
            .map(|x| x.parse().map_err(|_| "bad expected degree".to_string()))
            .collect::<Result<_>>()?;
        if expected.len() != 8 || expected.contains(&0) {
            return Err("wrong expected terms".into());
        }
        out.push(Case {
            candidate,
            p: v[1].into(),
            opposite: v[3].into(),
            expected,
        });
    }
    if ids.len() != 4 {
        return Err("incomplete cases".into());
    }
    out.sort_by_key(|x| x.candidate);
    Ok(out)
}
fn new_file(path: &Path) -> Result<File> {
    OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("{}: {e}", path.display()))
}
fn save(path: &Path, text: &str) -> Result<()> {
    new_file(path)?
        .write_all(text.as_bytes())
        .map_err(|e| e.to_string())
}
fn cpu() -> Result<String> {
    let status = fs::read_to_string("/proc/self/status").map_err(|e| e.to_string())?;
    let line = status
        .lines()
        .find(|l| l.starts_with("Cpus_allowed_list:"))
        .ok_or("missing CPU affinity")?;
    line.split_whitespace()
        .nth(1)
        .and_then(|x| x.split([',', '-']).next())
        .map(str::to_owned)
        .ok_or("bad CPU affinity".into())
}
fn run(
    dir: &Path,
    name: &str,
    binary: &Path,
    args: &[String],
    cpu: &str,
    started: Instant,
) -> Result<()> {
    let left = 3600_u64.saturating_sub(started.elapsed().as_secs());
    if left == 0 {
        return Err("one-hour deadline; no retry".into());
    }
    let deadline = left.min(180);
    let mut command = Command::new("taskset");
    command
        .args([
            "-c",
            cpu,
            "timeout",
            &format!("{deadline}s"),
            "prlimit",
            "--as=1073741824",
            "--",
        ])
        .arg(binary)
        .args(args);
    let argv = std::iter::once(command.get_program())
        .chain(command.get_args())
        .map(|s| s.to_string_lossy().to_string())
        .collect::<Vec<_>>()
        .join("\n");
    save(&dir.join(format!("{name}.argv.txt")), &(argv + "\n"))?;
    command
        .stdout(new_file(&dir.join(format!("{name}.stdout")))?)
        .stderr(new_file(&dir.join(format!("{name}.stderr")))?);
    let before = Instant::now();
    match command.status() {
        Ok(status) => {
            save(&dir.join(format!("{name}.status")), &format!("{status}\n"))?;
            save(&dir.join(format!("{name}.execution.txt")), &format!("cpu={cpu}\naddress_space_bytes=1073741824\ndeadline_seconds={deadline}\nelapsed_diagnostic_seconds={}\nstatus={status}\n", before.elapsed().as_secs_f64()))?;
            if !status.success() {
                return Err(format!("{} {name}: {status}; no retry", dir.display()));
            }
        }
        Err(e) => {
            save(
                &dir.join(format!("{name}.status")),
                &format!("spawn_error={e}\n"),
            )?;
            return Err(e.to_string());
        }
    }
    Ok(())
}
fn degrees(s: &str) -> Result<[u32; 3]> {
    let mut values = Vec::new();
    for key in ["genus2", "elliptic", "cover"] {
        let prefix = format!("derived_full_{key}_three_torsion_field_degree=");
        let rows: Vec<_> = s.lines().filter_map(|l| l.strip_prefix(&prefix)).collect();
        if rows.len() != 1 {
            return Err("missing/duplicate degree".into());
        }
        let value: u32 = rows[0].parse().map_err(|_| "bad output degree")?;
        if value == 0 {
            return Err("zero output degree".into());
        }
        values.push(value);
    }
    Ok([values[0], values[1], values[2]])
}
fn main() {
    if let Err(e) = main_result() {
        eprintln!("validation error: {e}");
        std::process::exit(1);
    }
}
fn main_result() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 4 {
        return Err("usage: launch CASES.tsv NATIVE_DIRECTORY NEW_OUTPUT_DIRECTORY".into());
    }
    let cases_path = PathBuf::from(&args[1]);
    let native = fs::canonicalize(&args[2]).map_err(|e| e.to_string())?;
    let out = PathBuf::from(&args[3]);
    let input = fs::read_to_string(&cases_path).map_err(|e| e.to_string())?;
    let controls = cases(&input)?;
    fs::create_dir(&out).map_err(|e| format!("refuse output replacement: {e}"))?;
    save(&out.join("CASES.tsv"), &input)?;
    let cpu = cpu()?;
    let started = Instant::now();
    let mut summary = new_file(&out.join("terms.csv"))?;
    writeln!(
        summary,
        "candidate,d,genus2_degree,elliptic_degree,cover_degree,prior_cover_degree"
    )
    .map_err(|e| e.to_string())?;
    let mut count = 0;
    for case in controls {
        let mut sum = 0;
        for d in 0..8 {
            let dir = out.join(format!("224-{}-opposite-d{d}", case.candidate));
            fs::create_dir(&dir).map_err(|e| e.to_string())?;
            let model = vec![case.p.clone(), case.opposite.clone(), d.to_string()];
            run(
                &dir,
                "reconstruct",
                &native.join("reconstruct"),
                &model,
                &cpu,
                started,
            )?;
            let mut check_args = vec![dir.join("reconstruct.stdout").to_string_lossy().to_string()];
            check_args.extend(model);
            run(
                &dir,
                "check",
                &native.join("check"),
                &check_args,
                &cpu,
                started,
            )?;
            let parsed =
                degrees(&fs::read_to_string(dir.join("check.stdout")).map_err(|e| e.to_string())?)?;
            if parsed[2] != case.expected[d] {
                return Err(format!("old term mismatch at {} d{d}", case.candidate));
            }
            writeln!(
                summary,
                "{},{d},{},{},{},{}",
                case.candidate, parsed[0], parsed[1], parsed[2], case.expected[d]
            )
            .map_err(|e| e.to_string())?;
            summary.flush().map_err(|e| e.to_string())?;
            sum += parsed[2];
            count += 1;
            println!(
                "candidate={} d={d} cover={} expected={} match=true",
                case.candidate, parsed[2], case.expected[d]
            );
        }
        println!("candidate={} opposite_sum={sum}", case.candidate);
    }
    if count != 32 {
        return Err("incomplete replay".into());
    }
    save(
        &out.join("COMPLETE.txt"),
        "native_cases_completed=32\nstanding=unsigned-existing-control-replay\n",
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fixed_inputs_refuse_omission_duplication_and_sign_changes() {
        let input = include_str!("CASES.tsv");
        assert_eq!(cases(input).unwrap().len(), 4);
        assert!(cases("").is_err());
        assert!(cases(&format!("{input}{}\n", input.lines().next().unwrap())).is_err());
        assert!(cases(&input.replacen("\t-", "\t", 1)).is_err());
    }
    #[test]
    fn output_parser_requires_unique_positive_degrees() {
        let input="derived_full_genus2_three_torsion_field_degree=6\nderived_full_elliptic_three_torsion_field_degree=2\nderived_full_cover_three_torsion_field_degree=6\n";
        assert_eq!(degrees(input).unwrap(), [6, 2, 6]);
        assert!(degrees("").is_err());
        assert!(degrees(&format!("{input}{input}")).is_err());
        assert!(degrees(&input.replacen("=6", "=0", 1)).is_err());
    }
}
