//! The high-confidence filters (`hcfilter`) against what tRNAscan-SE 2.0.12's Perl filters wrote
//! on the same inputs: tests/data/hcfilter/*.golden, made with
//! dev/trnascan/hcfilter/make_golden.py from synthetic inputs (gen_hcf_inputs.py). Each file
//! holds a filter's arguments and input files and the Perl's standard output, standard error,
//! exit status, and the directories and files it wrote; all must come out the same, byte for
//! byte, but the time in the summary's `Completed Time:` line.
//!
//! `localtime_matches_perl` checks that time against Perl's own `scalar localtime` in several time
//! zones, on Linux (glibc) only; it is skipped where there is no perl. The full comparison with
//! the Perl, on every reference output of the native corpus, is dev/trnascan/hcfilter/run_hcf.py.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
#[cfg(target_os = "linux")]
use std::process::Command;

#[cfg(target_os = "linux")]
use mmhm_trnascan::hcfilter::localtime_string_tz;
use mmhm_trnascan::hcfilter::{euk_run, mito_run};

/// `euk_run` or `mito_run`: arguments, standard output, standard error; the exit status.
type RunFn = fn(&[String], &mut dyn std::io::Write, &mut dyn std::io::Write) -> i32;

#[derive(Default)]
struct Golden {
    filter: String,
    args: Vec<String>,
    inputs: Vec<(String, Vec<u8>)>,
    stdout: Vec<u8>,
    stderr: Vec<u8>,
    exit: i32,
    dirs: Vec<String>,
    files: BTreeMap<String, Vec<u8>>,
}

fn parse(path: &Path) -> Golden {
    let b = fs::read(path).unwrap();
    let head = b"hcfilter-golden 1\n";
    assert!(b.starts_with(head), "{}: not a golden file", path.display());
    let mut g = Golden::default();
    let mut p = head.len();
    while p < b.len() {
        let nl = p + b[p..].iter().position(|&c| c == b'\n').unwrap();
        let line = std::str::from_utf8(&b[p..nl]).unwrap();
        let rest = line
            .strip_prefix("=== ")
            .unwrap_or_else(|| panic!("{}: bad section line {line:?}", path.display()));
        let (name, len) = rest.rsplit_once(' ').unwrap();
        let len: usize = len.parse().unwrap();
        let data = b[nl + 1..nl + 1 + len].to_vec();
        assert_eq!(b[nl + 1 + len], b'\n');
        p = nl + 2 + len;
        let text = || String::from_utf8(data.clone()).unwrap();
        match name {
            "filter" => g.filter = text(),
            "args" => g.args = text().lines().map(str::to_string).collect(),
            "stdout" => g.stdout = data,
            "stderr" => g.stderr = data,
            "exit" => g.exit = text().parse().unwrap(),
            _ if name.starts_with("in/") => g.inputs.push((name[3..].to_string(), data)),
            _ if name.starts_with("dir/") => g.dirs.push(name[4..].to_string()),
            _ if name.starts_with("out/") => {
                g.files.insert(name[4..].to_string(), data);
            }
            _ => panic!("{}: unknown section {name}", path.display()),
        }
    }
    g
}

/// Every file and directory under `d`, `in` left out.
fn tree(d: &Path, rel: &str, files: &mut BTreeMap<String, Vec<u8>>, dirs: &mut Vec<String>) {
    let mut entries: Vec<_> = fs::read_dir(d).unwrap().map(|e| e.unwrap()).collect();
    entries.sort_by_key(|e| e.file_name());
    for e in entries {
        let name = e.file_name().into_string().unwrap();
        let r = if rel.is_empty() {
            name.clone()
        } else {
            format!("{rel}/{name}")
        };
        if rel.is_empty() && name == "in" {
            continue;
        }
        if e.file_type().unwrap().is_dir() {
            dirs.push(r.clone());
            tree(&e.path(), &r, files, dirs);
        } else {
            files.insert(r, fs::read(e.path()).unwrap());
        }
    }
}

/// The summary's `Completed Time: ...` line with the time taken out, after checking its form.
fn norm_log(b: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for line in b.split_inclusive(|&c| c == b'\n') {
        if let Some(t) = line.strip_prefix(b"Completed Time: ") {
            let t = std::str::from_utf8(t).unwrap().trim_end_matches('\n');
            let ok = t.len() == 24
                && t.as_bytes()[3] == b' '
                && t.as_bytes()[7] == b' '
                && t.as_bytes()[19] == b' ';
            assert!(ok, "time {t:?} not in scalar(localtime)'s form");
            out.extend_from_slice(b"Completed Time: <time>\n");
        } else {
            out.extend_from_slice(line);
        }
    }
    out
}

fn first_diff(a: &[u8], b: &[u8]) -> String {
    let (la, lb): (Vec<_>, Vec<_>) = (
        a.split(|&c| c == b'\n').collect(),
        b.split(|&c| c == b'\n').collect(),
    );
    for (i, (x, y)) in la.iter().zip(&lb).enumerate() {
        if x != y {
            return format!(
                "line {}: Perl {:?}\n    port {:?}",
                i + 1,
                String::from_utf8_lossy(x),
                String::from_utf8_lossy(y)
            );
        }
    }
    format!("Perl {} lines, port {}", la.len(), lb.len())
}

fn golden_files() -> Vec<PathBuf> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/hcfilter");
    let mut v: Vec<PathBuf> = fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "golden"))
        .collect();
    v.sort();
    v
}

// One test for all files: each run changes the working directory, as the paths the filters
// print are relative to it.
#[test]
fn filters_match_the_perl_golden_files() {
    let base = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("hcfilter_golden");
    let home = std::env::current_dir().unwrap();
    let files = golden_files();
    assert!(files.len() >= 20, "golden files missing");
    let mut failures = Vec::new();
    for path in &files {
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        let g = parse(path);
        let dir = base.join(&name);
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(dir.join("in")).unwrap();
        for (f, data) in &g.inputs {
            fs::write(dir.join("in").join(f), data).unwrap();
        }
        let (prog, run): (&str, RunFn) = match g.filter.as_str() {
            "euk" => ("./EukHighConfidenceFilter", euk_run),
            "mito" => ("./MitoHighConfidenceFilter", mito_run),
            f => panic!("{name}: filter {f}"),
        };
        let mut argv = vec![prog.to_string()];
        argv.extend(g.args.iter().cloned());
        let (mut out, mut err) = (Vec::new(), Vec::new());
        std::env::set_current_dir(&dir).unwrap();
        let code = run(&argv, &mut out, &mut err);
        std::env::set_current_dir(&home).unwrap();

        let mut diffs = Vec::new();
        if code != g.exit {
            diffs.push(format!("exit: Perl {}, port {code}", g.exit));
        }
        if out != g.stdout {
            diffs.push(format!("stdout: {}", first_diff(&g.stdout, &out)));
        }
        if err != g.stderr {
            diffs.push(format!("stderr: {}", first_diff(&g.stderr, &err)));
        }
        let (mut got, mut got_dirs) = (BTreeMap::new(), Vec::new());
        tree(&dir, "", &mut got, &mut got_dirs);
        let mut want_dirs = g.dirs.clone();
        want_dirs.sort();
        got_dirs.sort();
        if got_dirs != want_dirs {
            diffs.push(format!(
                "directories: Perl {want_dirs:?}, port {got_dirs:?}"
            ));
        }
        if got.keys().ne(g.files.keys()) {
            diffs.push(format!(
                "files: Perl {:?}, port {:?}",
                g.files.keys().collect::<Vec<_>>(),
                got.keys().collect::<Vec<_>>()
            ));
        }
        for (f, want) in &g.files {
            if let Some(have) = got.get(f) {
                let (w, h) = if f.ends_with(".log") {
                    (norm_log(want), norm_log(have))
                } else {
                    (want.clone(), have.clone())
                };
                if w != h {
                    diffs.push(format!("{f}: {}", first_diff(&w, &h)));
                }
            }
        }
        if diffs.is_empty() {
            let _ = fs::remove_dir_all(&dir);
        } else {
            failures.push(format!("{name}:\n  {}", diffs.join("\n  ")));
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {} golden files differ:\n{}",
        failures.len(),
        files.len(),
        failures.join("\n")
    );
}

// A failing run must be able to show up: a golden file with one byte changed is caught.
#[test]
fn a_changed_golden_file_is_caught() {
    let path = golden_files()
        .into_iter()
        .find(|p| p.to_string_lossy().contains("edge.mito_models.mito.golden"))
        .unwrap();
    let g = parse(&path);
    let mut stdout = g.stdout.clone();
    *stdout.last_mut().unwrap() ^= 1;
    assert!(!first_diff(&g.stdout, &stdout).is_empty());
    assert_ne!(g.stdout, stdout);
    assert!(g.files.contains_key("hc/hc.out") && g.files.contains_key("hc/hc.log"));
}

/// `scalar localtime($t)` from perl with TZ set, or None without perl.
#[cfg(target_os = "linux")]
fn perl_localtime(t: i64, tz: Option<&str>) -> Option<String> {
    let mut c = Command::new("perl");
    c.arg("-e").arg(format!("print scalar localtime({t})"));
    match tz {
        Some(z) => c.env("TZ", z),
        None => c.env_remove("TZ"),
    };
    let o = c.output().ok()?;
    o.status
        .success()
        .then(|| String::from_utf8(o.stdout).unwrap())
}

// Linux only: the port computes local time as glibc does (tRNAscan-SE's reference platform),
// and other C libraries differ, e.g. on POSIX-rule zones before 1970.
#[cfg(target_os = "linux")]
#[test]
fn localtime_matches_perl() {
    if perl_localtime(0, Some("UTC")).is_none() {
        eprintln!("skipped: no perl");
        return;
    }
    let zones = [
        None,
        Some(""),
        Some("UTC"),
        Some(":Europe/London"),
        Some("Europe/London"),
        Some("America/St_Johns"),
        Some("Australia/Lord_Howe"),
        Some("Asia/Kathmandu"),
        Some("Pacific/Apia"),
        Some("EST5EDT,M3.2.0,M11.1.0"),
        Some("<+0330>-3:30"),
        Some("CET-1CEST,M3.5.0,M10.5.0/3"),
        Some("NZST-12NZDT,M9.5.0,M4.1.0/3"),
        Some("AEST-10AEDT,M10.1.0,M4.1.0/3"),
        Some("<-03>3<-02>,M3.5.0/-2,M10.5.0/-1"),
        Some("WART4WARST,J1/0,J365/25"),
        Some("EST5EDT"),
        // a DST name and no rule, no zone file of that name: glibc moves the transitions of
        // TZDIR/posixrules to these offsets (EST5EDT too, where tzdata-legacy is missing)
        Some("ABC5DEF"),
        Some("ABC5DEF,"),
        Some("ABC5DEF4"),
        Some("XYZ-2ABC"),
        Some("NZST-12NZDT"),
        Some("<+0330>-3:30<+0430>"),
        Some("JST-9"),
        Some("XYZ3"),
        Some("ABC25:70"),
        Some("/usr/share/zoneinfo/America/Sao_Paulo"),
    ];
    // the epoch, both sides of 2000 and 2038, a few DST changes in London (UTC 01:00 on the
    // last Sundays of March and October), New Year in UTC, 1970 and 1971 (glibc counts a
    // POSIX rule's changes from 1970-01-01 for 1970 and earlier), and before 1970
    let times = [
        0i64,
        1,
        -1,
        946_684_799,
        946_684_800,
        2_147_483_647,
        2_147_483_648,
        4_102_444_800,
        1_774_746_000 - 1,
        1_774_746_000,
        1_792_890_000 - 1,
        1_792_890_000,
        1_767_052_800,
        -1_000_000_000,
        1_234_567_890,
        1_767_225_600 - 1,
        1_767_225_600,
        15_000_000,
        25_000_000,
        31_535_999,
        31_536_000,
        47_000_000,
        -15_000_000,
        -86_400 * 365 * 40,
        -2_208_988_800,
    ];
    let (mut bad, mut n, mut dst_seen) = (Vec::new(), 0, false);
    for tz in zones {
        // a zone file name (no rule) that this system lacks
        let file = tz.filter(|z| !z.contains(',') && z.contains('/') && !z.starts_with('/'));
        if file.is_some_and(|z| {
            !Path::new("/usr/share/zoneinfo")
                .join(z.trim_start_matches(':'))
                .exists()
        }) {
            continue;
        }
        let winter = localtime_string_tz(1_767_052_800, tz);
        for t in times {
            let want = perl_localtime(t, tz).unwrap();
            let have = localtime_string_tz(t, tz);
            n += 1;
            if want != have {
                bad.push(format!("TZ={tz:?} t={t}: perl {want:?}, port {have:?}"));
            }
        }
        // London in summer is an hour off its winter offset: DST is really exercised
        if tz == Some("Europe/London") {
            dst_seen = localtime_string_tz(1_782_864_000, tz).contains(" 01:00:00 ")
                && winter.contains(" 00:00:00 ");
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {n} differ:\n{}",
        bad.len(),
        bad.join("\n")
    );
    assert!(n >= 300, "only {n} comparisons");
    assert!(dst_seen || !Path::new("/usr/share/zoneinfo/Europe/London").exists());
}
