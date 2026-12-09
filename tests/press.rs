//! The model cache (`mmhm hmmpress`): models read back from it are the parsed ones, field by
//! field and bit for bit, and pressing refuses what hmmpress refuses. (hmmscan's tables
//! through the cache, and its fallback from a stale or damaged cache: `tests/scan.rs`.)

use std::path::{Path, PathBuf};
use std::process::Command;

use mmhm::press::{self, LoadedFrom};

#[path = "../dev/cache_cmp.rs"]
mod cmp;

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

/// An empty folder of the test's own (under target/, not /tmp).
fn workdir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn mmhm(dir: &Path, args: &[&str]) -> (bool, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mmhm"))
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap();
    (
        o.status.success(),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

#[test]
fn cache_round_trips_every_fixture_model() {
    let w = workdir("press_round_trip");
    let mut files: Vec<PathBuf> = ["models", "scan"]
        .iter()
        .flat_map(|d| std::fs::read_dir(data().join(d)).unwrap())
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "hmm"))
        .collect();
    files.sort();
    let (mut nmod, mut nprof, mut nfiles) = (0, 0, 0);
    for f in &files {
        // a fixture that doesn't parse (if any) can't be pressed either
        if mmhm::HmmReader::open(f)
            .and_then(|mut r| r.read_all())
            .is_err()
        {
            continue;
        }
        let db = w.join(f.file_name().unwrap());
        std::fs::copy(f, &db).unwrap();
        let db = db.to_str().unwrap();
        let p = press::press(db, false).unwrap();
        let (n, np) = cmp::round_trip(db).unwrap_or_else(|e| panic!("{db}: {e}"));
        assert_eq!(n, p.models);
        assert_eq!(np > 0, p.striped, "{db}: striped profiles only for protein");
        let (models, from) = press::load_models(db, true).unwrap();
        assert_eq!(from, LoadedFrom::Cache);
        assert_eq!(models.len(), n);
        let (models, from) = press::load_models(db, false).unwrap();
        assert_eq!(from, LoadedFrom::Text);
        assert_eq!(models.len(), n);
        nmod += n;
        nprof += np;
        nfiles += 1;
    }
    assert!(
        nfiles >= 10 && nmod >= 32 && nprof >= 26,
        "{nfiles} files, {nmod} models, {nprof} profiles"
    );
    eprintln!("{nfiles} databases, {nmod} models, {nprof} striped profiles identical");
}

#[test]
fn hmmpress_refuses_to_overwrite_without_f() {
    let w = workdir("press_force");
    std::fs::copy(data().join("models/mixed_protein.hmm"), w.join("db.hmm")).unwrap();
    let (ok, out, _) = mmhm(&w, &["hmmpress", "db.hmm"]);
    assert!(
        ok && out.contains("Pressed 8 models") && out.contains("db.hmm.mmhm"),
        "{out}"
    );
    let first = std::fs::read(w.join("db.hmm.mmhm")).unwrap();
    let (ok, _, err) = mmhm(&w, &["hmmpress", "db.hmm"]);
    assert!(
        !ok && err.contains("db.hmm.mmhm already exists; use -f"),
        "{err}"
    );
    assert_eq!(std::fs::read(w.join("db.hmm.mmhm")).unwrap(), first);
    let (ok, _, err) = mmhm(&w, &["hmmpress", "-f", "db.hmm"]);
    assert!(ok, "{err}");
    assert_eq!(
        std::fs::read(w.join("db.hmm.mmhm")).unwrap(),
        first,
        "pressing is deterministic"
    );
    // one file, and no temporary one left
    let names: Vec<String> = std::fs::read_dir(&w)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(names.len(), 2, "{names:?}");
}

#[test]
fn hmmpress_errors() {
    let w = workdir("press_errors");
    // a missing source
    let (ok, _, err) = mmhm(&w, &["hmmpress", "nothere.hmm"]);
    assert!(
        !ok && err.contains("nothere.hmm") && err.contains("No such file"),
        "{err}"
    );
    assert!(!w.join("nothere.hmm.mmhm").exists());

    // two alphabets, and no models: refused as hmmpress refuses them, nothing left behind
    let mixed = [
        std::fs::read_to_string(data().join("models/globins4.hmm")).unwrap(),
        std::fs::read_to_string(data().join("models/MADE1.hmm")).unwrap(),
    ]
    .concat();
    std::fs::write(w.join("two.hmm"), mixed).unwrap();
    let (ok, _, err) = mmhm(&w, &["hmmpress", "two.hmm"]);
    assert!(!ok && err.contains("alphabet"), "{err}");
    std::fs::write(w.join("empty.hmm"), "").unwrap();
    let (ok, _, err) = mmhm(&w, &["hmmpress", "empty.hmm"]);
    assert!(!ok && err.contains("no models"), "{err}");
    let mut names: Vec<String> = std::fs::read_dir(&w)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(names, ["empty.hmm", "two.hmm"]);

    // a folder that can't be written
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let ro = w.join("ro");
        std::fs::create_dir(&ro).unwrap();
        std::fs::copy(data().join("models/globins4.hmm"), ro.join("g.hmm")).unwrap();
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
        let writable = std::fs::File::create(ro.join("probe")).is_ok();
        let (ok, _, err) = mmhm(&w, &["hmmpress", "ro/g.hmm"]);
        std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
        if !writable {
            assert!(!ok, "pressed into a read-only folder");
            assert!(
                err.contains("cannot write ro/g.hmm.mmhm") && err.contains("ermission denied"),
                "{err}"
            );
        }
    }
}
