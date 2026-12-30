//! tRNAscan-SE's configuration file (Configuration.pm): `key: value` lines, `{key}` replaced
//! by an earlier key's value, the first `$$` by the process id, and `a.b` keys collected into
//! a table `a` (sorted by key, as Perl's `sort keys`).

use std::collections::{BTreeMap, HashMap};

use crate::perl::re;

#[derive(Clone, Debug)]
pub enum ConfVal {
    Str(Vec<u8>),
    Table(BTreeMap<Vec<u8>, Vec<u8>>),
}

#[derive(Default)]
pub struct Conf {
    pub path: Vec<u8>,
    vals: HashMap<Vec<u8>, ConfVal>,
}

impl Conf {
    pub fn new() -> Conf {
        let mut c = Conf::default();
        if let Some(h) = std::env::var_os("HOME") {
            use std::os::unix::ffi::OsStrExt;
            c.vals
                .insert(b"home_dir".to_vec(), ConfVal::Str(h.as_bytes().to_vec()));
        }
        c
    }

    /// `set_temp_dir`: TMPDIR, which a `temp_dir` line then does not replace.
    pub fn set_temp_dir(&mut self, d: &[u8]) {
        self.vals
            .insert(b"temp_dir".to_vec(), ConfVal::Str(d.to_vec()));
    }

    /// A plain value (`get`); None if unset or a table.
    pub fn get(&self, key: &str) -> Option<&[u8]> {
        match self.vals.get(key.as_bytes()) {
            Some(ConfVal::Str(s)) => Some(s),
            _ => None,
        }
    }

    /// A plain value, or "" (Perl's undef in string context).
    pub fn gets(&self, key: &str) -> Vec<u8> {
        self.get(key).map(|s| s.to_vec()).unwrap_or_default()
    }

    /// A table (`get` of a key set by `key.sub` lines).
    pub fn table(&self, key: &[u8]) -> Option<&BTreeMap<Vec<u8>, Vec<u8>>> {
        match self.vals.get(key) {
            Some(ConfVal::Table(t)) => Some(t),
            _ => None,
        }
    }

    /// `get_subvalue(key, sub)`.
    pub fn sub(&self, key: &str, sub: &str) -> Option<&[u8]> {
        self.table(key.as_bytes())
            .and_then(|t| t.get(sub.as_bytes()))
            .map(|v| v.as_slice())
    }

    /// The text Perl interpolates for `$self->{key}`: a value, "" if unset.
    fn interp(&self, key: &[u8]) -> Vec<u8> {
        match self.vals.get(key) {
            Some(ConfVal::Str(s)) => s.clone(),
            // a table interpolates as HASH(0x...); no configuration does this
            Some(ConfVal::Table(_)) => b"HASH".to_vec(),
            None => Vec::new(),
        }
    }

    /// `read_configuration_file` of the bytes of the file.
    pub fn read(&mut self, text: &[u8], pid: u32) {
        let line_re = re(r"^(\S+):\s+(.+)\s*\z");
        for raw in text.split(|&c| c == b'\n') {
            let line = raw;
            if line.first() == Some(&b'#') {
                continue;
            }
            let Some(c) = line_re.captures(line) else {
                continue;
            };
            let key = c[1].to_vec();
            let mut value = c[2].to_vec();
            let mut temp = value.clone();
            let mut idx = crate::perl::index(&temp, b"}", 0);
            while idx > -1 {
                let open = crate::perl::index(&temp, b"{", 0);
                let key2 = crate::perl::substr(&temp, open + 1, idx - open - 1).to_vec();
                let value2 = self.interp(&key2);
                let mut pat = b"{".to_vec();
                pat.extend_from_slice(&key2);
                pat.push(b'}');
                let p = crate::perl::index(&value, &pat, 0);
                if p > -1 {
                    let p = p as usize;
                    value.splice(p..p + pat.len(), value2);
                }
                temp = crate::perl::substr_from(&temp, idx + 1).to_vec();
                idx = crate::perl::index(&temp, b"}", 0);
            }
            let p = crate::perl::index(&value, b"$$", 0);
            if p > -1 {
                let p = p as usize;
                value.splice(p..p + 2, pid.to_string().into_bytes());
            }
            // `^(\S+)\.(\S+)`: the last '.' with something on both sides
            let dot = (1..key.len().saturating_sub(1))
                .rev()
                .find(|&p| key[p] == b'.');
            if let Some(p) = dot {
                let k1 = key[..p].to_vec();
                let k2 = key[p + 1..].to_vec();
                match self.vals.get_mut(&k1) {
                    Some(ConfVal::Table(t)) => {
                        t.insert(k2, value);
                    }
                    _ => {
                        let mut t = BTreeMap::new();
                        t.insert(k2, value);
                        self.vals.insert(k1, ConfVal::Table(t));
                    }
                }
            } else if key == b"temp_dir" && self.vals.contains_key(&key) {
            } else {
                self.vals.insert(key, ConfVal::Str(value));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_lines() {
        let mut c = Conf::default();
        c.set_temp_dir(b"/scratch");
        let text = b"# comment\nlib_dir: /opt/lib\ntemp_dir: /tmp\ntmp_fa: {temp_dir}/tscan$$.fa\ncm_dir: {lib_dir}/models\ncm.eukaryota: {cm_dir}/TRNAinf-euk.cm\neufind.orig_intscore: -31.25    \nbad line\nx.y.z: 1\nempty:\n";
        c.read(text, 42);
        assert_eq!(c.get("temp_dir"), Some(&b"/scratch"[..]));
        assert_eq!(c.get("tmp_fa"), Some(&b"/scratch/tscan42.fa"[..]));
        assert_eq!(
            c.sub("cm", "eukaryota"),
            Some(&b"/opt/lib/models/TRNAinf-euk.cm"[..])
        );
        assert_eq!(c.sub("eufind", "orig_intscore"), Some(&b"-31.25    "[..]));
        assert_eq!(c.sub("x.y", "z"), Some(&b"1"[..]));
        assert!(c.get("empty").is_none());
        assert!(c.get("bad").is_none());
    }
}
