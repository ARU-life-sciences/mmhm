//! The two high-confidence filters as a command, for comparing them with tRNAscan-SE's Perl.
//!
//! Run through a link named `EukHighConfidenceFilter` or `MitoHighConfidenceFilter` (the name is
//! what the warnings name, as Perl names the script), or as `hcfilter euk|mito ARGS...`.

use mmhm_trnascan::hcfilter::{euk_main, mito_main};

fn main() {
    let mut args: Vec<String> = std::env::args_os()
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    let name = args
        .first()
        .map(|a| a.rsplit('/').next().unwrap_or(a).to_string())
        .unwrap_or_default();
    let code = if name.contains("Mito") {
        mito_main(&args)
    } else if name.contains("Euk") {
        euk_main(&args)
    } else {
        match args.get(1).map(String::as_str) {
            Some("euk") => {
                args.remove(1);
                args[0] = "EukHighConfidenceFilter".into();
                euk_main(&args)
            }
            Some("mito") => {
                args.remove(1);
                args[0] = "MitoHighConfidenceFilter".into();
                mito_main(&args)
            }
            _ => {
                eprintln!("usage: hcfilter euk|mito [filter options]");
                2
            }
        }
    };
    std::process::exit(code);
}
