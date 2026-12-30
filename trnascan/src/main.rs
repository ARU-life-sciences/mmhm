//! The mmhm-trnascan command; also tRNAscan-SE when run through a link of that name (it takes
//! the same arguments either way), and tRNAscan-SE's two high-confidence filters when run through
//! a link named `EukHighConfidenceFilter` or `MitoHighConfidenceFilter`.

use std::os::unix::ffi::OsStringExt;

/// The file name of argv[0], as the filters dispatch on it.
fn program_name() -> String {
    let a = std::env::args_os().next().unwrap_or_default();
    std::path::Path::new(&a)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn main() {
    let name = program_name();
    if name == "EukHighConfidenceFilter" || name == "MitoHighConfidenceFilter" {
        // the whole command line, program name first, as Perl's $0 stands in their warnings
        let args: Vec<String> = std::env::args_os()
            .map(|a| a.to_string_lossy().into_owned())
            .collect();
        let code = if name.starts_with("Euk") {
            mmhm_trnascan::hcfilter::euk_main(&args)
        } else {
            mmhm_trnascan::hcfilter::mito_main(&args)
        };
        std::process::exit(code);
    }
    let args: Vec<Vec<u8>> = std::env::args_os().skip(1).map(|a| a.into_vec()).collect();
    let mut run = mmhm_trnascan::run::Run::new();
    let code = match run.main(args) {
        Ok(c) => c,
        Err(d) => {
            run.io.err(&d.msg);
            d.code
        }
    };
    run.print_profile();
    run.io.flush_stdout();
    // the output files still open (the -a file) are flushed as Perl does at exit
    drop(run);
    std::process::exit(code);
}
