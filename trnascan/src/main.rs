//! The mmhm-trnascan command; also tRNAscan-SE when run through a link of that name (it takes
//! the same arguments either way).

use std::os::unix::ffi::OsStringExt;

fn main() {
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
