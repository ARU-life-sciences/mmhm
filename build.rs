// The git commit for the provenance line (mm-io's MMIO_GIT), and the `x86simd` cfg.
fn main() {
    mmio::build::emit_git();
    // `x86simd`: the x86_64 vector code (SSE, AVX2, AVX-512) is compiled in, each part used
    // only when the CPU has it. On other architectures (Apple silicon, ARM Linux) every
    // algorithm runs its portable version. MMHM_PORTABLE set at build time leaves the x86 code
    // out of an x86_64 build too, so the portable versions can be tested against HMMER here.
    println!("cargo::rustc-check-cfg=cfg(x86simd)");
    println!("cargo::rerun-if-env-changed=MMHM_PORTABLE");
    let x86 = std::env::var("CARGO_CFG_TARGET_ARCH").as_deref() == Ok("x86_64");
    if x86 && std::env::var_os("MMHM_PORTABLE").is_none() {
        println!("cargo::rustc-cfg=x86simd");
    }
}
