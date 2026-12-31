# Changelog

## 0.1.0 (Nardophyllum)

- First release: tRNAscan-SE 2.0.12 in Rust, its Infernal searches run in-process on mmhm
  0.1.5. Identical to tRNAscan-SE (predictions, every output file, messages and exit codes) in
  295 runs covering every Infernal-based mode, output file and error path. The legacy searches
  (`-L`, `-C`, `-t`, `-e`) are refused. Reads the covariance models and configuration file from
  a tRNAscan-SE 2.0.12 installation. GPL-3.0-or-later, as a work based on tRNAscan-SE.
