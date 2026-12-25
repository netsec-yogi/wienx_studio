//! Command-line entry point: every command is a function of `wienx-workflow`.

use std::process::ExitCode;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    wienx_workflow::run(&args)
}
