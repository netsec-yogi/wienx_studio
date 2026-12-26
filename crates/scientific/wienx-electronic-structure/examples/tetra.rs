//! Runs `tetra` on files given by name: INT KGEN QTL [KLIST] PREFIX; writes PREFIX.dos1 and so on.
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let read = |p: &String| std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let (klist, prefix) = if args.len() > 4 {
        (Some(read(&args[3])), &args[4])
    } else {
        (None, &args[3])
    };
    match wienx_electronic_structure::dos::tetra(&read(&args[0]), &read(&args[1]), &read(&args[2]), klist.as_deref()) {
        Ok(d) => {
            for (name, text) in d.files {
                std::fs::write(format!("{prefix}.{name}"), text).unwrap();
            }
        }
        Err(e) => {
            eprintln!("{e}");
            std::process::exit(2);
        }
    }
}
