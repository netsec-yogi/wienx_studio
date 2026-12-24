//! Links the OpenBLAS of the system, which contains LAPACK.

fn main() {
    println!("cargo:rustc-link-lib=dylib=openblas");
}
