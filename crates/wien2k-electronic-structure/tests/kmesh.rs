//! k-meshes of the reference cases and properties every mesh must have.

use wien2k_crystal::Structure;
use wien2k_electronic_structure::kmesh::{generate, Density, KMesh, Reduction};
use wien2k_electronic_structure::kmesh_files;

fn reference(case: &str, extension: &str) -> String {
    let base = concat!(env!("CARGO_MANIFEST_DIR"), "/../../validation/reference");
    std::fs::read_to_string(format!("{base}/{case}/{case}.{extension}")).unwrap()
}

fn structure(case: &str) -> Structure {
    reference(case, "struct").parse().unwrap()
}

fn check_sums(k: &KMesh) {
    let mesh: u32 = k.divisions.iter().product();
    let weights: f64 = k.points.iter().map(|p| p.weight).sum();
    assert!((weights - f64::from(mesh)).abs() < 1e-9);
    assert_eq!(k.tetrahedra.iter().map(|t| t.multiplicity).sum::<u32>(), 6 * mesh);
}

#[test]
fn reference_files_are_reproduced_exactly() {
    for case in ["si", "gaas"] {
        let density = Density::Total(1000);
        let k = generate(&structure(case), density, false, Reduction::WithTimeReversal).unwrap();
        check_sums(&k);
        assert!(
            kmesh_files::klist(&k, density) == reference(case, "klist"),
            "{case}.klist differs"
        );
        assert!(
            kmesh_files::tetrahedra(&k) == reference(case, "kgen"),
            "{case}.kgen differs"
        );
    }
}

/// The mean of a function with the symmetry of the crystal must not depend on the reduction.
#[test]
fn reduced_and_full_mesh_give_the_same_mean() {
    let s = structure("gaas");
    // Shortest face-centred lattice vectors: a smooth function with full cubic symmetry.
    let a = s.lengths[0] / 2.0;
    let f = |k: [f64; 3]| {
        let c = k.map(|x| (x * a).cos());
        c[0] * c[1] + c[1] * c[2] + c[2] * c[0] + (c[0] * c[1] * c[2]).powi(2)
    };
    for shift in [false, true] {
        let mean = |r| {
            let k = generate(&s, Density::Divisions([6; 3]), shift, r).unwrap();
            check_sums(&k);
            (
                k.points.len(),
                k.points.iter().map(|p| p.weight * f(p.cartesian)).sum::<f64>() / 216.0,
            )
        };
        let (reduced, x) = mean(Reduction::WithTimeReversal);
        let (partly, y) = mean(Reduction::OperationsOnly);
        let (full, z) = mean(Reduction::None);
        assert!(reduced <= partly && partly < full);
        assert!((x - z).abs() < 1e-13 && (y - z).abs() < 1e-13);
    }
}

#[test]
fn unsuitable_requests_are_refused() {
    let s = structure("si");
    let make = |s: &Structure, d| generate(s, d, false, Reduction::WithTimeReversal).map(|k| k.divisions);
    assert!(make(&s, Density::Divisions([4, 4, 5])).is_err());
    assert!(make(&s, Density::Total(0)).is_err());
    assert!(make(&s, Density::Spacing(-0.1)).is_err());
    assert!(make(&s, Density::Spacing(1e-9)).is_err());
    assert_eq!(make(&s, Density::Total(1)).unwrap(), [1; 3]);
    // Cubic operations with a mesh that is not cubic; only the primitive lattice allows asking.
    let primitive = Structure {
        lattice: "P".into(),
        ..s.clone()
    };
    assert!(make(&primitive, Density::Divisions([3, 4, 5])).is_err());
    let bare = Structure {
        operations: Vec::new(),
        ..s
    };
    assert!(make(&bare, Density::Total(100)).is_err());
}
