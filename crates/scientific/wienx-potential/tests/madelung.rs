//! A check that does not use the original program: two point nuclei on the sites of the CsCl
//! structure in a uniform background of electrons. The spherical average of the potential about a
//! nucleus is `-2Z/r + C - (4π/3) ρ r²` (Ry), and the difference of the constants `C` of the two
//! sites follows from the Madelung constant of CsCl, 1.762674773, referred to the nearest-neighbour
//! distance: `C₁ - C₂ = 2 (Z₁ - Z₂) α / d`.

use wienx_crystal::{Site, Structure, SymmetryOperation};
use wienx_density::stars::{generate, Operation};
use wienx_math::Complex64;
use wienx_potential::{coulomb, Density, Settings, System};

const ALPHA_CSCL: f64 = 1.762_674_773_070_99;

fn site(index: i32, name: &str, z: f64, position: [f64; 3]) -> Site {
    Site {
        index,
        positions: vec![position],
        isplit: 8,
        name: name.into(),
        mesh_points: 781,
        r0: 1e-4,
        rmt: 2.0,
        z,
        local_rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    }
}

#[test]
fn madelung_constant_of_caesium_chloride() {
    let a = 6.0;
    let (z1, z2) = (3.0, 1.0);
    let unit = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let structure = Structure {
        title: "point charges in a uniform background".into(),
        lattice: "P".into(),
        space_group: String::new(),
        mode: "RELA".into(),
        lengths: [a; 3],
        angles: [90.0; 3],
        sites: vec![site(-1, "A", z1, [0.0; 3]), site(-2, "B", z2, [0.5; 3])],
        operations: vec![
            SymmetryOperation {
                rotation: unit,
                translation: [0.0; 3],
            },
            SymmetryOperation {
                rotation: unit.map(|row| row.map(|v| -v)),
                translation: [0.0; 3],
            },
        ],
    };
    let system = System::new(&structure).expect("structure");
    let rho0 = (z1 + z2) / system.lattice.volume;

    // Plane waves up to 16 bohr⁻¹; only the constant has a coefficient.
    let cell = wienx_density::Cell::new("P", [a; 3], [90.0; 3]).expect("cell");
    let operations: Vec<Operation> = system.operations.clone();
    let waves = generate(&cell, &operations, 16.0, None).expect("plane waves");
    let mut coefficients = vec![Complex64::new(0.0, 0.0); waves.vectors.len()];
    coefficients[0] = Complex64::new(rho0, 0.0);

    // In the spheres the L = 0 function of a density file is 4π r² ρ. A second harmonic with no density keeps the list longer
    // than one entry, which the original cannot handle (defect D-20).
    let sqfp = (4.0 * std::f64::consts::PI).sqrt();
    let spherical: Vec<f64> = system.atoms[0]
        .mesh()
        .iter()
        .map(|r| r * r * rho0 * sqfp * sqfp)
        .collect();
    let clm = vec![spherical, vec![0.0; 781]];
    let density = Density {
        iteration: 0,
        lm: vec![vec![(0, 0), (2, 0)]; 2],
        clm: vec![clm.clone(), clm],
        vectors: waves.vectors.clone(),
        coefficients,
    };
    let v = coulomb(&system, &density, Settings::default()).expect("coulomb");
    assert!(
        v.convergence.unwrap() < 1e-9,
        "plane-wave series not converged: {:?}",
        v.convergence
    );

    let d = a * 3.0f64.sqrt() / 2.0;
    let expected = 2.0 * (z1 - z2) * ALPHA_CSCL / d;
    let r = system.atoms[0].mesh();
    // The -2Z/r terms are taken out; the r² terms cancel between the two spheres.
    for point in [300, 600, 780] {
        let c1 = v.spheres[0][0][point] / sqfp + 2.0 * z1 / r[point];
        let c2 = v.spheres[1][0][point] / sqfp + 2.0 * z2 / r[point];
        assert!(
            (c1 - c2 - expected).abs() < 1e-8,
            "point {point}: {} instead of {expected}",
            c1 - c2
        );
    }
    // The curvature of the spherical average is that of the uniform background.
    let c = |p: usize| v.spheres[0][0][p] / sqfp + 2.0 * z1 / r[p];
    let curvature = (c(780) - c(600)) / (r[780] * r[780] - r[600] * r[600]);
    assert!(
        (curvature + 4.0 * std::f64::consts::PI / 3.0 * rho0).abs() < 1e-9,
        "curvature {curvature}"
    );
}
