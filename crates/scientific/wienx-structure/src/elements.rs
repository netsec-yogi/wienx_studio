//! Chemical elements.
//!
//! Masses are abridged standard atomic weights; for elements without stable isotopes the mass
//! number of a long-lived isotope. Covalent radii are those of Cordero et al., Dalton Trans. 2008,
//! 2832 (elements 1 to 96). The table was typed from memory of these sources and is used only for
//! the density, for close-contact warnings and for drawing bonds, never in electronic-structure
//! calculations.

use serde::Serialize;

/// One element.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Element {
    /// Nuclear charge.
    pub atomic_number: u32,
    /// Symbol.
    pub symbol: &'static str,
    /// English name.
    pub name: &'static str,
    /// Atomic mass in unified atomic mass units.
    pub mass: f64,
    /// Covalent radius in ångström, if tabulated.
    pub covalent_radius: Option<f64>,
}

const fn e(
    atomic_number: u32,
    symbol: &'static str,
    name: &'static str,
    mass: f64,
    covalent_radius: Option<f64>,
) -> Element {
    Element {
        atomic_number,
        symbol,
        name,
        mass,
        covalent_radius,
    }
}

/// All elements in order of atomic number.
pub const ELEMENTS: [Element; 118] = [
    e(1, "H", "Hydrogen", 1.008, Some(0.31)),
    e(2, "He", "Helium", 4.0026, Some(0.28)),
    e(3, "Li", "Lithium", 6.94, Some(1.28)),
    e(4, "Be", "Beryllium", 9.0122, Some(0.96)),
    e(5, "B", "Boron", 10.81, Some(0.84)),
    e(6, "C", "Carbon", 12.011, Some(0.76)),
    e(7, "N", "Nitrogen", 14.007, Some(0.71)),
    e(8, "O", "Oxygen", 15.999, Some(0.66)),
    e(9, "F", "Fluorine", 18.998, Some(0.57)),
    e(10, "Ne", "Neon", 20.18, Some(0.58)),
    e(11, "Na", "Sodium", 22.99, Some(1.66)),
    e(12, "Mg", "Magnesium", 24.305, Some(1.41)),
    e(13, "Al", "Aluminium", 26.982, Some(1.21)),
    e(14, "Si", "Silicon", 28.085, Some(1.11)),
    e(15, "P", "Phosphorus", 30.974, Some(1.07)),
    e(16, "S", "Sulfur", 32.06, Some(1.05)),
    e(17, "Cl", "Chlorine", 35.45, Some(1.02)),
    e(18, "Ar", "Argon", 39.95, Some(1.06)),
    e(19, "K", "Potassium", 39.098, Some(2.03)),
    e(20, "Ca", "Calcium", 40.078, Some(1.76)),
    e(21, "Sc", "Scandium", 44.956, Some(1.70)),
    e(22, "Ti", "Titanium", 47.867, Some(1.60)),
    e(23, "V", "Vanadium", 50.942, Some(1.53)),
    e(24, "Cr", "Chromium", 51.996, Some(1.39)),
    e(25, "Mn", "Manganese", 54.938, Some(1.39)),
    e(26, "Fe", "Iron", 55.845, Some(1.32)),
    e(27, "Co", "Cobalt", 58.933, Some(1.26)),
    e(28, "Ni", "Nickel", 58.693, Some(1.24)),
    e(29, "Cu", "Copper", 63.546, Some(1.32)),
    e(30, "Zn", "Zinc", 65.38, Some(1.22)),
    e(31, "Ga", "Gallium", 69.723, Some(1.22)),
    e(32, "Ge", "Germanium", 72.63, Some(1.20)),
    e(33, "As", "Arsenic", 74.922, Some(1.19)),
    e(34, "Se", "Selenium", 78.971, Some(1.20)),
    e(35, "Br", "Bromine", 79.904, Some(1.20)),
    e(36, "Kr", "Krypton", 83.798, Some(1.16)),
    e(37, "Rb", "Rubidium", 85.468, Some(2.20)),
    e(38, "Sr", "Strontium", 87.62, Some(1.95)),
    e(39, "Y", "Yttrium", 88.906, Some(1.90)),
    e(40, "Zr", "Zirconium", 91.224, Some(1.75)),
    e(41, "Nb", "Niobium", 92.906, Some(1.64)),
    e(42, "Mo", "Molybdenum", 95.95, Some(1.54)),
    e(43, "Tc", "Technetium", 97.0, Some(1.47)),
    e(44, "Ru", "Ruthenium", 101.07, Some(1.46)),
    e(45, "Rh", "Rhodium", 102.91, Some(1.42)),
    e(46, "Pd", "Palladium", 106.42, Some(1.39)),
    e(47, "Ag", "Silver", 107.87, Some(1.45)),
    e(48, "Cd", "Cadmium", 112.41, Some(1.44)),
    e(49, "In", "Indium", 114.82, Some(1.42)),
    e(50, "Sn", "Tin", 118.71, Some(1.39)),
    e(51, "Sb", "Antimony", 121.76, Some(1.39)),
    e(52, "Te", "Tellurium", 127.6, Some(1.38)),
    e(53, "I", "Iodine", 126.9, Some(1.39)),
    e(54, "Xe", "Xenon", 131.29, Some(1.40)),
    e(55, "Cs", "Caesium", 132.91, Some(2.44)),
    e(56, "Ba", "Barium", 137.33, Some(2.15)),
    e(57, "La", "Lanthanum", 138.91, Some(2.07)),
    e(58, "Ce", "Cerium", 140.12, Some(2.04)),
    e(59, "Pr", "Praseodymium", 140.91, Some(2.03)),
    e(60, "Nd", "Neodymium", 144.24, Some(2.01)),
    e(61, "Pm", "Promethium", 145.0, Some(1.99)),
    e(62, "Sm", "Samarium", 150.36, Some(1.98)),
    e(63, "Eu", "Europium", 151.96, Some(1.98)),
    e(64, "Gd", "Gadolinium", 157.25, Some(1.96)),
    e(65, "Tb", "Terbium", 158.93, Some(1.94)),
    e(66, "Dy", "Dysprosium", 162.5, Some(1.92)),
    e(67, "Ho", "Holmium", 164.93, Some(1.92)),
    e(68, "Er", "Erbium", 167.26, Some(1.89)),
    e(69, "Tm", "Thulium", 168.93, Some(1.90)),
    e(70, "Yb", "Ytterbium", 173.05, Some(1.87)),
    e(71, "Lu", "Lutetium", 174.97, Some(1.87)),
    e(72, "Hf", "Hafnium", 178.49, Some(1.75)),
    e(73, "Ta", "Tantalum", 180.95, Some(1.70)),
    e(74, "W", "Tungsten", 183.84, Some(1.62)),
    e(75, "Re", "Rhenium", 186.21, Some(1.51)),
    e(76, "Os", "Osmium", 190.23, Some(1.44)),
    e(77, "Ir", "Iridium", 192.22, Some(1.41)),
    e(78, "Pt", "Platinum", 195.08, Some(1.36)),
    e(79, "Au", "Gold", 196.97, Some(1.36)),
    e(80, "Hg", "Mercury", 200.59, Some(1.32)),
    e(81, "Tl", "Thallium", 204.38, Some(1.45)),
    e(82, "Pb", "Lead", 207.2, Some(1.46)),
    e(83, "Bi", "Bismuth", 208.98, Some(1.48)),
    e(84, "Po", "Polonium", 209.0, Some(1.40)),
    e(85, "At", "Astatine", 210.0, Some(1.50)),
    e(86, "Rn", "Radon", 222.0, Some(1.50)),
    e(87, "Fr", "Francium", 223.0, Some(2.60)),
    e(88, "Ra", "Radium", 226.0, Some(2.21)),
    e(89, "Ac", "Actinium", 227.0, Some(2.15)),
    e(90, "Th", "Thorium", 232.04, Some(2.06)),
    e(91, "Pa", "Protactinium", 231.04, Some(2.00)),
    e(92, "U", "Uranium", 238.03, Some(1.96)),
    e(93, "Np", "Neptunium", 237.0, Some(1.90)),
    e(94, "Pu", "Plutonium", 244.0, Some(1.87)),
    e(95, "Am", "Americium", 243.0, Some(1.80)),
    e(96, "Cm", "Curium", 247.0, Some(1.69)),
    e(97, "Bk", "Berkelium", 247.0, None),
    e(98, "Cf", "Californium", 251.0, None),
    e(99, "Es", "Einsteinium", 252.0, None),
    e(100, "Fm", "Fermium", 257.0, None),
    e(101, "Md", "Mendelevium", 258.0, None),
    e(102, "No", "Nobelium", 259.0, None),
    e(103, "Lr", "Lawrencium", 266.0, None),
    e(104, "Rf", "Rutherfordium", 267.0, None),
    e(105, "Db", "Dubnium", 268.0, None),
    e(106, "Sg", "Seaborgium", 269.0, None),
    e(107, "Bh", "Bohrium", 270.0, None),
    e(108, "Hs", "Hassium", 277.0, None),
    e(109, "Mt", "Meitnerium", 278.0, None),
    e(110, "Ds", "Darmstadtium", 281.0, None),
    e(111, "Rg", "Roentgenium", 282.0, None),
    e(112, "Cn", "Copernicium", 285.0, None),
    e(113, "Nh", "Nihonium", 286.0, None),
    e(114, "Fl", "Flerovium", 289.0, None),
    e(115, "Mc", "Moscovium", 290.0, None),
    e(116, "Lv", "Livermorium", 293.0, None),
    e(117, "Ts", "Tennessine", 294.0, None),
    e(118, "Og", "Oganesson", 294.0, None),
];

/// Element with the given symbol. Case is ignored, so `SI`, `si` and `Si` are the same.
pub fn by_symbol(symbol: &str) -> Option<&'static Element> {
    ELEMENTS.iter().find(|e| e.symbol.eq_ignore_ascii_case(symbol))
}

/// Element with the given atomic number.
pub fn by_number(z: u32) -> Option<&'static Element> {
    ELEMENTS.get((z as usize).checked_sub(1)?)
}

/// Element named at the start of a site label or type symbol such as `Fe3+`, `O2-`, `Si1` or `CA2`.
pub fn from_label(text: &str) -> Option<&'static Element> {
    let letters: String = text.trim().chars().take_while(char::is_ascii_alphabetic).collect();
    let two = letters.get(..2).and_then(by_symbol);
    two.or_else(|| letters.get(..1).and_then(by_symbol))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_is_ordered_and_searchable() {
        assert!(ELEMENTS
            .iter()
            .enumerate()
            .all(|(i, e)| e.atomic_number as usize == i + 1));
        assert_eq!(by_symbol("au").unwrap().atomic_number, 79);
        assert_eq!(by_number(14).unwrap().symbol, "Si");
        assert!(by_number(0).is_none() && by_number(119).is_none() && by_symbol("Xx").is_none());
        assert_eq!(from_label("Fe3+").unwrap().symbol, "Fe");
        assert_eq!(from_label("O2-").unwrap().symbol, "O");
        assert_eq!(from_label("CA2").unwrap().symbol, "Ca");
        assert_eq!(from_label("C1").unwrap().symbol, "C");
        assert!(from_label("12").is_none());
    }
}
