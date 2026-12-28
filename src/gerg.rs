//! Compressibility and viscosity of natural gases, hydrogen and their mixtures.
//!
//! The equation of state is GERG-2008 (ISO 20765-2) for 18 of its 21 components: Kunz, O. &
//! Wagner, W. (2012), Journal of Chemical & Engineering Data 57(11):3032–3091,
//! doi:10.1021/je300655b. The formulation and most coefficients are those of Kunz, O., Klimeck,
//! R., Wagner, W. & Jaeschke, M. (2007), The GERG-2004 Wide-Range Equation of State for Natural
//! Gases and Other Mixtures, GERG TM15, VDI Verlag; the edition of 2008 takes isopentane and
//! carbon monoxide from Lemmon, E.W. & Span, R. (2006), Journal of Chemical & Engineering Data
//! 51(3):785–850, doi:10.1021/je050186n. The reduced residual Helmholtz energy of a mixture is
//! `α = Σ xᵢ·αᵢ(δ, τ) + Σ Σ xᵢ·xⱼ·Fᵢⱼ·αᵢⱼ(δ, τ)` with `δ = ρ/ρ_r(x)`, `τ = T_r(x)/T`, and
//! `Z = 1 + δ·∂α/∂δ` (TM15, eq. 7.1 to 7.10).
//!
//! A gas network has one temperature, so [`Isotherm`] evaluates the powers of `τ` once and
//! gathers the terms with equal exponents of `δ`.
#![allow(clippy::unreadable_literal)]
#![deny(clippy::indexing_slicing)]

use crate::fluid::R;
use crate::math::{cbrt, exp, pow};

/// The highest absolute pressure of the equation's normal range, 350 bar (TM15, §7.13.1).
pub(crate) const MAX_PRESSURE: f64 = 350e5;

type Term = (usize, i32, f64);
type Departure = (i32, f64, f64, Option<[f64; 4]>);

struct Pure {
    /// Critical density, mol/m³.
    density: f64,
    /// Critical temperature, K.
    temperature: f64,
    /// kg/mol.
    molar_mass: f64,
    /// Pa·s at 288.15 K, and the exponent of the temperature.
    viscosity: (f64, f64),
    terms: &'static [Term],
    n: &'static [f64],
}

/// A component of a gas mixture.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[allow(missing_docs)]
pub enum Component {
    Methane,
    Nitrogen,
    CarbonDioxide,
    Ethane,
    Propane,
    Butane,
    Isobutane,
    Pentane,
    Isopentane,
    Hexane,
    Heptane,
    Octane,
    Hydrogen,
    Oxygen,
    CarbonMonoxide,
    Water,
    Helium,
    Argon,
}

impl Component {
    /// Every component.
    pub const ALL: [Component; 18] = [
        Component::Methane,
        Component::Nitrogen,
        Component::CarbonDioxide,
        Component::Ethane,
        Component::Propane,
        Component::Butane,
        Component::Isobutane,
        Component::Pentane,
        Component::Isopentane,
        Component::Hexane,
        Component::Heptane,
        Component::Octane,
        Component::Hydrogen,
        Component::Oxygen,
        Component::CarbonMonoxide,
        Component::Water,
        Component::Helium,
        Component::Argon,
    ];

    /// The name in pipegrid JSON and Python, such as `carbon_dioxide`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Component::Methane => "methane",
            Component::Nitrogen => "nitrogen",
            Component::CarbonDioxide => "carbon_dioxide",
            Component::Ethane => "ethane",
            Component::Propane => "propane",
            Component::Butane => "butane",
            Component::Isobutane => "isobutane",
            Component::Pentane => "pentane",
            Component::Isopentane => "isopentane",
            Component::Hexane => "hexane",
            Component::Heptane => "heptane",
            Component::Octane => "octane",
            Component::Hydrogen => "hydrogen",
            Component::Oxygen => "oxygen",
            Component::CarbonMonoxide => "carbon_monoxide",
            Component::Water => "water",
            Component::Helium => "helium",
            Component::Argon => "argon",
        }
    }

    /// The component called `name`.
    #[must_use]
    pub fn from_name(name: &str) -> Option<Component> {
        Component::ALL.into_iter().find(|c| c.name() == name)
    }
}

/// Mole fractions in the order of [`Component::ALL`].
pub(crate) type Fractions = [f64; 18];

/// The components present, with their fractions.
fn present(x: &Fractions) -> impl Iterator<Item = (f64, &'static Pure)> {
    x.iter().copied().zip(&PURE).filter(|(x, _)| *x > 0.0)
}

/// Molar superior calorific values at 25 °C in kJ/mol, in the order of [`Component::ALL`]
/// (ISO 6976:2016, Table 3).
const COMBUSTION: Fractions = [
    890.58, 0.0, 0.0, 1560.69, 2219.17, 2877.40, 2868.20, 3535.77, 3528.83, 4194.95, 4853.43, 5511.80,
    285.83, 0.0, 282.98, 44.013, 0.0, 0.0,
];

/// Heat of combustion at 25 °C, water condensed, J/mol.
pub(crate) fn combustion(x: &Fractions) -> f64 {
    x.iter().zip(&COMBUSTION).map(|(x, h)| x * h * 1e3).sum()
}

pub(crate) fn molar_mass(x: &Fractions) -> f64 {
    present(x).map(|(x, c)| x * c.molar_mass).sum()
}

/// Reducing density (mol/m³) and temperature (K) of a mixture (TM15, eq. 7.9 and 7.10).
fn reducing(x: &Fractions) -> (f64, f64) {
    let (mut volume, mut temperature) = (0.0, 0.0);
    for (i, (&xi, a)) in x.iter().zip(&PURE).enumerate().filter(|(_, (x, _))| **x > 0.0) {
        volume += xi * xi / a.density;
        temperature += xi * xi * a.temperature;
        for (j, (&xj, b)) in x.iter().zip(&PURE).enumerate().skip(i + 1).filter(|(_, (x, _))| **x > 0.0) {
            let (bv, gv, bt, gt) = BINARY
                .iter()
                .find(|p| (p.0, p.1) == (i, j))
                .map_or((1.0, 1.0, 1.0, 1.0), |p| (p.2, p.3, p.4, p.5));
            let weight = |beta: f64| 2.0 * xi * xj * (xi + xj) / (beta * beta * xi + xj);
            let edge = 1.0 / cbrt(a.density) + 1.0 / cbrt(b.density);
            volume += weight(bv) * bv * gv * edge * edge * edge / 8.0;
            temperature += weight(bt) * bt * gt * (a.temperature * b.temperature).sqrt();
        }
    }
    (1.0 / volume, temperature)
}

/// `k·δ^d·e^(−η·(δ−ε)² − β·(δ−γ))`.
#[derive(Clone, Copy, Debug)]
struct Gauss {
    k: f64,
    d: i32,
    shape: [f64; 4],
}

/// A gas at one temperature.
#[derive(Clone, Debug)]
pub(crate) struct Isotherm {
    /// K.
    t: f64,
    /// Reducing density, mol/m³.
    density: f64,
    /// Coefficients of `δ^d·e^(−δ^c)` by `c` (0 to 6) and `d` (0 to 7).
    sums: [[f64; 8]; 7],
    gauss: Vec<Gauss>,
    /// Second virial coefficient times the reducing density: `Z = 1 + virial·δ` for a thin gas.
    virial: f64,
}

impl Isotherm {
    pub fn new(x: &Fractions, t: f64) -> Isotherm {
        let (density, temperature) = reducing(x);
        Isotherm::at(x, t, density, temperature / t)
    }

    fn at(x: &Fractions, t: f64, density: f64, tau: f64) -> Isotherm {
        let mut sums = [[0.0; 8]; 7];
        let mut add = |c: usize, d: i32, k: f64| {
            if let Some(s) = sums.get_mut(c).and_then(|row| row.get_mut(d as usize)) {
                *s += k;
            }
        };
        let mut gauss = Vec::new();
        for (x, pure) in present(x) {
            for (&(c, d, t), n) in pure.terms.iter().zip(pure.n) {
                add(c, d, x * n * pow(tau, t));
            }
        }
        for &(i, j, f, terms) in &DEPARTURES {
            let weight = f * x.get(i).copied().unwrap_or(0.0) * x.get(j).copied().unwrap_or(0.0);
            if weight != 0.0 {
                for &(d, t, n, shape) in terms {
                    let k = weight * n * pow(tau, t);
                    match shape {
                        None => add(0, d, k),
                        Some(shape) => gauss.push(Gauss { k, d, shape }),
                    }
                }
            }
        }
        let mut gas = Isotherm { t, density, sums, gauss, virial: 0.0 };
        gas.virial = gas.residual(1e-6).0 * 1e6;
        gas
    }

    /// `Z − 1 = δ·∂α/∂δ` and its derivative by `ln δ`.
    fn residual(&self, delta: f64) -> (f64, f64) {
        let (mut z, mut dz) = (0.0, 0.0);
        let mut power = 1.0;
        for (c, row) in self.sums.iter().enumerate() {
            if c > 0 {
                power *= delta;
            }
            if row.iter().all(|k| *k == 0.0) {
                continue;
            }
            // e^(−δ^c), and c·δ^c, its part of every logarithmic derivative.
            let (decay, steep) = if c == 0 { (1.0, 0.0) } else { (exp(-power), c as f64 * power) };
            let mut dd = decay;
            for (d, k) in row.iter().enumerate().skip(1) {
                dd *= delta;
                let slope = d as f64 - steep;
                z += k * dd * slope;
                dz += k * dd * (slope * slope - c as f64 * steep);
            }
        }
        for g in &self.gauss {
            let [eta, eps, beta, gamma] = g.shape;
            let value = g.k
                * (0..g.d).fold(1.0, |p, _| p * delta)
                * exp(-eta * (delta - eps) * (delta - eps) - beta * (delta - gamma));
            let slope = f64::from(g.d) - 2.0 * eta * delta * (delta - eps) - beta * delta;
            z += value * slope;
            dz += value * (slope * slope - 2.0 * eta * delta * (2.0 * delta - eps) - beta * delta);
        }
        (z, dz)
    }

    /// Molar density of the gas in mol/m³ at `p` Pa; `NaN` when there is no gas at that
    /// pressure. Newton's method from the virial equation's estimate, or from below the range
    /// where `∂p/∂ρ < 0` that separates gas and liquid, in steps too short to leap over it.
    pub fn density(&self, p: f64) -> f64 {
        let ideal = p / (R * self.t);
        if ideal == 0.0 {
            return 0.0;
        }
        let estimate = ideal * (1.0 - self.virial * ideal / self.density).max(0.5);
        let mut rho = estimate.min(0.3 * self.density);
        for _ in 0..100 {
            let (z, dz) = self.residual(rho / self.density);
            let slope = 1.0 + z + dz;
            if slope.is_nan() || slope <= 0.0 {
                return f64::NAN;
            }
            let step = ((ideal / rho - 1.0 - z) / slope).clamp(-0.5, 0.1);
            rho *= 1.0 + step;
            // The next correction is of the order of this one squared.
            if step.abs() <= 1e-5 {
                return rho;
            }
        }
        f64::NAN
    }

    /// Compressibility factor at `p` Pa; `NaN` when the gas condenses.
    pub fn compressibility(&self, p: f64) -> f64 {
        if p == 0.0 { 1.0 } else { p / (self.density(p) * R * self.t) }
    }
}

/// Dynamic viscosity (Pa·s) of the dilute mixture at `t` K: Wilke, C.R. (1950), The Journal of
/// Chemical Physics 18(4):517–519, doi:10.1063/1.1747673.
pub(crate) fn dilute_viscosity(x: &Fractions, t: f64) -> f64 {
    let mu = |c: &Pure| c.viscosity.0 * pow(t / 288.15, c.viscosity.1);
    present(x)
        .map(|(xi, a)| {
            let sum: f64 = present(x)
                .map(|(xj, b)| {
                    let ratio = b.molar_mass / a.molar_mass;
                    let root = 1.0 + (mu(a) / mu(b) * ratio.sqrt()).sqrt();
                    xj * root * root / (8.0 * (1.0 + 1.0 / ratio)).sqrt()
                })
                .sum();
            xi * mu(a) / sum
        })
        .sum()
}

/// What the viscosity (Pa·s) of a dense gas adds to the dilute one, by `ρ/ρ_c`: Jossi, J.A.,
/// Stiel, L.I. & Thodos, G. (1962), `AIChE` Journal 8(1):59–63, doi:10.1002/aic.690080116. The
/// mixture's critical point is the reducing point of its equation of state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct DenseViscosity {
    /// Reducing density, mol/m³.
    density: f64,
    /// Pa·s per unit of the correlation.
    unit: f64,
}

impl DenseViscosity {
    pub fn new(x: &Fractions) -> DenseViscosity {
        let (density, temperature) = reducing(x);
        let (z, _) = Isotherm::at(x, temperature, density, 1.0).residual(1.0);
        let atmospheres = density * R * temperature * (1.0 + z) / 101_325.0;
        // ξ = T_c^(1/6)·M^(−1/2)·p_c^(−2/3) with M in g/mol and p_c in atm, for viscosities in cP.
        let xi = pow(temperature, 1.0 / 6.0) / ((molar_mass(x) * 1e3).sqrt() * pow(atmospheres, 2.0 / 3.0));
        DenseViscosity { density, unit: 1e-3 / xi }
    }

    /// At `density` mol/m³.
    pub fn excess(&self, density: f64) -> f64 {
        let r = density / self.density;
        let root = 0.1023 + r * (0.023364 + r * (0.058533 + r * (-0.040758 + r * 0.0093324)));
        self.unit * (root * root * root * root - 1e-4)
    }
}

/// `(c, d, t)` of `n·τ^t·δ^d·e^(−δ^c)`, no exponential for `c = 0` (TM15, table A3.2).
const SHORT: [Term; 12] = [
    (0, 1, 0.25),
    (0, 1, 1.125),
    (0, 1, 1.5),
    (0, 2, 1.375),
    (0, 3, 0.25),
    (0, 7, 0.875),
    (1, 2, 0.625),
    (1, 5, 1.75),
    (2, 1, 3.625),
    (2, 4, 3.625),
    (3, 3, 14.5),
    (3, 4, 12.0),
];
/// TM15, table A3.3.
const LONG: [Term; 24] = [
    (0, 1, 0.125),
    (0, 1, 1.125),
    (0, 2, 0.375),
    (0, 2, 1.125),
    (0, 4, 0.625),
    (0, 4, 1.5),
    (1, 1, 0.625),
    (1, 1, 2.625),
    (1, 1, 2.75),
    (1, 2, 2.125),
    (1, 3, 2.0),
    (1, 6, 1.75),
    (2, 2, 4.5),
    (2, 3, 4.75),
    (2, 3, 5.0),
    (2, 4, 4.0),
    (2, 4, 4.5),
    (3, 2, 7.5),
    (3, 3, 14.0),
    (3, 4, 11.5),
    (6, 5, 26.0),
    (6, 6, 28.0),
    (6, 6, 30.0),
    (6, 7, 16.0),
];
/// TM15, table A3.4.
const CARBON_DIOXIDE_TERMS: [Term; 22] = [
    (0, 1, 0.0),
    (0, 1, 1.25),
    (0, 2, 1.625),
    (0, 3, 0.375),
    (1, 3, 0.375),
    (1, 3, 1.375),
    (1, 4, 1.125),
    (1, 5, 1.375),
    (1, 6, 0.125),
    (1, 6, 1.625),
    (2, 1, 3.75),
    (2, 4, 3.5),
    (3, 1, 7.5),
    (3, 1, 8.0),
    (3, 3, 6.0),
    (3, 3, 16.0),
    (3, 4, 11.0),
    (5, 5, 24.0),
    (5, 5, 26.0),
    (5, 5, 28.0),
    (6, 5, 24.0),
    (6, 5, 26.0),
];
/// TM15, table A3.4.
const HYDROGEN_TERMS: [Term; 14] = [
    (0, 1, 0.5),
    (0, 1, 0.625),
    (0, 2, 0.375),
    (0, 2, 0.625),
    (0, 4, 1.125),
    (1, 1, 2.625),
    (1, 5, 0.0),
    (1, 5, 0.25),
    (1, 5, 1.375),
    (2, 1, 4.0),
    (2, 1, 4.25),
    (3, 2, 5.0),
    (3, 5, 8.0),
    (5, 1, 8.0),
];
/// TM15, table A3.4.
const WATER_TERMS: [Term; 16] = [
    (0, 1, 0.5),
    (0, 1, 1.25),
    (0, 1, 1.875),
    (0, 2, 0.125),
    (0, 2, 1.5),
    (0, 3, 1.0),
    (0, 4, 0.75),
    (1, 1, 1.5),
    (1, 5, 0.625),
    (1, 5, 2.625),
    (2, 1, 5.0),
    (2, 2, 4.0),
    (2, 4, 4.5),
    (3, 4, 3.0),
    (5, 1, 4.0),
    (5, 1, 6.0),
];
/// TM15, table A3.4.
const HELIUM_TERMS: [Term; 12] = [
    (0, 1, 0.0),
    (0, 1, 0.125),
    (0, 1, 0.75),
    (0, 4, 1.0),
    (1, 1, 0.75),
    (1, 3, 2.625),
    (1, 5, 0.125),
    (1, 5, 1.25),
    (1, 5, 2.0),
    (2, 2, 1.0),
    (3, 1, 4.5),
    (3, 2, 5.0),
];
/// TM15, tables A3.2 to A3.5; viscosities in the dilute gas at 15 °C, and their exponents between
/// 0 °C and 30 °C, from the NIST Chemistry `WebBook`, SRD 69.
const PURE: [Pure; 18] = [
    Pure {
        density: 10.139342719e3,
        temperature: 190.564,
        molar_mass: 16.04246e-3,
        viscosity: (10.7375e-6, 0.879),
        terms: &LONG,
        n: &[
            0.57335704239162,
            -0.16760687523730e1,
            0.23405291834916,
            -0.21947376343441,
            0.16369201404128e-1,
            0.15004406389280e-1,
            0.98990489492918e-1,
            0.58382770929055,
            -0.74786867560390,
            0.30033302857974,
            0.20985543806568,
            -0.18590151133061e-1,
            -0.15782558339049,
            0.12716735220791,
            -0.32019743894346e-1,
            -0.68049729364536e-1,
            0.24291412853736e-1,
            0.51440451639444e-2,
            -0.19084949733532e-1,
            0.55229677241291e-2,
            -0.44197392976085e-2,
            0.40061416708429e-1,
            -0.33752085907575e-1,
            -0.25127658213357e-2,
        ],
    },
    Pure {
        density: 11.1839e3,
        temperature: 126.192,
        molar_mass: 28.0134e-3,
        viscosity: (17.3257e-6, 0.781),
        terms: &LONG,
        n: &[
            0.59889711801201,
            -0.16941557480731e1,
            0.24579736191718,
            -0.23722456755175,
            0.17954918715141e-1,
            0.14592875720215e-1,
            0.10008065936206,
            0.73157115385532,
            -0.88372272336366,
            0.31887660246708,
            0.20766491728799,
            -0.19379315454158e-1,
            -0.16936641554983,
            0.13546846041701,
            -0.33066712095307e-1,
            -0.60690817018557e-1,
            0.12797548292871e-1,
            0.58743664107299e-2,
            -0.18451951971969e-1,
            0.47226622042472e-2,
            -0.52024079680599e-2,
            0.43563505956635e-1,
            -0.36251690750939e-1,
            -0.28974026866543e-2,
        ],
    },
    Pure {
        density: 10.624978698e3,
        temperature: 304.1282,
        molar_mass: 44.0095e-3,
        viscosity: (14.4264e-6, 0.959),
        terms: &CARBON_DIOXIDE_TERMS,
        n: &[
            0.52646564804653,
            -0.14995725042592e1,
            0.27329786733782,
            0.12949500022786,
            0.15404088341841,
            -0.58186950946814,
            -0.18022494838296,
            -0.95389904072812e-1,
            -0.80486819317679e-2,
            -0.35547751273090e-1,
            -0.28079014882405,
            -0.82435890081677e-1,
            0.10832427979006e-1,
            -0.67073993161097e-2,
            -0.46827907600524e-2,
            -0.28359911832177e-1,
            0.19500174744098e-1,
            -0.21609137507166,
            0.43772794926972,
            -0.22130790113593,
            0.15190189957331e-1,
            -0.15380948953300e-1,
        ],
    },
    Pure {
        density: 6.87085454e3,
        temperature: 305.322,
        molar_mass: 30.06904e-3,
        viscosity: (8.9268e-6, 0.957),
        terms: &LONG,
        n: &[
            0.63596780450714,
            -0.17377981785459e1,
            0.28914060926272,
            -0.33714276845694,
            0.22405964699561e-1,
            0.15715424886913e-1,
            0.11450634253745,
            0.10612049379745e1,
            -0.12855224439423e1,
            0.39414630777652,
            0.31390924682041,
            -0.21592277117247e-1,
            -0.21723666564905,
            -0.28999574439489,
            0.42321173025732,
            0.46434100259260e-1,
            -0.13138398329741,
            0.11492850364368e-1,
            -0.33387688429909e-1,
            0.15183171583644e-1,
            -0.47610805647657e-2,
            0.46917166277885e-1,
            -0.39401755804649e-1,
            -0.32569956247611e-2,
        ],
    },
    Pure {
        density: 5.000043088e3,
        temperature: 369.825,
        molar_mass: 44.09562e-3,
        viscosity: (7.8609e-6, 0.981),
        terms: &SHORT,
        n: &[
            0.10403973107358e1,
            -0.28318404081403e1,
            0.84393809606294,
            -0.76559591850023e-1,
            0.94697373057280e-1,
            0.24796475497006e-3,
            0.27743760422870,
            -0.43846000648377e-1,
            -0.26991064784350,
            -0.69313413089860e-1,
            -0.29632145981653e-1,
            0.14040126751380e-1,
        ],
    },
    Pure {
        density: 3.920016792e3,
        temperature: 425.125,
        molar_mass: 58.1222e-3,
        viscosity: (7.1648e-6, 0.982),
        terms: &SHORT,
        n: &[
            0.10626277411455e1,
            -0.28620951828350e1,
            0.88738233403777,
            -0.12570581155345,
            0.10286308708106,
            0.25358040602654e-3,
            0.32325200233982,
            -0.37950761057432e-1,
            -0.32534802014452,
            -0.79050969051011e-1,
            -0.20636720547775e-1,
            0.57053809334750e-2,
        ],
    },
    Pure {
        density: 3.86014294e3,
        temperature: 407.817,
        molar_mass: 58.1222e-3,
        viscosity: (7.2766e-6, 0.963),
        terms: &SHORT,
        n: &[
            0.10429331589100e1,
            -0.28184272548892e1,
            0.86176232397850,
            -0.10613619452487,
            0.98615749302134e-1,
            0.23948208682322e-3,
            0.30330004856950,
            -0.41598156135099e-1,
            -0.29991937470058,
            -0.80369342764109e-1,
            -0.29761373251151e-1,
            0.13059630303140e-1,
        ],
    },
    Pure {
        density: 3.215577588e3,
        temperature: 469.7,
        molar_mass: 72.14878e-3,
        viscosity: (6.5144e-6, 1.031),
        terms: &SHORT,
        n: &[
            0.10968643098001e1,
            -0.29988888298061e1,
            0.99516886799212,
            -0.16170708558539,
            0.11334460072775,
            0.26760595150748e-3,
            0.40979881986931,
            -0.40876423083075e-1,
            -0.38169482469447,
            -0.10931956843993,
            -0.32073223327990e-1,
            0.16877016216975e-1,
        ],
    },
    Pure {
        density: 3.271e3,
        temperature: 460.35,
        molar_mass: 72.14878e-3,
        viscosity: (6.8193e-6, 1.032),
        terms: &SHORT,
        n: &[
            1.0963, -3.0402, 1.0317, -0.15410, 0.11535, 0.00029809, 0.39571, -0.045881, -0.35804, -0.10107,
            -0.035484, 0.018156,
        ],
    },
    Pure {
        density: 2.705877875e3,
        temperature: 507.82,
        molar_mass: 86.17536e-3,
        viscosity: (6.0735e-6, 1.009),
        terms: &SHORT,
        n: &[
            0.10553238013661e1,
            -0.26120615890629e1,
            0.76613882967260,
            -0.29770320622459,
            0.11879907733358,
            0.27922861062617e-3,
            0.46347589844105,
            0.11433196980297e-1,
            -0.48256968738131,
            -0.93750558924659e-1,
            -0.67273247155994e-2,
            -0.51141583585428e-2,
        ],
    },
    Pure {
        density: 2.315324434e3,
        temperature: 540.13,
        molar_mass: 100.20194e-3,
        viscosity: (5.6831e-6, 0.957),
        terms: &SHORT,
        n: &[
            0.10543747645262e1,
            -0.26500681506144e1,
            0.81730047827543,
            -0.30451391253428,
            0.12253868710800,
            0.27266472743928e-3,
            0.49865825681670,
            -0.71432815084176e-3,
            -0.54236895525450,
            -0.13801821610756,
            -0.61595287380011e-2,
            0.48602510393022e-3,
        ],
    },
    Pure {
        density: 2.056404127e3,
        temperature: 569.32,
        molar_mass: 114.22852e-3,
        viscosity: (5.5463e-6, 0.968),
        terms: &SHORT,
        n: &[
            0.10722544875633e1,
            -0.24632951172003e1,
            0.65386674054928,
            -0.36324974085628,
            0.12713269626764,
            0.30713572777930e-3,
            0.52656856987540,
            0.19362862857653e-1,
            -0.58939426849155,
            -0.14069963991934,
            -0.78966330500036e-2,
            0.33036597968109e-2,
        ],
    },
    Pure {
        density: 14.94e3,
        temperature: 33.19,
        molar_mass: 2.01588e-3,
        viscosity: (8.6921e-6, 0.692),
        terms: &HYDROGEN_TERMS,
        n: &[
            0.53579928451252e1,
            -0.62050252530595e1,
            0.13830241327086,
            -0.71397954896129e-1,
            0.15474053959733e-1,
            -0.14976806405771,
            -0.26368723988451e-1,
            0.56681303156066e-1,
            -0.60063958030436e-1,
            -0.45043942027132,
            0.42478840244500,
            -0.21997640827139e-1,
            -0.10499521374530e-1,
            -0.28955902866816e-2,
        ],
    },
    Pure {
        density: 13.63e3,
        temperature: 154.595,
        molar_mass: 31.9988e-3,
        viscosity: (19.9712e-6, 0.810),
        terms: &SHORT,
        n: &[
            0.88878286369701,
            -0.24879433312148e1,
            0.59750190775886,
            0.96501817061881e-2,
            0.71970428712770e-1,
            0.22337443000195e-3,
            0.18558686391474,
            -0.38129368035760e-1,
            -0.15352245383006,
            -0.26726814910919e-1,
            -0.25675298677127e-1,
            0.95714302123668e-2,
        ],
    },
    Pure {
        density: 10.85e3,
        temperature: 132.86,
        molar_mass: 28.0101e-3,
        viscosity: (17.2890e-6, 0.780),
        terms: &SHORT,
        n: &[
            0.90554, -2.4515, 0.53149, 0.024173, 0.072156, 0.00018818, 0.19405, -0.043268, -0.12778,
            -0.027896, -0.034154, 0.016329,
        ],
    },
    Pure {
        density: 17.87371609e3,
        temperature: 647.096,
        molar_mass: 18.01528e-3,
        viscosity: (9.3945e-6, 0.942),
        terms: &WATER_TERMS,
        n: &[
            0.82728408749586,
            -0.18602220416584e1,
            -0.11199009613744e1,
            0.15635753976056,
            0.87375844859025,
            -0.36674403715731,
            0.53987893432436e-1,
            0.10957690214499e1,
            0.53213037828563e-1,
            0.13050533930825e-1,
            -0.41079520434476,
            0.14637443344120,
            -0.55726838623719e-1,
            -0.11201774143800e-1,
            -0.66062758068099e-2,
            0.46918522004538e-2,
        ],
    },
    Pure {
        density: 17.399e3,
        temperature: 5.1953,
        molar_mass: 4.002602e-3,
        viscosity: (19.3845e-6, 0.683),
        terms: &HELIUM_TERMS,
        n: &[
            -0.45579024006737,
            0.12516390754925e1,
            -0.15438231650621e1,
            0.20467489707221e-1,
            -0.34476212380781,
            -0.20858459512787e-1,
            0.16227414711778e-1,
            -0.57471818200892e-1,
            0.19462416430715e-1,
            -0.33295680123020e-1,
            -0.10863577372367e-1,
            -0.22173365245954e-1,
        ],
    },
    Pure {
        density: 13.407429659e3,
        temperature: 150.687,
        molar_mass: 39.948e-3,
        viscosity: (21.9695e-6, 0.842),
        terms: &SHORT,
        n: &[
            0.85095714803969,
            -0.24003222943480e1,
            0.54127841476466,
            0.16919770692538e-1,
            0.68825965019035e-1,
            0.21428032815338e-3,
            0.17429895321992,
            -0.33654495604194e-1,
            -0.13526799857691,
            -0.16387350791552e-1,
            -0.24987666851475e-1,
            0.88769204815709e-2,
        ],
    },
];
/// `(i, j, β_v, γ_v, β_T, γ_T)` (TM15, table A3.8; for isopentane and carbon monoxide
/// the combining rule with the critical points above where that table uses it); the pairs left
/// out have 1 throughout.
const BINARY: [(usize, usize, f64, f64, f64, f64); 111] = [
    (0, 1, 0.998721377, 1.013950311, 0.99809883, 0.979273013),
    (0, 2, 0.999518072, 1.002806594, 1.02262449, 0.975665369),
    (0, 3, 0.997547866, 1.006617867, 0.996336508, 1.049707697),
    (0, 4, 1.00482707, 1.038470657, 0.989680305, 1.098655531),
    (0, 5, 0.979105972, 1.045375122, 0.99417491, 1.171607691),
    (0, 6, 1.011240388, 1.054319053, 0.980315756, 1.161117729),
    (0, 7, 0.94833012, 1.124508039, 0.992127525, 1.249173968),
    (0, 8, 1.0, 1.343685343, 1.0, 1.188899743),
    (0, 9, 0.958015294, 1.052643846, 0.981844797, 1.330570181),
    (0, 10, 0.962050831, 1.156655935, 0.977431529, 1.379850328),
    (0, 11, 0.994740603, 1.116549372, 0.957473785, 1.449245409),
    (0, 12, 1.0, 1.018702573, 1.0, 1.352643115),
    (0, 13, 1.0, 1.0, 1.0, 0.95),
    (0, 14, 0.997340772, 1.006102927, 0.987411732, 0.987473033),
    (0, 15, 1.012783169, 1.585018334, 1.063333913, 0.775810513),
    (0, 16, 1.0, 0.881405683, 1.0, 3.159776855),
    (0, 17, 1.034630259, 1.014678542, 0.990954281, 0.989843388),
    (1, 2, 0.977794634, 1.047578256, 1.005894529, 1.107654104),
    (1, 3, 0.978880168, 1.042352891, 1.007671428, 1.098650964),
    (1, 4, 0.974424681, 1.081025408, 1.002677329, 1.201264026),
    (1, 5, 0.99608261, 1.146949309, 0.994515234, 1.304886838),
    (1, 6, 0.98641583, 1.100576129, 0.99286813, 1.284462634),
    (1, 7, 1.0, 1.078877166, 1.0, 1.419029041),
    (1, 8, 1.0, 1.154135439, 1.0, 1.38177077),
    (1, 9, 1.0, 1.195952177, 1.0, 1.472607971),
    (1, 10, 1.0, 1.40455409, 1.0, 1.520975334),
    (1, 11, 1.0, 1.186067025, 1.0, 1.733280051),
    (1, 12, 0.972532065, 0.970115357, 0.946134337, 1.175696583),
    (1, 13, 0.99952177, 0.997082328, 0.997190589, 0.995157044),
    (1, 14, 1.0, 1.008690943, 1.0, 0.993425388),
    (1, 15, 1.0, 1.094749685, 1.0, 0.968808467),
    (1, 16, 0.969501055, 0.932629867, 0.692868765, 1.47183158),
    (1, 17, 1.004166412, 1.002212182, 0.999069843, 0.990034831),
    (2, 3, 1.002525718, 1.032876701, 1.013871147, 0.90094953),
    (2, 4, 0.996898004, 1.047596298, 1.033620538, 0.908772477),
    (2, 5, 1.174760923, 1.222437324, 1.018171004, 0.911498231),
    (2, 6, 1.076551882, 1.081909003, 1.023339824, 0.929982936),
    (2, 7, 1.024311498, 1.068406078, 1.027000795, 0.979217302),
    (2, 8, 1.060793104, 1.116793198, 1.019180957, 0.961218039),
    (2, 9, 1.0, 0.851343711, 1.0, 1.038675574),
    (2, 10, 1.205469976, 1.164585914, 1.011806317, 1.046169823),
    (2, 11, 1.026169373, 1.104043935, 1.02969078, 1.074455386),
    (2, 12, 0.904142159, 1.15279255, 0.942320195, 1.782924792),
    (2, 15, 0.949055959, 1.542328793, 0.997372205, 0.775453996),
    (2, 16, 0.846647561, 0.864141549, 0.76837763, 3.207456948),
    (2, 17, 1.008392428, 1.029205465, 0.996512863, 1.050971635),
    (3, 4, 0.997607277, 1.00303472, 0.996199694, 1.01473019),
    (3, 5, 0.999157205, 1.006179146, 0.999130554, 1.034832749),
    (3, 6, 1.0, 1.006616886, 1.0, 1.033283811),
    (3, 7, 0.993851009, 1.026085655, 0.998688946, 1.066665676),
    (3, 8, 1.0, 1.045439935, 1.0, 1.021150247),
    (3, 9, 1.0, 1.169701102, 1.0, 1.092177796),
    (3, 10, 1.0, 1.057666085, 1.0, 1.134532014),
    (3, 11, 1.007469726, 1.071917985, 0.984068272, 1.168636194),
    (3, 12, 0.925367171, 1.10607204, 0.932969831, 1.902008495),
    (3, 14, 1.0, 1.201417898, 1.0, 1.069224728),
    (4, 5, 0.999795868, 1.003264179, 1.000310289, 1.007392782),
    (4, 6, 0.999243146, 1.001156119, 0.998012298, 1.005250774),
    (4, 7, 1.044919431, 1.019921513, 0.996484021, 1.008344412),
    (4, 8, 1.040459289, 0.999432118, 0.994364425, 1.0032695),
    (4, 9, 1.0, 1.057872566, 1.0, 1.025657518),
    (4, 10, 1.0, 1.079648053, 1.0, 1.050044169),
    (4, 11, 1.0, 1.102764612, 1.0, 1.063694129),
    (4, 12, 1.0, 1.07400611, 1.0, 2.308215191),
    (4, 14, 1.0, 1.108143673, 1.0, 1.197564208),
    (4, 15, 1.0, 1.011759763, 1.0, 0.600340961),
    (5, 6, 1.000880464, 1.00041444, 1.000077547, 1.001432824),
    (5, 7, 1.0, 1.01815965, 1.0, 1.00214364),
    (5, 8, 1.0, 1.002728434, 1.0, 1.000792201),
    (5, 9, 1.0, 1.034995284, 1.0, 1.00915706),
    (5, 10, 1.0, 1.019174227, 1.0, 1.021283378),
    (5, 11, 1.0, 1.046905515, 1.0, 1.033180106),
    (5, 12, 1.0, 1.232939523, 1.0, 2.509259945),
    (5, 14, 1.0, 1.084740904, 1.0, 1.173916162),
    (5, 15, 1.0, 1.223638763, 1.0, 0.615512682),
    (5, 17, 1.0, 1.214638734, 1.0, 1.245039498),
    (6, 7, 1.0, 1.002779804, 1.0, 1.002495889),
    (6, 8, 1.0, 1.002284353, 1.0, 1.001835788),
    (6, 9, 1.0, 1.010493989, 1.0, 1.006018054),
    (6, 10, 1.0, 1.021668316, 1.0, 1.00988576),
    (6, 11, 1.0, 1.032807063, 1.0, 1.013945424),
    (6, 12, 1.0, 1.147595688, 1.0, 1.895305393),
    (6, 14, 1.0, 1.087272232, 1.0, 1.161390082),
    (7, 8, 1.0, 1.000024335, 1.0, 1.000050537),
    (7, 9, 1.0, 1.002480637, 1.0, 1.000761237),
    (7, 10, 1.0, 1.008972412, 1.0, 1.002441051),
    (7, 11, 1.0, 1.069223964, 1.0, 1.016422347),
    (7, 12, 1.0, 1.188334783, 1.0, 2.013859174),
    (7, 14, 1.0, 1.119954454, 1.0, 1.206043295),
    (7, 15, 1.0, 0.95667731, 1.0, 0.447666011),
    (8, 9, 1.0, 1.002995876, 1.0, 1.001204174),
    (8, 10, 1.0, 1.009928206, 1.0, 1.003194615),
    (8, 11, 1.0, 1.017880545, 1.0, 1.005647480),
    (8, 12, 1.0, 1.184340443, 1.0, 1.996386669),
    (8, 14, 1.0, 1.116694577, 1.0, 1.199326059),
    (9, 10, 1.0, 1.001508227, 1.0, 0.999762786),
    (9, 11, 1.0, 1.006268954, 1.0, 1.001633952),
    (9, 12, 1.0, 1.243461678, 1.0, 3.021197546),
    (9, 14, 1.0, 1.155145836, 1.0, 1.233272781),
    (9, 15, 1.0, 1.170217596, 1.0, 0.569681333),
    (10, 11, 1.0, 1.006767176, 1.0, 0.998793111),
    (10, 12, 1.0, 1.159131722, 1.0, 3.169143057),
    (10, 14, 1.0, 1.190354273, 1.0, 1.256123503),
    (11, 12, 1.0, 1.305249405, 1.0, 2.191555216),
    (11, 14, 1.0, 1.219206702, 1.0, 1.276565536),
    (11, 15, 1.0, 0.599484191, 1.0, 0.662072469),
    (12, 14, 1.0, 1.121416201, 1.0, 1.377504607),
    (13, 15, 1.0, 1.143174289, 1.0, 0.964767932),
    (13, 17, 0.999746847, 0.993907223, 1.000023103, 0.990430423),
    (14, 17, 1.0, 1.159720623, 1.0, 0.954215746),
    (15, 17, 1.0, 1.038993495, 1.0, 1.070941866),
];
/// `(d, t, n, [η, ε, β, γ])` of `n·τ^t·δ^d·e^(−η·(δ−ε)² − β·(δ−γ))` (TM15, table A3.7).
const METHANE_NITROGEN: [Departure; 9] = [
    (1, 0.000, -0.98038985517335e-2, None),
    (4, 1.850, 0.42487270143005e-3, None),
    (1, 7.850, -0.34800214576142e-1, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 5.400, -0.13333813013896, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 0.000, -0.11993694974627e-1, Some([0.250, 0.500, 2.500, 0.500])),
    (2, 0.750, 0.69243379775168e-1, Some([0.000, 0.500, 3.000, 0.500])),
    (2, 2.800, -0.31022508148249, Some([0.000, 0.500, 3.000, 0.500])),
    (2, 4.450, 0.24495491753226, Some([0.000, 0.500, 3.000, 0.500])),
    (3, 4.250, 0.22369816716981, Some([0.000, 0.500, 3.000, 0.500])),
];
const METHANE_CARBON_DIOXIDE: [Departure; 6] = [
    (1, 2.600, -0.10859387354942, None),
    (2, 1.950, 0.80228576727389e-1, None),
    (3, 0.000, -0.93303985115717e-2, None),
    (1, 3.950, 0.40989274005848e-1, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 7.950, -0.24338019772494, Some([0.500, 0.500, 2.000, 0.500])),
    (3, 8.000, 0.23855347281124, Some([0.000, 0.500, 3.000, 0.500])),
];
const METHANE_ETHANE: [Departure; 12] = [
    (3, 0.650, -0.80926050298746e-3, None),
    (4, 1.550, -0.75381925080059e-3, None),
    (1, 3.100, -0.41618768891219e-1, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 5.900, -0.23452173681569, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 7.050, 0.14003840584586, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 3.350, 0.63281744807738e-1, Some([0.875, 0.500, 1.250, 0.500])),
    (2, 1.200, -0.34660425848809e-1, Some([0.750, 0.500, 1.500, 0.500])),
    (2, 5.800, -0.23918747334251, Some([0.500, 0.500, 2.000, 0.500])),
    (2, 2.700, 0.19855255066891e-2, Some([0.000, 0.500, 3.000, 0.500])),
    (3, 0.450, 0.61777746171555e1, Some([0.000, 0.500, 3.000, 0.500])),
    (3, 0.550, -0.69575358271105e1, Some([0.000, 0.500, 3.000, 0.500])),
    (3, 1.950, 0.10630185306388e1, Some([0.000, 0.500, 3.000, 0.500])),
];
const METHANE_PROPANE: [Departure; 9] = [
    (3, 1.850, 0.13746429958576e-1, None),
    (3, 3.950, -0.74425012129552e-2, None),
    (4, 0.000, -0.45516600213685e-2, None),
    (4, 1.850, -0.54546603350237e-2, None),
    (4, 3.850, 0.23682016824471e-2, None),
    (1, 5.250, 0.18007763721438, Some([0.250, 0.500, 0.750, 0.500])),
    (1, 3.850, -0.44773942932486, Some([0.250, 0.500, 1.000, 0.500])),
    (1, 0.200, 0.19327374888200e-1, Some([0.000, 0.500, 2.000, 0.500])),
    (2, 6.500, -0.30632197804624, Some([0.000, 0.500, 3.000, 0.500])),
];
const NITROGEN_CARBON_DIOXIDE: [Departure; 6] = [
    (2, 1.850, 0.28661625028399, None),
    (3, 1.400, -0.10919833861247, None),
    (1, 3.200, -0.11374032082270e1, Some([0.250, 0.500, 0.750, 0.500])),
    (1, 2.500, 0.76580544237358, Some([0.250, 0.500, 1.000, 0.500])),
    (1, 8.000, 0.42638000926819e-2, Some([0.000, 0.500, 2.000, 0.500])),
    (2, 3.750, 0.17673538204534, Some([0.000, 0.500, 3.000, 0.500])),
];
const NITROGEN_ETHANE: [Departure; 6] = [
    (2, 0.000, -0.47376518126608, None),
    (2, 0.050, 0.48961193461001, None),
    (3, 0.000, -0.57011062090535e-2, None),
    (1, 3.650, -0.19966820041320, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 4.900, -0.69411103101723, Some([1.000, 0.500, 1.000, 0.500])),
    (2, 4.450, 0.69226192739021, Some([0.875, 0.500, 1.250, 0.500])),
];
const METHANE_HYDROGEN: [Departure; 4] = [
    (1, 2.000, -0.25157134971934, None),
    (3, -1.000, -0.62203841111983e-2, None),
    (3, 1.750, 0.88850315184396e-1, None),
    (4, 1.400, -0.35592212573239e-1, None),
];
const GENERALISED: [Departure; 10] = [
    (1, 1.000, 0.25574776844118e1, None),
    (1, 1.550, -0.79846357136353e1, None),
    (1, 1.700, 0.47859131465806e1, None),
    (2, 0.250, -0.73265392369587, None),
    (2, 1.350, 0.13805471345312e1, None),
    (3, 0.000, 0.28349603476365, None),
    (3, 1.250, -0.49087385940425, None),
    (4, 0.000, -0.10291888921447, None),
    (4, 0.700, 0.11836314681968, None),
    (4, 5.400, 0.55527385721943e-4, None),
];
/// `(i, j, F_ij, departure function)` (TM15, table A3.6).
const DEPARTURES: [(usize, usize, f64, &[Departure]); 15] = [
    (0, 1, 0.100000000000e1, &METHANE_NITROGEN),
    (0, 2, 0.100000000000e1, &METHANE_CARBON_DIOXIDE),
    (0, 3, 0.100000000000e1, &METHANE_ETHANE),
    (0, 4, 0.100000000000e1, &METHANE_PROPANE),
    (0, 5, 0.100000000000e1, &GENERALISED),
    (0, 6, 0.771035405688, &GENERALISED),
    (0, 12, 0.100000000000e1, &METHANE_HYDROGEN),
    (1, 2, 0.100000000000e1, &NITROGEN_CARBON_DIOXIDE),
    (1, 3, 0.100000000000e1, &NITROGEN_ETHANE),
    (3, 4, 0.130424765150, &GENERALISED),
    (3, 5, 0.281570073085, &GENERALISED),
    (3, 6, 0.260632376098, &GENERALISED),
    (4, 5, 0.312572600489e-1, &GENERALISED),
    (4, 6, -0.551609771024e-1, &GENERALISED),
    (5, 6, -0.551240293009e-1, &GENERALISED),
];

#[cfg(test)]
mod tests {
    use super::*;

    /// The `aga8` crate's GERG-2008 (`oracle/gerg`): every component, every pair and
    /// distributed gases.
    #[test]
    fn agrees_with_an_independent_implementation() {
        let (mut rows, mut worst) = (0, 0.0_f64);
        for line in include_str!("../tests/data/gerg.csv").lines().skip(1) {
            let mut f = line.split(',');
            let mut x: Fractions = [0.0; 18];
            for part in f.next().unwrap().split(' ') {
                let (name, v) = part.split_once(':').unwrap();
                *x.get_mut(Component::from_name(name).unwrap() as usize).unwrap() +=
                    v.parse::<f64>().unwrap();
            }
            let [t, rho, z] = [(); 3].map(|()| f.next().unwrap().parse::<f64>().unwrap());
            let gas = Isotherm::new(&x, t);
            let ours = 1.0 + gas.residual(rho * 1e3 / gas.density).0;
            // Near Z = 0 only the difference has a meaning.
            let off = (ours - z).abs() / z.abs().max(1.0);
            assert!(off < 1e-9, "{line}: {ours}");
            worst = worst.max(off);
            rows += 1;
        }
        println!("{rows} states, largest deviation {worst:.1e}");
        assert_eq!(rows, 18 * 3 + 153 + 6 * 12);
    }

    /// The density found is the root of the equation, from vacuum to 350 bar.
    #[test]
    fn density_solves_the_equation() {
        for parts in [
            &[(Component::Methane, 1.0)][..],
            &[(Component::Hydrogen, 1.0)],
            &[(Component::Methane, 0.7), (Component::Ethane, 0.1), (Component::Hydrogen, 0.2)],
            &[(Component::CarbonDioxide, 0.1), (Component::Methane, 0.9)],
        ] {
            let mut x: Fractions = [0.0; 18];
            for &(c, v) in parts {
                *x.get_mut(c as usize).unwrap() = v;
            }
            for t in [253.15, 283.15, 323.15] {
                let gas = Isotherm::new(&x, t);
                for i in 0..=100 {
                    let p = 10.0 * pow(35e5, f64::from(i) / 100.0);
                    let rho = gas.density(p);
                    let back = rho * R * t * (1.0 + gas.residual(rho / gas.density).0);
                    assert!((back / p - 1.0).abs() < 2e-9, "{parts:?} {t} K {p} Pa: {back}");
                }
            }
        }
    }

    #[test]
    fn the_derivative_is_that_of_the_function() {
        let mut x: Fractions = [0.0; 18];
        for (c, v) in [(Component::Methane, 0.7), (Component::Ethane, 0.1), (Component::Hydrogen, 0.2)] {
            *x.get_mut(c as usize).unwrap() = v;
        }
        let gas = Isotherm::new(&x, 283.15);
        for delta in [0.01, 0.3, 1.0, 1.7] {
            let h = 1e-6;
            let slope = (gas.residual(delta * exp(h)).0 - gas.residual(delta * exp(-h)).0) / (2.0 * h);
            let (_, d) = gas.residual(delta);
            assert!((slope - d).abs() < 1e-7 * d.abs().max(1.0), "{delta}: {slope} against {d}");
        }
    }
}
