//! Darcy friction factor for every Reynolds number, continuous with continuous slope.
//!
//! - Laminar (Re ≤ 2000): f = 64/Re (Hagen–Poiseuille).
//! - Turbulent (Re ≥ 2320, the critical Reynolds number of pipe flow: Schiller, L. (1922),
//!   "Untersuchungen über laminare und turbulente Strömung", Forschungsarbeiten auf dem
//!   Gebiete des Ingenieurwesens 248, VDI-Verlag): the Colebrook–White equation
//!   1/√f = −2·log₁₀(ε/(3.71·D) + 2.51/(Re·√f)) in Colebrook's original constants
//!   (Colebrook, C.F. (1939), "Turbulent flow in pipes, with particular reference to the
//!   transition region between the smooth and rough pipe laws", J. Inst. Civ. Eng.
//!   11(4):133–156, doi:10.1680/ijoti.1939.13150), solved to machine precision by Clamond's
//!   method: two steps of a third-order iteration on the equation rewritten with the Lambert
//!   function's argument (Clamond, D. (2009), "Efficient resolution of the Colebrook
//!   equation", Ind. Eng. Chem. Res. 48(7):3665–3671, doi:10.1021/ie801626g, §3). Its
//!   derivative in Re follows from the implicit function theorem on the same equation.
//! - In between: a cubic Hermite blend of φ = f·Re matching value and slope at both ends,
//!   so the pipe law stays continuously differentiable and increasing. Colebrook applies
//!   from the critical Reynolds number on; the blend only spans the band below it.
//!
//! The solver works with φ(Re) = f·Re rather than f: the pressure drop of a pipe is then
//! Δp = φ(Re)·μ·L·ṁ/(2·ρ·D²·A), linear in ṁ for laminar flow, so its derivative stays positive
//! at zero flow and the Newton matrix never becomes singular there (Elhay, S. & Simpson, A.R.
//! (2011), "Dealing with zero flows in solving the nonlinear equations for water distribution
//! systems", J. Hydraul. Eng. 137(10):1216–1224, doi:10.1061/(ASCE)HY.1943-7900.0000411).
//! Zero roughness is the hydraulically smooth limit.

/// Upper end of laminar flow.
pub(crate) const RE_LAMINAR: f64 = 2000.0;
/// Where Colebrook–White takes over (Schiller 1922).
pub(crate) const RE_TURBULENT: f64 = 2320.0;

/// Colebrook–White friction factor λ and `Re·dλ/dRe`, for Re > 0 and relative
/// roughness `rel` = ε/D ≥ 0 (Clamond 2009).
#[inline(always)]
#[allow(clippy::inline_always)] // The loop in [`phis`] is only vectorised inline.
pub(crate) fn colebrook(re: f64, rel: f64) -> (f64, f64) {
    // Clamond (2009), eq. (9)–(12), with 2·2.51·3.71 = 18.6242 in place of his 18.574:
    // X1 = K·R·ln(10)/18.6242, X2 = ln(R·ln(10)/5.02).
    let x1 = rel * re * 0.123_634_040_280_605_14;
    let x2 = crate::math::log(re) - 0.779_397_488_455_682;
    let mut f = x2 - 0.2;
    for _ in 0..2 {
        let e = (crate::math::log(x1 + f) + f - x2) / (1.0 + x1 + f);
        f -= (1.0 + x1 + f + 0.5 * e) * e * (x1 + f) / (1.0 + x1 + f + e * (1.0 + e / 3.0));
    }
    // s = 1/√λ = 2·F/ln(10).
    let s = f * (2.0 / core::f64::consts::LN_10);
    let root = 1.0 / s;
    let lambda = root * root;
    // From s = −2·log₁₀(a + b·s/Re) with a = ε/3.71D, b = 2.51:
    // Re·dλ/dRe = −4·b·λ/(ln(10)·(a·Re + b·s) + 2·b).
    let (a, b) = (rel / 3.71, 2.51);
    let rises = -4.0 * b * lambda / (core::f64::consts::LN_10 * (a * re + b * s) + 2.0 * b);
    (lambda, rises)
}

/// φ = f·Re and dφ/dRe for Re ≥ 0. Without a branch, for [`phis`].
#[inline(always)]
#[allow(clippy::inline_always)] // As above.
pub(crate) fn phi(re: f64, rel: f64) -> (f64, f64) {
    // Below the turbulent range, its values at the lower end.
    let x = re.max(RE_TURBULENT);
    let (f, rises) = colebrook(x, rel);
    let (p1, m1) = (f * x, f + rises);
    let h = RE_TURBULENT - RE_LAMINAR;
    // 0 in laminar flow, where the blend is 64 with a slope of 0, and 1 in turbulent flow, where it
    // is the value itself.
    let s = ((re - RE_LAMINAR) / h).clamp(0.0, 1.0);
    let (s2, s3) = (s * s, s * s * s);
    let value = (2.0 * s3 - 3.0 * s2 + 1.0) * 64.0 + (-2.0 * s3 + 3.0 * s2) * p1 + (s3 - s2) * h * m1;
    let slope =
        ((6.0 * s2 - 6.0 * s) * 64.0 + (-6.0 * s2 + 6.0 * s) * p1 + (3.0 * s2 - 2.0 * s) * h * m1) / h;
    (value, slope)
}

/// [`phi`] at each of `re`, several at a time: φ replaces `re`, its derivative goes to `slopes`.
pub(crate) fn phis(re: &mut [f64], rel: &[f64], slopes: &mut [f64]) {
    for ((re, rel), slope) in re.iter_mut().zip(rel).zip(slopes) {
        (*re, *slope) = phi(*re, *rel);
    }
}

/// The Darcy friction factor at Re (for results; `phi` is what the solver uses); `None` at
/// zero flow, where it does not exist.
pub(crate) fn factor(re: f64, rel: f64) -> Option<f64> {
    (re > 0.0).then(|| phi(re, rel).0 / re)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Colebrook by bisection on 1/√f: an independent reference.
    fn colebrook_bisect(re: f64, rel: f64) -> f64 {
        let g = |s: f64| s + 2.0 * crate::math::ln(rel / 3.71 + 2.51 * s / re) / core::f64::consts::LN_10;
        let (mut lo, mut hi) = (0.5, 50.0);
        for _ in 0..200 {
            let mid = f64::midpoint(lo, hi);
            if g(mid) > 0.0 { hi = mid } else { lo = mid }
        }
        let s = f64::midpoint(lo, hi);
        1.0 / (s * s)
    }

    #[test]
    fn clamond_matches_bisection_to_machine_precision() {
        for &re in &[4e3, 1e4, 1e5, 1e6, 1e8] {
            for &rel in &[0.0, 1e-6, 1e-4, 1e-3, 1e-2, 5e-2] {
                let (f, _) = colebrook(re, rel);
                let r = colebrook_bisect(re, rel);
                assert!(((f - r) / r).abs() < 1e-13, "Re {re} ε/D {rel}: {f} vs {r}");
            }
        }
    }

    #[test]
    fn derivative_matches_finite_difference() {
        for &re in &[5e3, 1e5, 1e7] {
            let (_, d) = colebrook(re, 1e-4);
            let h = re * 1e-6;
            let fd = (colebrook(re + h, 1e-4).0 - colebrook(re - h, 1e-4).0) / (2.0 * h);
            assert!((d / (re * fd) - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn phi_is_continuous_and_increasing_across_regimes() {
        let mut last = 0.0;
        let mut re = 1.0;
        while re < 1e6 {
            let (p, dp) = phi(re, 1e-3);
            // The pressure drop ∝ φ(Re)·Re is increasing: φ + Re·φ' > 0.
            assert!(p + re * dp > 0.0);
            assert!(p >= last - 1e-9);
            last = p;
            re *= 1.01;
        }
        for &edge in &[RE_LAMINAR, RE_TURBULENT] {
            let (a, da) = phi(edge * (1.0 - 1e-9), 1e-3);
            let (b, db) = phi(edge * (1.0 + 1e-9), 1e-3);
            assert!((a - b).abs() < 1e-4 && (da - db).abs() < 1e-4);
        }
    }
}
