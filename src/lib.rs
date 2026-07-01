//! # orbmech-kepler
//!
//! Restricted two-body (Keplerian) orbital mechanics. Everything here assumes
//! a point-mass primary and a massless satellite, SI units throughout
//! (metres, seconds, kg), and uses the *standard gravitational parameter*
//! `mu = G * M` rather than carrying `G` and `M` separately.
//!
//! References used while writing this:
//!   - Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed.
//!   - Curtis, *Orbital Mechanics for Engineering Students*, 3rd ed.
//!
//! Nothing here is fit for actual flight ops — it's for back-of-the-envelope
//! work and teaching.

use std::f64::consts::PI;

/// Newtonian gravitational constant, m^3 kg^-1 s^-2 (CODATA).
pub const G: f64 = 6.674_30e-11;

/// Some handy standard gravitational parameters (mu = G*M) in m^3/s^2.
pub mod mu {
    /// Earth (WGS-84 / EGM value).
    pub const EARTH: f64 = 3.986_004_418e14;
    /// Sun (heliocentric).
    pub const SUN: f64 = 1.327_124_400_18e20;
    /// Moon.
    pub const MOON: f64 = 4.902_800e12;
    /// Mars.
    pub const MARS: f64 = 4.282_837e13;
}

/// Speed of a circular orbit of radius `r` about a primary with parameter `mu`.
///
/// `v = sqrt(mu / r)`
pub fn circular_velocity(mu: f64, r: f64) -> f64 {
    (mu / r).sqrt()
}

/// Escape velocity at radius `r`.
///
/// `v_esc = sqrt(2 * mu / r)`, i.e. `sqrt(2)` times the circular velocity.
pub fn escape_velocity(mu: f64, r: f64) -> f64 {
    (2.0 * mu / r).sqrt()
}

/// Orbital speed at radius `r` on an orbit of semi-major axis `a`, via the
/// vis-viva equation:
///
/// `v^2 = mu * (2/r - 1/a)`
///
/// For a parabolic escape trajectory pass `a = f64::INFINITY`, which reduces to
/// the escape-velocity expression.
pub fn vis_viva(mu: f64, r: f64, a: f64) -> f64 {
    (mu * (2.0 / r - 1.0 / a)).sqrt()
}

/// Orbital period of an elliptical orbit with semi-major axis `a` (Kepler's
/// third law):
///
/// `T = 2*pi * sqrt(a^3 / mu)`
pub fn orbital_period(mu: f64, a: f64) -> f64 {
    2.0 * PI * (a.powi(3) / mu).sqrt()
}

/// Semi-major axis implied by an orbital period (the inverse of
/// [`orbital_period`]). Useful for e.g. sizing a geostationary orbit.
pub fn semi_major_axis_from_period(mu: f64, period: f64) -> f64 {
    (mu * period * period / (4.0 * PI * PI)).cbrt()
}

/// Apoapsis and periapsis radii from semi-major axis `a` and eccentricity `e`.
/// Returns `(r_apo, r_peri)`.
pub fn apsides(a: f64, e: f64) -> (f64, f64) {
    (a * (1.0 + e), a * (1.0 - e))
}

/// Solve Kepler's equation `M = E - e*sin(E)` for the eccentric anomaly `E`,
/// given mean anomaly `M` (radians) and eccentricity `e` in `[0, 1)`.
///
/// Uses Newton-Raphson with a decent initial guess. Converges in a handful of
/// iterations for all but the most extreme eccentricities. Returns `E` in
/// radians.
pub fn solve_kepler(mean_anomaly: f64, e: f64, tol: f64, max_iter: u32) -> f64 {
    // Normalise M into [-pi, pi] for numerical comfort.
    let m = {
        let two_pi = 2.0 * PI;
        let mut m = mean_anomaly % two_pi;
        if m > PI {
            m -= two_pi;
        } else if m < -PI {
            m += two_pi;
        }
        m
    };

    // Initial guess: for moderate e, M is close enough; nudge by e*sin(M).
    let mut ecc = if e < 0.8 { m } else { PI.copysign(m) };

    for _ in 0..max_iter {
        let f = ecc - e * ecc.sin() - m;
        let f_prime = 1.0 - e * ecc.cos();
        let delta = f / f_prime;
        ecc -= delta;
        if delta.abs() < tol {
            break;
        }
    }
    ecc
}

/// Convert eccentric anomaly `E` to true anomaly `nu` for eccentricity `e`.
///
/// `nu = 2 * atan2( sqrt(1+e) * sin(E/2), sqrt(1-e) * cos(E/2) )`
pub fn true_anomaly(eccentric_anomaly: f64, e: f64) -> f64 {
    let half = eccentric_anomaly / 2.0;
    2.0 * ((1.0 + e).sqrt() * half.sin()).atan2((1.0 - e).sqrt() * half.cos())
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-6;

    fn approx(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    #[test]
    fn leo_circular_speed() {
        // 400 km altitude circular orbit, r = 6378+400 km ~ 6.778e6 m.
        let r = 6.778e6;
        let v = circular_velocity(mu::EARTH, r);
        // Should be right around 7.67 km/s.
        assert!(approx(v, 7669.0, 1e-3), "v = {v}");
    }

    #[test]
    fn escape_is_sqrt2_times_circular() {
        let r = 7.0e6;
        let vc = circular_velocity(mu::EARTH, r);
        let ve = escape_velocity(mu::EARTH, r);
        assert!(approx(ve / vc, std::f64::consts::SQRT_2, EPS));
    }

    #[test]
    fn vis_viva_matches_circular_when_a_equals_r() {
        let r = 8.0e6;
        let v1 = vis_viva(mu::EARTH, r, r);
        let v2 = circular_velocity(mu::EARTH, r);
        assert!(approx(v1, v2, EPS));
    }

    #[test]
    fn vis_viva_infinite_a_is_escape() {
        let r = 8.0e6;
        let v = vis_viva(mu::EARTH, r, f64::INFINITY);
        assert!(approx(v, escape_velocity(mu::EARTH, r), EPS));
    }

    #[test]
    fn geostationary_radius() {
        // Sidereal day ~ 86164 s -> a ~ 42164 km.
        let a = semi_major_axis_from_period(mu::EARTH, 86164.0);
        assert!(approx(a, 42_164_000.0, 1e-4), "a = {a}");
    }

    #[test]
    fn period_round_trips() {
        let a = 2.0e7;
        let t = orbital_period(mu::EARTH, a);
        let a2 = semi_major_axis_from_period(mu::EARTH, t);
        assert!(approx(a2, a, EPS));
    }

    #[test]
    fn apsides_split_correctly() {
        let (apo, peri) = apsides(1.0e7, 0.1);
        assert!(approx(apo, 1.1e7, EPS));
        assert!(approx(peri, 0.9e7, EPS));
    }

    #[test]
    fn kepler_solution_satisfies_equation() {
        let e = 0.6;
        let m = 1.0; // radians
        let ecc = solve_kepler(m, e, 1e-12, 50);
        // Plug back in: E - e sin E should recover M.
        assert!((ecc - e * ecc.sin() - m).abs() < 1e-10);
    }

    #[test]
    fn kepler_circular_case() {
        // e = 0 -> E == M exactly.
        let ecc = solve_kepler(0.7, 0.0, 1e-12, 50);
        assert!((ecc - 0.7).abs() < 1e-12);
    }

    #[test]
    fn true_anomaly_at_periapsis_is_zero() {
        // At E = 0 (periapsis) true anomaly is 0 for any e.
        assert!(true_anomaly(0.0, 0.4).abs() < EPS);
    }
}
