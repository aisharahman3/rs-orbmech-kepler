# orbmech-kepler

Restricted two-body (Keplerian) orbital-mechanics helpers, SI units, no
dependencies.

This is the small pile of formulas you reach for constantly: circular and
escape velocity, the vis-viva equation, Kepler's third law both directions,
apsides, and a Newton-Raphson solver for Kepler's equation
`M = E - e·sin(E)`.

Everything uses the standard gravitational parameter `μ = G·M`. A few common
values live in the `mu` module (`mu::EARTH`, `mu::SUN`, ...).

## Example

```rust
use orbmech_kepler::{circular_velocity, orbital_period, mu};

// Circular speed at 400 km altitude
let r = 6.778e6; // metres
let v = circular_velocity(mu::EARTH, r); // ~7.67 km/s

// Period of a 20 000 km semi-major-axis orbit
let t = orbital_period(mu::EARTH, 2.0e7);
```

## Kepler's equation

```rust
use orbmech_kepler::{solve_kepler, true_anomaly};

let e = 0.6;
let m = 1.0;                       // mean anomaly, radians
let ecc = solve_kepler(m, e, 1e-12, 50);
let nu = true_anomaly(ecc, e);     // true anomaly, radians
```

## Caveats

Point-mass primary, massless satellite, no perturbations (no J2, drag, or
third-body). Good for teaching and estimates, not for operations.

Constants: `μ` values are standard published figures; `G` is the CODATA value.

## References

- Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed.
- Curtis, *Orbital Mechanics for Engineering Students*, 3rd ed.

## License

Apache-2.0. See `LICENSE`.
