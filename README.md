# Two-body orbit propagation

MATLAB examples for propagating a spacecraft state under central gravity, deriving classical orbital elements and visualizing an elliptic orbit in Earth-centered inertial coordinates.

## Run

Clone the repository, open its root in MATLAB and run `Main`. The demonstration initializes Earth's gravitational parameter to 398600 km³/s², position to [1600, 5310, 3800] km, velocity to [-7.35, 0.46, 2.47] km/s, and propagates the state for 3200 s. The plot uses kilometres throughout. The corrected demonstration does not require the Symbolic Math Toolbox.

## Numerical structure

| Source | Responsibility |
|---|---|
| [rv_from_r0v0.m](rv_from_r0v0.m) | Universal-variable propagation of Cartesian position and velocity |
| [kepler_U.m](kepler_U.m) | Newton iteration for the universal Kepler equation |
| [stumpC.m](stumpC.m), [stumpS.m](stumpS.m) | Stumpff functions |
| [f_and_g.m](f_and_g.m), [fDot_and_gDot.m](fDot_and_gDot.m) | Lagrange coefficients and their time derivatives |
| [coe_from_rv.m](coe_from_rv.m) | Classical orbital elements; angles in degrees |
| [Main.m](Main.m) | Elliptic orbit reconstruction and visualization |

The specific angular momentum is h = |r × v|, and the elliptic semi-major axis is a = h² / (μ(1 − e²)). The eccentric anomaly is obtained with atan2 of sqrt(1 − e²) sin(ν) and e + cos(ν), preserving the quadrant of the true anomaly ν. Perifocal positions are rotated into ECI using the node, inclination and argument-of-perigee angles.

## Verification

Run `addpath('tests'); test_propagation` from the repository root. The automated numerical check uses GNU Octave; MATLAB-specific plotting is verified separately. The test compares a circular orbit against an analytical quarter-period state, checks time reversibility and conservation of specific orbital energy and angular momentum for the demonstration orbit.

The implementation uses a two-body point-mass gravitational model. It does not model perturbations, atmospheric drag, manoeuvres, orbit determination from tracking observations, or uncertainty. Classical element conversion is singular for circular or equatorial orbits; the demonstration uses a non-singular bound orbit. The universal-variable solver's convergence handling remains historical code. Do not treat this example as flight-validated software.

The source retains the original author and reference attributions, including Howard D. Curtis's orbital mechanics conventions and the attribution in coe_from_rv.m. See [LICENSE](LICENSE).

## Author and maintainer

**Arman Asgharpoor Golroudbari**

[ORCID](https://orcid.org/0000-0001-6271-4533) · [Google Scholar](https://scholar.google.com/citations?user=IlAgF9UAAAAJ) · [Academic website](https://armanasq.github.io/) · [GitHub](https://github.com/Armanasq) · [Academic email](mailto:A.Asgharpoor@ut.ac.ir)

## Citation

Cite this repository for the MATLAB implementation and visualization. Retain the source attributions in the original functions and cite the underlying orbital-mechanics references when using their algorithms. Machine-readable citation metadata: [CITATION.cff](CITATION.cff).

```bibtex
@software{asgharpoor2026orbitdetermination,
  author = {Asgharpoor Golroudbari, Arman},
  title = {{OrbitDetermination: Two-Body Orbit Propagation in MATLAB}},
  year = {2026},
  url = {https://github.com/Armanasq/OrbitDetermination},
  note = {Computer software; specify the revision used}
}
```
