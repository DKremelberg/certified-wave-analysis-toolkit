# Certified Wave Analysis Toolkit (CWAT)

**Exact rational certificates for finite conservative wave systems.**

CWAT is a research software toolkit for determining whether an approximate time trajectory supports a reliable quantitative prediction for a specified finite linear wave model. It combines exact rational arithmetic, positive mass-matrix checks, polynomial range enclosures, signed adjoint residual corrections, and time-ordered energy estimates. Trial trajectories are approximations; independently recomputed residual bounds establish the enclosure.

Version 0.1.0 is an initial release candidate for small dense demonstration problems. Python 3.10 or later is required. The numerical core uses only the Python standard library.

## What the toolkit certifies

For a finite system

```text
(M(t) z(t))' = J(t) z(t) + F(t),   z(0) = z_initial,
Q = integral a(t)^T z(t) dt,
```

CWAT encloses the exact value of the integral `Q`. The mass matrix must be symmetric positive definite and continuous, piecewise affine in time; the coupling must be exactly skew-symmetric and piecewise affine. Forcing and goal coefficients are piecewise polynomials. All model data and trial histories are supplied as exact rational values. Constant matrices are a special case.

The software provides:

- Rational intervals, outward decimal displays, integer square-root bounds and conservative exponential bounds.
- Exact polynomial operations and Bernstein range enclosures.
- Exact LDLᵀ positivity checks and verified rational matrix inverses.
- Continuous piecewise-affine primal and adjoint trial histories, with optional midpoint trial generation.
- Goal-oriented enclosures and separate forward-only enclosures, with an energy estimate on the final state error.
- Strict JSON input, complete certificate recomputation and corrupted-record rejection tests.

## Quick start

From the extracted source directory, create an environment and install the local package:

```bash
python -m venv .venv
```

Activate it (`source .venv/bin/activate` on POSIX shells, or `.venv\Scripts\Activate.ps1` in PowerShell), then:

```bash
python -m pip install .
python examples/wave_chain.py
python examples/variable_mass.py
python -m unittest discover -s tests -v
```

Installation uses a setuptools build backend. The tests and examples require no external datasets, special solvers or network services. To run without installing, add `src` to your Python import path, for example `PYTHONPATH=src python examples/wave_chain.py` on POSIX.

### Example: finite acoustic chain

The five-coordinate acoustic chain is defined independently in `examples/wave_chain.py`. It starts with unit velocity at one node and observes the integral of velocity at another node over one time unit. A completely separate rational matrix-exponential series bounds the exact objective.

| Method | Outward interval (12 decimal places) |
|---|---|
| Forward-only energy estimate | [0.003438765069, 0.011724540544] |
| Goal-oriented certificate | [0.007550251572, 0.007598798076] |
| Independent matrix-series reference | [0.007574524126, 0.007574524127] |

The goal-oriented interval is about 171 times narrower than the forward-only interval on this particular example. This is not a general performance guarantee. The independent reference lies inside both certified intervals.

### Example: variable mass

`examples/variable_mass.py` manufactures a quadratic exact solution with a genuinely changing positive mass matrix. The known integral is 1/2. The reproduced goal-oriented interval is [0.499930911597, 0.500069076217]. This example exercises the mass derivative in the conservative residual and energy estimate.

### Save and verify a certificate

```bash
cwat certify examples/wave_chain.json --output wave_certificate.json
cwat verify examples/wave_chain.json wave_certificate.json
```

The second command recomputes the entire result and rejects a changed record. A hash is an input-identity check, not mathematical evidence on its own. The expected certificate for this example is supplied in `examples/wave_certificate.json`.

## Documentation

- [Mathematical method and proof obligations](docs/methods.md)
- [Python API and exact JSON input](docs/usage.md)
- [Validation, test evidence and limitations](docs/validation.md)
- [Contributing and reporting problems](CONTRIBUTING.md)
- [Development attribution](AUTHORS.md)
- [Citation metadata](CITATION.cff)

## Scope

CWAT certifies the specified finite-dimensional continuous-time equation. It does not certify a mesh approximation to an underlying PDE, continuum propagation, general relativity or physical realizability. Approximate or uncertain coefficients must not be silently treated as exact physical data. The current API accepts rational polynomial coefficients and affine matrices, not arbitrary interval-valued or black-box functions. A separate proof of model assembly, interpolation error, spatial discretization error or input uncertainty is needed when those are material.

The dense exact implementation is intended as a transparent reference verifier, rather than a replacement for production sparse solvers. Exact arithmetic may be expensive for large matrices, high-degree polynomials or badly conditioned systems. A correct but very wide enclosure is possible. The examples are newly constructed generic mathematical models; no unpublished manuscript, research-specific dataset or private repository access is required.

## Citation and licensing

Project lead and proposed maintainer: David Kremelberg. Cite the particular version used, using the `CITATION.cff` metadata. A public release DOI can be added once an archive has actually been registered. The intended release license is MIT (see `LICENSE`). This initial candidate has not undergone external peer review.
