# Validation of version 0.1.0

## Local results

The release candidate was tested on Linux with CPython 3.13.5. The numerical package has no third-party runtime dependencies.

| Check | Observed result |
|---|---|
| Unit test suite | 55/55 passed |
| Same suite under `python -O` | 55/55 passed |
| Wheel built without package-index access | Passed |
| Wheel installed into a clean virtual environment, without package-index access | Passed |
| Unit tests with installed wheel | 55/55 passed |
| Independent acoustic-chain matrix-series enclosure | Contained |
| Manufactured variable-mass solution | Exact objective 1/2 contained |
| Supplied example certificate replay | Entire record matched |
| Corrupted result and changed-input/hash rejection | Passed |

The suite includes 100 exact integer square-root witness tests, 60 generated polynomial range checks (each with 21 exact sample points), and 12 manufactured solutions with varying off-diagonal mass and skew matrices. These are test instances within the 55 test methods, not additional separately counted test methods. Tests also exercise signed residual identities in exact solvable cases, continuity of the mass at joins, invalid mass and skew matrices, initial/terminal trial constraints, exact input conversion, duplicate JSON keys and malformed/corrupted result records. The rejection checks use explicit exceptions in the runtime code and survive optimized Python execution.

## Reproduce

Install locally and execute:

```bash
python -m unittest discover -s tests -v
python -O -m unittest discover -s tests -v
python examples/wave_chain.py
python examples/variable_mass.py
python -m cwat verify examples/wave_chain.json examples/wave_certificate.json
```

The acoustic-chain comparator evaluates a separate finite matrix-power series and bounds its entire omitted tail with an exact geometric majorant. It does not reuse the residual or adjoint bound. The variable-mass comparator evaluates a manufactured exact rational-polynomial solution. The tests are evidence supporting the implementation of the mathematical estimates in `methods.md`, not formal proof verification of arbitrary programs or model assembly.

## Limits of validation

The included GitHub Actions workflow is configured for Python 3.10, 3.12 and 3.13 on Linux and Python 3.13 on Windows and macOS. No hosted workflow has been executed as part of the local preparation. The currently observed results are from the one local environment identified above. Sparse, interval-valued coefficient, continuum PDE and large-scale performance certification are outside the first release. The toolkit has not undergone independent external scientific peer review.
