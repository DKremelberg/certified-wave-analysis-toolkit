# Usage and API

## Exact input conventions

Use integers, `fractions.Fraction`, or decimal/rational strings such as `"0.125"` and `"-2/3"`. Floats and booleans are rejected. All matrices must have the same nonzero dimension. The panels are ordered in time; their durations are positive. Physical time is the cumulative sum of the panel durations. Within each panel, polynomial coefficients refer to x = (t − t_left)/duration. Polynomial lists are in increasing powers of x, with a nonempty list for each vector component.

## Minimal Python example

```python
from cwat import Panel, certify
from cwat.proposal import midpoint_trials

# z' = 1; z(0)=0; observe integral of z from 0 to 1.
p = Panel(
    duration="1", mass_left=((1,),), mass_right=((1,),),
    skew_left=((0,),), skew_right=((0,),),
    forcing=((1,),), goal=((1,),),
)
panels = [p]
initial = (0,)
primal, adjoint = midpoint_trials(panels, initial)
result = certify(panels, initial, primal, adjoint)
print(result.goal_interval.decimal())
# ('0.500000000000', '0.500000000000')
```

`certify` accepts `subdivisions` (1–4096 per panel, default 4) and `bits` (dyadic precision 1–256, default 48). These affect the error bound; the input model and signed integrals remain exact. For growth exponents above the supported range, split panels/subpanels further. The midpoint routine produces trial histories, not certificates; externally generated histories can be supplied if they satisfy the shape and endpoint checks.

`Certificate.trial`, `.correction`, `.remainder`, `.final_error_energy` are exact fractions. `.goal_interval` is the intersection of the signed-adjoint and forward-only intervals; `.forward_interval` is the direct bound. `.panels` contains mass floors, growth rates, maximum subpanel dual-norm estimates, final panel error-energy bounds and accumulated panel remainder. The remainder is an upper bound on the absolute signed-adjoint remainder, before intersecting with the forward-only interval.

## JSON problem format

The CLI uses a deliberately explicit schema (no expression evaluation or arbitrary code execution):

```json
{
  "schema": "cwat-problem-1",
  "initial": ["0"],
  "primal": [["0"], ["1"]],
  "adjoint": [["1"], ["0"]],
  "subdivisions": 4,
  "bits": 48,
  "panels": [
    {
      "duration": "1",
      "mass_left": [["1"]],
      "mass_right": [["1"]],
      "skew_left": [["0"]],
      "skew_right": [["0"]],
      "forcing": [["1"]],
      "goal": [["1"]]
    }
  ]
}
```

The parser rejects duplicate keys, unexpected keys, floating-point JSON numbers and nonfinite constants. A certificate stores exact rational strings and outward decimal strings, an input identity digest, and per-panel bounds. To construct a JSON problem from Python objects, use `cwat.io.problem_dict`. To compute and compare records programmatically, use `cwat.io.compute` and `cwat.io.verify`.

```bash
python -m cwat certify problem.json --output certificate.json
python -m cwat verify problem.json certificate.json
```

Both commands exit nonzero on a verification error. They require no access to the network. The runtime checks use explicit exceptions and remain enabled under `python -O`. JSON processing and dense rational arithmetic can consume large amounts of CPU and memory; do not expose the CLI directly to untrusted remote inputs without sandboxing and resource limits.
