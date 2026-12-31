"""Strict JSON input and recomputed certificate records."""
import json
import hashlib
from pathlib import Path
from .certificate import Panel, certify
from .interval import rational


def _unique(pairs):
    out={}
    for k,v in pairs:
        if k in out:
            raise ValueError(f"duplicate JSON key: {k}")
        out[k]=v
    return out


def _invalid(s):
    raise ValueError(f"use exact rational strings instead of JSON floats/constants: {s}")


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'), object_pairs_hook=_unique,
                      parse_float=_invalid, parse_constant=_invalid)


def _keys(obj, keys):
    if not isinstance(obj,dict) or set(obj)!=set(keys):
        raise ValueError(f"expected exactly these keys: {', '.join(keys)}")


def canonical(obj):
    return json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)


def problem_dict(panels, initial, primal, adjoint, *, subdivisions=4, bits=48):
    def vec(v):return [str(rational(x)) for x in v]
    def mat(m):return [vec(row) for row in m]
    return dict(schema='cwat-problem-1', initial=vec(initial), primal=mat(primal),
                adjoint=mat(adjoint), subdivisions=subdivisions,bits=bits,
                panels=[dict(duration=str(p.duration),mass_left=mat(p.mass_left),
                             mass_right=mat(p.mass_right),skew_left=mat(p.skew_left),
                             skew_right=mat(p.skew_right),forcing=[vec(q.coefficients) for q in p.forcing],
                             goal=[vec(q.coefficients) for q in p.goal]) for p in panels])


def compute(obj):
    _keys(obj,('schema','initial','primal','adjoint','subdivisions','bits','panels'))
    if obj['schema']!='cwat-problem-1':
        raise ValueError('unknown problem schema')
    panels=[]
    for row in obj['panels']:
        _keys(row,('duration','mass_left','mass_right','skew_left','skew_right','forcing','goal'))
        panels.append(Panel(**row))
    c=certify(panels,obj['initial'],obj['primal'],obj['adjoint'],subdivisions=obj['subdivisions'],bits=obj['bits'])
    return dict(schema='cwat-certificate-1', input_sha256=hashlib.sha256(canonical(obj).encode('ascii')).hexdigest(),
                trial=str(c.trial),signed_correction=str(c.correction),remainder_upper=str(c.remainder),
                goal_interval=[str(c.goal_interval.lo),str(c.goal_interval.hi)],
                goal_interval_decimal=list(c.goal_interval.decimal()),
                forward_interval=[str(c.forward_interval.lo),str(c.forward_interval.hi)],
                final_error_energy=str(c.final_error_energy),
                panel_bounds=[{k:str(v) for k,v in vars(p).items()} for p in c.panels])


def verify(problem, certificate):
    """Recompute and compare the entire certificate. Hash agreement alone is insufficient."""
    if canonical(compute(problem)) != canonical(certificate):
        raise ValueError('certificate differs from recomputed result')
    return True
