"""Proto-Elamite numeral systems (values relative to N01) after Born, Monroe, Kelley & Sarkar 2025
(arXiv 2502.00090v2, Figure 1; derived from Friberg 1978, Damerow & Englund 1989, Dahl 2019), in the
chain/radix form also used by nlarch/proto-elamite.  A digit count above the radix to the next digit
is invalid (Algorithm 1)."""
from fractions import Fraction as F

CHAINS = {
    'D': (('N01', 'N14', 'N23', 'N51', 'N54G'), (10, 10, 10, 10)),
    'S': (('N08A', 'N01', 'N14', 'N34', 'N48', 'N45'), (2, 10, 6, 10, 6)),
    'B': (('N01', 'N14', 'N34', 'N51', 'N54'), (10, 6, 2, 10)),
    'C': (('N39C', 'N30D', 'N30C', 'N24', 'N39B', 'N01', 'N14', 'N45', 'N34', 'N48', 'N46'),
          (2, 2, 3, 2, 5, 6, 10, 3, 10, 6)),
}
ALIASES = {'N1': 'N01', 'N8A': 'N08A', 'N8B': 'N08A', 'N08': 'N08A', 'N08b': 'N08A', 'N1B': 'N01', 'N14B': 'N14'}


def _spec(chain, radices):
    vals = {chain[0]: F(1)}
    for lo, hi, r in zip(chain[:-1], chain[1:], radices):
        vals[hi] = vals[lo] * r
    n01 = vals['N01']
    spec = {s: (vals[s] / n01, r) for s, r in zip(chain[:-1], radices)}
    spec[chain[-1]] = (vals[chain[-1]] / n01, None)
    return spec


SYSTEMS = {k: _spec(*v) for k, v in CHAINS.items()}


def norm(sign):
    sign = sign.partition('@')[0]
    return ALIASES.get(sign, sign)


def readings(numerals):
    """numerals: [(count, sign)] -> {system: Fraction value} for every system in which the notation is valid."""
    out = {}
    if not numerals: return out
    for sys_, spec in SYSTEMS.items():
        v = F(0); ok = True
        for c, s in numerals:
            s = norm(s)
            if s not in spec: ok = False; break
            val, mx = spec[s]
            if mx is not None and c > mx: ok = False; break
            v += c * val
        if ok: out[sys_] = v
    return out
