"""PE2b: arithmetic validation with subset-sum closures (cf. Born et al. 2025 sec. 4.2; nlarch).

For each tablet and each intact reverse numeral r, and each system X in which r is valid: does some subset
(size >= 2) of the tablet's intact obverse entries that are valid in X sum exactly to r(X)?  A tablet is
INFORMATIVE if closures exist in at least one system but not in every system valid for r.
Test: the system predicted from the tablet's signs alone (naive Bayes trained on notation-unambiguous
entries of OTHER tablets; choice restricted to systems valid for r) vs the set of closing systems.
Null: system drawn from the training prior among the valid systems (5,000 draws).
Caveat: chance closures exist; they dilute the test (make it conservative) rather than bias it, because the
null and the model choose among the same valid systems.
"""
import sys, os, re, json, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from numerals import readings
from pe1_lexicon import load, NB, SYS, SEED, ROOT

UNIT = 120   # all values are multiples of 1/120 N01


def closes(target, vals):
    """subset (>=2 items) of vals summing exactly to target; vals/target in integer units."""
    if target <= 0: return False
    reach = {0: 0}                     # sum -> max items used (capped at 2)
    for v in vals:
        new = dict(reach)
        for s, k in reach.items():
            t = s + v
            if t <= target:
                new[t] = max(new.get(t, 0), min(2, k + 1))
        reach = new
    return reach.get(target, 0) >= 2


def main():
    rng = random.Random(SEED + 1)
    T, ents = load()
    lab = [e for e in ents if e['label'] and e['signs']]
    prior = collections.Counter(e['label'] for e in lab)
    cases = []
    for t in T:
        ob = [readings(e['numerals']) for e in t['entries'] if e['surface'] == 'obverse' and e['numerals'] and not e['damaged']]
        if len(ob) < 2: continue
        for e in t['entries']:
            if e['surface'] == 'obverse' or not e['numerals'] or e['damaged']: continue
            rr = readings(e['numerals'])
            valid = [s for s in SYS if s in rr]
            if len(valid) < 2: continue
            cl = []
            for s in valid:
                vals = [int(x[s] * UNIT) for x in ob if s in x]
                if closes(int(rr[s] * UNIT), vals): cl.append(s)
            if cl and len(cl) < len(valid):
                cases.append({'tab': t['id'], 'valid': valid, 'closing': cl,
                              'signs': [re.sub(r'[#?!\[\]]', '', x) for q in t['entries'] for x in q['signs'] if x != 'x']})
                break                                    # one case per tablet (independence)
    hits = 0; rows = []
    models = {}
    for c in cases:
        m = NB([(e['signs'], e['label']) for e in lab if e['tab'] != c['tab']])
        lp = m.logp(c['signs']); pred = max(c['valid'], key=lambda s: lp[s])
        ok = pred in c['closing']; hits += ok
        rows.append({**{k: c[k] for k in ['tab', 'valid', 'closing']}, 'pred': pred, 'ok': ok})
    null = []
    for _ in range(5000):
        null.append(sum(rng.choices(c['valid'], weights=[prior[s] + 1 for s in c['valid']])[0] in c['closing'] for c in cases))
    res = {'n_informative_tablets': len(cases), 'hits': hits, 'null_mean': sum(null) / len(null),
           'p': (sum(1 for h in null if h >= hits) + 1) / (len(null) + 1),
           'by_closing_system': dict(collections.Counter(s for c in cases for s in c['closing'])), 'rows': rows}
    json.dump(res, open(os.path.join(ROOT, 'results', 'pe2_subsetsum.json'), 'w'), indent=1)
    print({k: v for k, v in res.items() if k != 'rows'})


if __name__ == '__main__':
    main()


def baselines():
    """Deterministic prior baseline and a label-permuted model, on the same cases."""
    rng = random.Random(SEED + 2)
    T, ents = load()
    lab = [e for e in ents if e['label'] and e['signs']]
    prior = collections.Counter(e['label'] for e in lab)
    res = json.load(open(os.path.join(ROOT, 'results', 'pe2_subsetsum.json')))
    rows = res['rows']
    sig = {}
    for t in T:
        sig[t['id']] = [re.sub(r'[#?!\[\]]', '', x) for q in t['entries'] for x in q['signs'] if x != 'x']
    det = sum(max(r['valid'], key=lambda s: prior[s]) in r['closing'] for r in rows)
    perm_hits = []
    for _ in range(int(os.environ.get('RP', 100))):
        h = 0
        for r in rows:
            train = [e for e in lab if e['tab'] != r['tab']]
            ys = [e['label'] for e in train]; rng.shuffle(ys)
            m = NB([(e['signs'], y) for e, y in zip(train, ys)])
            lp = m.logp(sig[r['tab']]); h += max(r['valid'], key=lambda s: lp[s]) in r['closing']
        perm_hits.append(h)
    res['baseline_majority_among_valid'] = det
    res['null_permuted_model'] = {'mean': sum(perm_hits) / len(perm_hits), 'max': max(perm_hits),
                                  'p': (sum(1 for h in perm_hits if h >= res['hits']) + 1) / (len(perm_hits) + 1)}
    json.dump(res, open(os.path.join(ROOT, 'results', 'pe2_subsetsum.json'), 'w'), indent=1)
    print('majority-among-valid', det, 'permuted-model', res['null_permuted_model'])


if __name__ == '__main__' and os.environ.get('BASELINES'):
    baselines()
