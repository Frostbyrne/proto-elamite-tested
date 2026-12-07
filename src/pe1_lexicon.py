"""PE1/PE2: which numeral system goes with which Proto-Elamite sign - learned from notation, validated by
held-out notation AND by arithmetic.

Labels (notation): an intact numeral whose digits are valid in exactly one system (Born et al. 2025 Fig. 1).
Features: the non-numeric signs of the same entry (variant suffixes kept, e.g. M056~f; complex graphemes
|..| kept whole) - NO digit information is used for prediction.
Model: multinomial naive Bayes over entry signs, add-alpha smoothing, class prior from training labels.

PE1  tablet-grouped K-fold cross-validation (no tablet in both train and test).  Metric: accuracy / macro-F1
     on held-out unambiguous entries.  Nulls: (a) majority class, (b) labels permuted across training
     ENTRIES within each fold (R reps) -> accuracy distribution, (c) labels permuted across TABLETS
     (keeps within-tablet label clustering).
PE2  arithmetic validation on held-out tablets whose obverse entries sum to the reverse total in >=1
     system: is the sign-predicted system (tablet-level vote of entry predictions; model trained
     without this tablet) among the balancing systems?  Null: systems drawn from the training prior.
PE3  per-sign affinities: for signs on >= 5 tablets with labels, tablet-level counts per system; p-value
     by permuting system labels across tablets; Benjamini-Hochberg.  Positive controls: Englund 2004
     anchors M388 (workers, D), M346 (small cattle, D), M288 (grain, C), M376 (S).
"""
import sys, os, re, json, math, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from numerals import readings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEED = 20261207
K = 10
R = int(os.environ.get('R', 200))
SYS = 'DSBC'
ALPHA = 0.5


def load():
    T = json.load(open(os.path.join(ROOT, 'data', 'pe.json')))
    ents = []
    for t in T:
        for i, e in enumerate(t['entries']):
            if not e['numerals'] or e['damaged']: continue
            rd = readings(e['numerals'])
            signs = [re.sub(r'[#?!\[\]]', '', s) for s in e['signs'] if s != 'x']
            ents.append({'tab': t['id'], 'i': i, 'signs': signs, 'read': rd, 'surface': e['surface'],
                         'label': next(iter(rd)) if len(rd) == 1 else None})
    return T, ents


class NB:
    def __init__(self, data):
        self.cc = collections.Counter(); self.fc = {s: collections.Counter() for s in SYS}
        self.vocab = set()
        for signs, y in data:
            self.cc[y] += 1
            for f in signs: self.fc[y][f] += 1; self.vocab.add(f)
        self.tot = {s: sum(self.fc[s].values()) for s in SYS}

    def logp(self, signs):
        n = sum(self.cc.values()); V = len(self.vocab) + 1
        out = {}
        for s in SYS:
            lp = math.log((self.cc[s] + 1) / (n + 4))
            for f in signs:
                lp += math.log((self.fc[s][f] + ALPHA) / (self.tot[s] + ALPHA * V))
            out[s] = lp
        return out

    def predict(self, signs):
        lp = self.logp(signs); return max(lp, key=lp.get)


def folds(tabs, rng):
    tabs = sorted(tabs); rng.shuffle(tabs)
    return [set(tabs[i::K]) for i in range(K)]


def macro_f1(pairs):
    f = []
    for s in SYS:
        tp = sum(1 for y, p in pairs if y == s and p == s); fp = sum(1 for y, p in pairs if y != s and p == s)
        fn = sum(1 for y, p in pairs if y == s and p != s)
        if tp + fn == 0: continue
        pr = tp / (tp + fp) if tp + fp else 0; rc = tp / (tp + fn)
        f.append(2 * pr * rc / (pr + rc) if pr + rc else 0)
    return sum(f) / len(f)


def main():
    rng = random.Random(SEED)
    T, ents = load()
    lab = [e for e in ents if e['label'] and e['signs']]
    tabs = {e['tab'] for e in lab}
    F = folds(tabs | {t['id'] for t in T}, rng)

    def cv(perm=None):
        pairs = []
        for fset in F:
            train = [e for e in lab if e['tab'] not in fset]
            ys = [e['label'] for e in train]
            if perm == 'entry':
                rng.shuffle(ys)
            elif perm == 'tablet':
                bytab = collections.defaultdict(list)
                for e, y in zip(train, ys): bytab[e['tab']].append(y)
                keys = list(bytab); vals = [bytab[k] for k in keys]; rng.shuffle(vals)
                remap = {}
                for k, v in zip(keys, vals): remap[k] = v
                cnt = collections.defaultdict(int); ys = []
                for e in train:
                    v = remap[e['tab']]; ys.append(v[cnt[e['tab']] % len(v)]); cnt[e['tab']] += 1
            m = NB([(e['signs'], y) for e, y in zip(train, ys)])
            for e in lab:
                if e['tab'] in fset:
                    pairs.append((e['label'], m.predict(e['signs'])))
        return pairs

    pairs = cv()
    acc = sum(y == p for y, p in pairs) / len(pairs)
    maj = collections.Counter(y for y, _ in pairs).most_common(1)[0]
    res = {'n_labelled_entries': len(lab), 'n_tablets': len(tabs), 'label_counts': dict(collections.Counter(e['label'] for e in lab)),
           'cv_accuracy': acc, 'cv_macro_f1': macro_f1(pairs), 'majority_baseline': maj[1] / len(pairs), 'majority_class': maj[0],
           'confusion': {f'{y}->{p}': n for (y, p), n in collections.Counter(pairs).items()}}
    for kind in ['entry', 'tablet']:
        accs, f1s = [], []
        for _ in range(R):
            pp = cv(kind); accs.append(sum(y == p for y, p in pp) / len(pp)); f1s.append(macro_f1(pp))
        res[f'null_{kind}'] = {'acc_mean': sum(accs) / R, 'acc_max': max(accs), 'f1_mean': sum(f1s) / R, 'f1_max': max(f1s),
                               'p_acc': (sum(1 for a in accs if a >= acc) + 1) / (R + 1),
                               'p_f1': (sum(1 for a in f1s if a >= res['cv_macro_f1']) + 1) / (R + 1)}
    print(json.dumps({k: v for k, v in res.items() if k != 'confusion'}, indent=1), flush=True)

    # PE2 arithmetic validation
    arith = []
    for t in T:
        ob = [e for e in t['entries'] if e['surface'] == 'obverse' and e['numerals']]
        rv = [e for e in t['entries'] if e['surface'] == 'reverse' and e['numerals']]
        if len(ob) < 2 or not rv or any(e['damaged'] for e in ob + rv): continue
        Rd = [readings(e['numerals']) for e in ob]; TT = [readings(e['numerals']) for e in rv]
        bal = [s for s in SYS if all(s in r for r in Rd + TT) and sum(r[s] for r in Rd) == sum(r[s] for r in TT)]
        valid = [s for s in SYS if all(s in r for r in Rd + TT)]
        if bal and len(valid) > len(bal):            # informative: some valid system does NOT balance
            arith.append({'tab': t['id'], 'balancing': bal, 'valid': valid,
                          'signs': [re.sub(r'[#?!\[\]]', '', x) for e in t['entries'] for x in e['signs'] if x != 'x']})
    hits = 0; null_hits = []
    prior_all = collections.Counter(e['label'] for e in lab)
    rows = []
    for a in arith:
        train = [e for e in lab if e['tab'] != a['tab']]
        m = NB([(e['signs'], e['label']) for e in train])
        lp = m.logp(a['signs'])
        cand = {s: lp[s] for s in a['valid']}            # choose among systems the notation allows
        pred = max(cand, key=cand.get)
        ok = pred in a['balancing']; hits += ok
        rows.append({**{k: a[k] for k in ['tab', 'balancing', 'valid']}, 'pred': pred, 'ok': ok})
    for _ in range(5000):
        h = 0
        for a in arith:
            w = [prior_all[s] for s in a['valid']]
            pick = rng.choices(a['valid'], weights=w)[0]
            h += pick in a['balancing']
        null_hits.append(h)
    res['arith'] = {'n_informative_tablets': len(arith), 'hits': hits, 'null_mean': sum(null_hits) / len(null_hits),
                    'p': (sum(1 for h in null_hits if h >= hits) + 1) / (len(null_hits) + 1), 'rows': rows}
    print('PE2', {k: v for k, v in res['arith'].items() if k != 'rows'}, flush=True)

    # PE3 per-sign affinities at tablet level
    tab_lab = collections.defaultdict(collections.Counter); tab_signs = collections.defaultdict(set)
    for e in lab:
        tab_lab[e['tab']][e['label']] += 1
        for s in e['signs']: tab_signs[e['tab']].add(s)
    tab_major = {t: c.most_common(1)[0][0] for t, c in tab_lab.items()}
    sign_tabs = collections.defaultdict(set)
    for t, ss in tab_signs.items():
        for s in ss: sign_tabs[s].add(t)
    cands = [s for s, ts in sign_tabs.items() if len(ts) >= 5]
    tl = list(tab_major); base = [tab_major[t] for t in tl]
    idx = {t: i for i, t in enumerate(tl)}
    obs = {s: collections.Counter(tab_major[t] for t in sign_tabs[s]) for s in cands}
    ge = collections.Counter()
    NP = 2000
    for _ in range(NP):
        perm = base[:]; rng.shuffle(perm)
        for s in cands:
            c = collections.Counter(perm[idx[t]] for t in sign_tabs[s])
            for k in SYS:
                if c[k] >= obs[s][k]: ge[(s, k)] += 1
    aff = []
    for s in cands:
        k = max(SYS, key=lambda k: obs[s][k] / max(1, base.count(k)))
        aff.append({'sign': s, 'n_tablets': len(sign_tabs[s]), 'counts': dict(obs[s]), 'top_system': k,
                    'p': (ge[(s, k)] + 1) / (NP + 1)})
    aff.sort(key=lambda d: d['p']); m_ = len(aff); prev = 1
    for i in range(m_ - 1, -1, -1):
        q = min(prev, aff[i]['p'] * m_ / (i + 1)); aff[i]['q'] = q; prev = q
    res['affinities'] = aff
    anchors = {'M388': 'D', 'M346': 'D', 'M288': 'C', 'M376': 'S'}
    res['anchors'] = {s: next((a for a in aff if a['sign'] == s), None) for s in anchors}
    json.dump(res, open(os.path.join(ROOT, 'results', 'pe1_lexicon.json'), 'w'), indent=1)
    print('PE3 significant (q<0.05):', [(a['sign'], a['top_system'], a['n_tablets'], round(a['q'], 3)) for a in aff if a['q'] < 0.05])
    print('anchors:', {s: (a['top_system'], a['counts'], round(a['q'], 3)) if a else None for s, a in res['anchors'].items()})


if __name__ == '__main__':
    main()
