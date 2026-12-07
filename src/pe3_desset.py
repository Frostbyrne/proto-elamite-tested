"""PE3: tests of the proposed phonetic values for Proto-Elamite signs (Desset et al. 2022, via Linear Elamite;
Dahl 2019), using sign-value assignments extracted from sfu-natlang/pe-sign-value-data (data/proposed_values.json).

T1 (metrology): phonetic signs used to spell words should not be bound to one numeral system.  For signs on
   >= 5 notation-labelled tablets, compare the share with a significant system affinity (results/pe1_lexicon.json,
   BH q < 0.05) between Desset-valued and unvalued signs (Fisher exact).
T2 (language): runs of >= 2 consecutive valued signs within an entry are read with the proposed values and scored
   with a smoothed syllable-bigram model of Elamite (CDLI Elamite cuneiform transliterations).  Null: the proposed
   values permuted among the valued signs (N perms).  Positive control: held-out Elamite words, encoded with
   pseudo-signs and subsampled to the same number of runs, scored against permutations of their own syllables.
"""
import sys, os, re, json, math, random, collections
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEED = 20261207
N = int(os.environ.get('N_PERM', 2000))


def norm_syl(s):
    s = s.lower().replace('sz', 'sh').replace('s,', 's').replace('t,', 't').replace('ḫ', 'h').replace('š', 'sh')
    s = re.sub(r'[0-9₀-₉]', '', s)
    return s


def elamite_words():
    words = []
    for line in open(os.path.join(ROOT, 'data', 'elamite_cdli.atf'), encoding='utf-8'):
        if not re.match(r"^\d+'?\.", line): continue
        body = line.split('.', 1)[1]
        body = re.sub(r'\{[^}]*\}', '', body); body = re.sub(r'_[^_]*_', ' ', body)
        for w in body.split():
            if re.search(r'\d\(|\[|\]|\.\.\.|x', w): continue
            w = re.sub(r'[#?!<>]', '', w)
            syl = [norm_syl(x) for x in w.split('-') if x and re.fullmatch(r'[a-zA-Zšḫ,]+[0-9₀-₉]*', x)]
            if len(syl) >= 2 and all(syl): words.append(syl)
    return words


class LM:
    def __init__(self, words, k=0.5):
        self.b = collections.Counter(); self.u = collections.Counter()
        for w in words:
            seq = ['#'] + w + ['#']
            for a, c in zip(seq, seq[1:]): self.b[(a, c)] += 1; self.u[a] += 1
        self.V = len({x for w in words for x in w}) + 2; self.k = k

    def lp(self, seq):
        s = ['#'] + seq + ['#']
        return sum(math.log((self.b[(a, c)] + self.k) / (self.u[a] + self.k * self.V)) for a, c in zip(s, s[1:]))


def pe_runs(valued):
    T = json.load(open(os.path.join(ROOT, 'data', 'pe.json')))
    runs = []
    for t in T:
        for e in t['entries']:
            cur = []
            for s in [re.sub(r'[#?!\[\]]', '', x) for x in e['signs']] + [None]:
                key = s.upper() if s else None
                if key in valued: cur.append(key)
                else:
                    if len(cur) >= 2: runs.append(cur)
                    cur = []
    return runs


def score(runs, vmap, lm):
    return sum(lm.lp([norm_syl(vmap[s]) for s in r]) for r in runs) / max(1, sum(len(r) + 1 for r in runs))


def main():
    rng = random.Random(SEED)
    props = json.load(open(os.path.join(ROOT, 'data', 'proposed_values.json')))
    words = elamite_words(); rng.shuffle(words)
    lm_all = LM(words)
    res = {'elamite_words': len(words), 'tests': {}}
    # T1
    aff = json.load(open(os.path.join(ROOT, 'results', 'pe1_lexicon.json')))['affinities']
    for who in ['desset', 'dahl']:
        valued = {k.upper(): v[0] for k, v in props[who].items() if not v[0].upper().startswith('M')}
        a_val = [a for a in aff if a['sign'].upper() in valued]; a_un = [a for a in aff if a['sign'].upper() not in valued]
        sv = sum(a['q'] < 0.05 for a in a_val); su = sum(a['q'] < 0.05 for a in a_un)
        # Fisher exact one-sided (valued more often system-bound)
        def comb(n, k): return math.comb(n, k)
        n1, n2, K = len(a_val), len(a_un), sv + su
        p = sum(comb(n1, i) * comb(n2, K - i) for i in range(sv, min(n1, K) + 1)) / comb(n1 + n2, K) if K else 1.0
        bound = [(a['sign'], valued[a['sign'].upper()], a['top_system'], a['counts'], round(a['q'], 3)) for a in a_val if a['q'] < 0.05]
        # T2
        runs = pe_runs(set(valued))
        obs = score(runs, valued, lm_all)
        signs = sorted(valued); vals = [valued[s] for s in signs]
        null = []
        for _ in range(N):
            v = vals[:]; rng.shuffle(v); null.append(score(runs, dict(zip(signs, v)), lm_all))
        mu = sum(null) / N; sd = (sum((x - mu) ** 2 for x in null) / N) ** .5
        res['tests'][who] = {'n_valued_signs': len(valued),
                             'T1': {'valued_tested': n1, 'valued_system_bound': sv, 'unvalued_tested': n2, 'unvalued_system_bound': su,
                                    'p_fisher_valued_more_bound': p, 'system_bound_valued_signs': bound},
                             'T2': {'n_runs': len(runs), 'n_run_signs': sum(map(len, runs)), 'obs_mean_logp': obs, 'null_mean': mu, 'null_sd': sd,
                                    'z': (obs - mu) / sd if sd else None, 'p': (sum(1 for x in null if x >= obs) + 1) / (N + 1)}}
        print(who, json.dumps(res['tests'][who], default=str)[:900], flush=True)
    # positive control: held-out Elamite words, same number of runs as the Desset test
    nrun = res['tests']['desset']['T2']['n_runs']
    cut = int(len(words) * 0.8); train, test = words[:cut], words[cut:]
    lm = LM(train)
    sylls = sorted({x for w in test for x in w})
    ctrl = []
    for rep in range(20):
        samp = [rng.choice(test) for _ in range(nrun)]
        enc = {s: f'S{i}' for i, s in enumerate(sylls)}; vmap = {v: k for k, v in enc.items()}
        runs = [[enc[x] for x in w] for w in samp]
        o = score(runs, vmap, lm)
        keys = sorted(vmap); vv = [vmap[k] for k in keys]; nl = []
        for _ in range(200):
            p_ = vv[:]; rng.shuffle(p_); nl.append(score(runs, dict(zip(keys, p_)), lm))
        ctrl.append((sum(1 for x in nl if x >= o) + 1) / 201)
    res['positive_control'] = {'n_runs': nrun, 'reps': 20, 'share_p_below_0.01': sum(p < 0.01 for p in ctrl) / 20, 'median_p': sorted(ctrl)[10]}
    print('positive control', res['positive_control'])
    json.dump(res, open(os.path.join(ROOT, 'results', 'pe3_desset.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
