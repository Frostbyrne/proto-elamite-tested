# Proto-Elamite, tested: which signs are counted with which number system?

Proto-Elamite (c. 3100–2900 BCE, mostly Susa) is an undeciphered accounting script. Its tablets record quantities in
several numeral systems: decimal (D), sexagesimal (S), bisexagesimal (B) and capacity (C). Englund (2004) noted
that "a comparably systematic analysis of the areas of application of proto-Elamite numerical systems has not yet been
undertaken". Born et al. (2025) built a classifier for numeral systems, but evaluated it on only 48 hand-labelled items.

This repository asks a falsifiable question: **can the non-numeric signs of an entry predict its number system on
tablets the model has never seen, better than shuffled controls can?** Where the answer is yes, a sign's system
affinity is a semantic clue: D counts animals and labourers, C counts grain, S counts vessels and some humans, and
B counts grain products (Englund 2004).

## Results (`results/pe1_lexicon.json`, reproducible with `R=300 python -I src/pe1_lexicon.py`)

**Labels.** Labels come from 1,113 intact numerals (on 472 tablets) whose digits are valid in exactly one system,
using Born et al.'s value table. Prediction uses the entry's signs only, never its digits. Cross-validation is 10-fold
and grouped by tablet, so no tablet is in both training and test.

| | held-out |
|---|---|
| accuracy | **0.908**, vs majority baseline 0.883 (88% of labels are C) |
| macro-F1 | **0.485**, vs label-permutation nulls of mean 0.25 and max 0.28 (entry- and tablet-level permutations; p ≤ 0.003) |
| S entries recovered | 44 / 71 |
| D entries recovered | 12 / 49 |

**Per-sign affinities**, counted at tablet level with a permutation null and Benjamini–Hochberg correction (q < 0.05):

| sign | system | tablets (counts) | status |
|---|---|---|---|
| M288 | C | 119 (C 115) | positive control: Englund's grain sign ✓ |
| M376 | S | 19 (S 18) | positive control: Englund ✓ |
| M056~f | S | 8 | agrees with Born et al. 2025 ✓ |
| M297, M297~b | C | 64, 36 (almost all C) | candidate, not previously stated as a system anchor as far as we know |
| M054 | D | 16 (D 6, C 10) | candidate. M054 is read as "yoke" (Damerow & Englund 1989). Yokes counted decimally, like animals, is plausible |
| M354 | B | 7 (B 2) | weak: B is rare, so two tablets reach significance |

**Arithmetic checks and negative results:**
- The worker sign M388 and the small-cattle sign M346 are *not* recovered as decimal. M388 appears mostly in capacity entries, which matches its use in ration texts and Born et al.'s list of multi-system signs.
- **Arithmetic validation by subset sums gives independent support** (`src/pe2_subsetsum.py`, `results/pe2_subsetsum.json`). Take 57 tablets where a reverse total equals the sum of some subset of intact obverse entries in some valid system, but not in all of them. The system predicted from the tablet's signs alone, by a model trained only on other tablets' notation, makes the arithmetic close on **38** of them. Comparisons: 31.7 expected from prior-weighted random choice (p = 0.007), 33 for "always pick the most common valid system", and a mean of 32.4 (max 38) for a model trained on shuffled labels (p = 0.03). This is moderate evidence that the sign→system associations are real.
- **Full-sum validation alone is underpowered.** The whole corpus has only **9 tablets** whose obverse entries sum to a reverse total in some system, but not in every system their notation allows. On those, the sign-predicted system balances the tablet 6 times, against 4.9 expected (p = 0.23). The surviving totals are too few to validate sign semantics by arithmetic at scale. This is a quantitative limit on the "use the totals" approach.

**Status.** These results are exploratory: cross-validated and permutation-controlled, but not pre-registered.

## Data and credits

- Transliterations: CDLI (cdli-gh/data, ATF); 1,506 texts that contain Proto-Elamite signs; parsed by `src/parse_pe.py`.
- Numeral values: Born, Monroe, Kelley & Sarkar 2025 (arXiv 2502.00090v2, Fig. 1), after Friberg, Damerow & Englund, and Dahl. The chain form is as implemented in nlarch/proto-elamite.
- Related work: Englund 2004; Born et al. 2019–2025 (SFU); nlarch/proto-elamite (totals closure with nulls).
- Companion project: [Linear A, tested](https://github.com/Frostbyrne/linear-a-tested).

Built with AI assistance (Claude). Code MIT; data under CDLI terms.
