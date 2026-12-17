# Programs for "Stable Partners and the Growth of Stable Matching Counts" and its supplement

Theorem, lemma and section numbers are those of the paper, or of the supplement where marked (theorem-like statements
share one counter in each document). No data are read, and no package or solver is needed except for the optional
`find_weights.py`. Assertions must be enabled (do not use `python -O` or `-DNDEBUG`): the programs stop if a checked
statement fails. Each program prints its output; the saved output is the file in `results/` named in the tables. Run
times are wall times of one run on a Windows desktop computer.

## Python programs (Python 3.11, standard library only, except `find_weights.py`)

Run from the top folder, for example `python3 -I code/weights.py` (on Windows `py -3 -I code\weights.py`).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `weighted_partitions.py` | 70 s | `weighted_partitions.out` | Lemma 15: the table of squared norms for all cores with up to four loops, by unordered event partitions; 3,075,601 marked configurations; checks the equality cases (imports `star_partitions.py`) |
| `starcheck.py` | 8 s | `starcheck.out` | the column without loops of the table of Lemma 15 for the cores 33, 333, 3333: maxima 10, 29, 78 |
| `star_partitions.py` | 4 s | `star_partitions.out` | the same three maxima by unordered event partitions |
| `rounds.py` | 4 s | `rounds.out` | Section 4.3: the construction of (3) on preference lists, by blocking pairs: stable matchings, intervals and marked matchings for small blocks, and the no-return property for 1 <= D, r <= 32 (test only) |
| `test_intervals.py` | 5 s | `test_intervals.out` | Section 4.2: the partition into intervals on all histories through order four (test only; imports `check_representation.py`) |
| `test_families.py` | 8 s | `test_families.out` | Section 4.2: the passage from families to whole profiles on all 46,656 profiles of order three, and an example of order four (test only) |
| `check_representation.py` | 9 s | `check_representation.out` | Propositions 1 and 2 and Lemma 3 on small cases: all 46,656 profiles with three men and three women, all 1,859 labeled histories on four men (test only) |
| `insertcheck.py` | 3 s | `insertcheck.out` | the count of assignments in the proof of Theorem 4 against direct counting, 6,052 comparisons through order four (test only) |
| `marginals.py` | 2 s | `marginals.out` | the construction of Theorem 6, counting ideals directly; the example (1,3,2) with counts 3, 9, 6; the trees for all counts 1 to 512 |
| `test_marginals.py` | 5 s | `test_marginals.out` | the construction of Theorem 6 for 2,800 positive rational vectors (test only) |
| `weights.py` | 40 s | `weights.out` | Supplement, Theorem 4: (B1), the increment inequalities, (B4) and (B5) (130,385 tests), the weight sum 3173263541407/3200000000000 and exp(W) < 2.696, in exact rational arithmetic |
| `weights_second.py` | 30 s | `weights_second.out` | Supplement: the same estimates by a second method that bounds lambda directly; exp(W) in (2.69566481001101, 2.69566481001102) |
| `check_pairs.py` | 1 s | `check_pairs.out` | Supplement, Appendix A: rational checks for (P), the exceptional logarithm and the weight tail (sigma_81, sigma_512) |
| `pair_boxes.py` | 11 s | `pair_boxes.out` | Supplement, Section 3.1: a second proof of the two scalar tests of (P) on 653 and 14,018 closed boxes |
| `benchmarks.py` | 1 s | `benchmarks.out` | Supplement, Section 4.1: the enclosures 2.280142072 < gamma_X < 2.280142073 and 2.695664810 < exp(W) < 2.695664811 (reads the weights from `weights.py`) |
| `support_five.py` | 2 min | `support_five.out` | Supplement, Appendix B: the five-label check on 187,833 canonical prefixes; minima 153/1250 and 81/500 (made optional by Lemma 5 of the supplement) |
| `small_support.py` | 3 s | `small_support.out` | Supplement: local checks of the two-swap argument on all histories with at most four labels, and a seven-label example showing that (B4) is used in the average (test only) |
| `charge_trials.py` | 2 min | `charge_trials.out` | Supplement: tests of the charge allocation on canonical prefixes and 11,200 seeded random histories with 6 to 12 labels (test only) |
| `find_weights.py` | 15 s | `find_weights.out` | Supplement: optional floating-point search for the 80 weights and the tail constant (NumPy, SciPy, `OPENBLAS_NUM_THREADS=1`); not a proof step; its output equals the weights in `weights.py` |

## C++ programs

They use the C++17 standard library and the GCC built-in functions `__builtin_popcount` and `__builtin_ctz`. With
Microsoft C++ (Visual Studio 2022 Build Tools): `code\build.bat weighted`, which compiles with `/FIcompat.h` (the
header maps the two built-in functions to Microsoft intrinsics), then run `code\weighted.exe`. With g++:
`g++ -std=c++17 -O3 code/weighted.cpp -o weighted && ./weighted`. The saved outputs were produced with Microsoft C++
on Windows.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `weighted.cpp` | 4 s | `weighted.out` | Lemma 15: the table of squared norms by chronological enumeration (the same table as `weighted_partitions.py`) |
| `support_five_labeled.cpp` | 8 s | `support_five_labeled.out` | Supplement, Appendix B: the five-label check on 7,011,835 labeled prefixes, with no reductions; the same minima as `support_five.py` |
