# Erdős #971: exact census of least primes in residue classes, 1000 ≤ d ≤ 10^6

**Partial result only (finite data).** It does not solve #971 and is not a prize claim.

Let p(a,d) be the least prime ≡ a (mod d). #971 asks whether there is c>0 with p(a,d) > (1+c)·φ(d)·log d for ≫ φ(d) classes a, for all large d.

## What was computed
For every d with 1000 ≤ d ≤ 1,000,000 (999,001 moduli, about 3.0·10^11 reduced classes) and every reduced class a: exact N_c(d) = #{a : p(a,d) > (1+c)·φ(d)·log d} for c ∈ {0, 0.1, 0.25, 0.5, 1, 2}, and M(d) = max_a p(a,d). `data/census_1000_1000000.csv.gz` (split for upload into `.part0`, `.part1`, `.part2`; join them with `cat data/census_1000_1000000.csv.gz.part* > data/census_1000_1000000.csv.gz`) has one row per d (SHA-256 of the uncompressed CSV in `data/census.sha256`). Largest prime needed: 342,032,531 (d = 903,797); prime table to 10^9.

The only earlier census I found (davidbp87-droid/erdos-971-least-prime-census, 25 Dec 2026) stops at d ≤ 10^5. My program reproduces its table on [1000, 10^5] (all minima and the maximum ratio 20.3548 at d = 97259, p = 22,736,699), then goes 10 times further.

Two repositories claim a proof of an affirmative answer (github.com/daizisheng/erdos-971-lean, a Lean formalization marked "unreviewed", and github.com/ChamchiMaY0/erdos971-candidate-proof, a candidate manuscript). I have not assessed them; they contain no census of this kind.

## Result: minimum proportion N_c(d)/φ(d) over d in a range (d attaining it)
| range | c=0 | c=0.1 | c=0.25 | c=0.5 | c=1 | c=2 |
|---|---|---|---|---|---|---|
| [50000, 100000] | 0.2434 (60060) | 0.2194 (60060) | 0.1833 (60060) | 0.1286 (60060) | 0.0698 (60060) | 0.0189 (66990) |
| [100001, 200000] | 0.2618 (120120) | 0.2340 (120120) | 0.1893 (133980) | 0.1405 (102102) | 0.0763 (145860) | 0.0209 (106260) |
| [200001, 500000] | 0.2709 (210210) | 0.2397 (204204) | 0.1933 (219450) | 0.1469 (244530) | 0.0793 (203490) | 0.0239 (210210) |
| [500001, 1000000] | 0.2735 (510510) | 0.2421 (510510) | 0.1946 (510510) | 0.1502 (510510) | 0.0808 (510510) | 0.0245 (510510) |

So for every d in [500001, 10^6], at least 24.21% of the reduced classes have p(a,d) > 1.1·φ(d)·log d and at least 2.45% have p(a,d) > 3·φ(d)·log d. The minima grow from range to range and are always reached at highly composite d (60060, 120120, 210210, 510510). Means on [500001, 10^6]: 0.331, 0.297, 0.254, 0.195, 0.115, 0.041. Largest max_a p(a,d)/(φ(d) log d) on [100001, 10^6]: 27.6544 at d = 903,797 (p = 342,032,531). Full tables: `data/analysis.txt`.

This is finite evidence consistent with an affirmative answer; it proves nothing asymptotically.

## Method and exactness
`src/c971.c`: for each d, mark non-reduced residues, scan the primes in increasing order, fast reduction mod d (Lemire), count classes hit by primes ≤ (1+c)·φ(d)·log d for each c, then continue until all φ(d) classes are filled to get M(d). The program aborts if the prime table is exhausted (it was not). Comparisons use double; `src/margin.c` shows the closest prime to any threshold over all d and c is 1.29·10^-6 away (d = 558644, c = 2), far above double rounding (~10^-8), so no count is borderline.

## Checks
* `src/chk_small.py`: independent per-class search (trial division) for all 3 ≤ d ≤ 600: all rows equal (phi, six counts, M).
* Reproduction of the published d ≤ 10^5 table (see above).
* Blind review (`review/`): a separate Claude instance, given only the definition and the list of 50 moduli (`review/blind_list.txt`, 20 chosen extremal or highly composite, 30 random in [10^5, 10^6]), wrote its own program (`review/lp.c`: walks a, a+d, a+2d,… with deterministic Miller–Rabin, long double thresholds) and obtained phi, the six counts and M(d) for all 50 plus 4 self-test moduli. All 54 rows agree exactly with `data/census_1000_1000000.csv.gz`.

## Reproduce
```
gcc -O3 -march=native -fopenmp -o c971 src/c971.c -lm
./c971 1000 1000000 1000000000 1000000 census.csv 4     # about 25 min on 4 cores, 1 GB RAM
python3 src/analyze971.py census.csv
```
(The run in the package was done in four chunks; chunk files concatenate to the same CSV.)

## Disclosure
Computed with AI assistance: Claude (Anthropic) wrote and ran the code and the checks; a second Claude instance did the blind review. No Lean, no human referee; the submitter did not check the mathematics personally.

Second session (before publishing): recomputed 15 moduli in [1000, 20000] (including 1000, 1260, 3150, 12558) by a per-class search with sympy primality, all equal to the CSV; recomputed the [500001, 10^6] minima and the largest ratio from the CSV; checked the SHA-256 and the row count (999,001).
