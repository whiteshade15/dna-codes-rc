# Twenty-four new lower bounds for DNA codes with constant GC-content and the reverse-complement constraint

A4^{GC,RC}(n,d,w) is the largest set C of words of length n over {A,C,G,T} such that every word has exactly
w letters in {C,G}, any two words differ in at least d positions (Hamming distance), and d(x, rc(y)) >= d for all
x, y in C, including x = y. Here rc is the Watson–Crick reverse complement. This constraint keeps a strand from
pairing with the wrong partner (DNA computing, DNA storage, barcodes). Below, w = floor(n/2).

| (n, d, w) | best value we found in the literature | new |
|---|---|---|
| (23, 13, 11) | 336 | **416** |
| (23, 15, 11) | 57 | **66** |
| (25, 14, 12) | 480 | **591** |
| (26, 13, 13) | 2974 | **3952** |
| (26, 14, 13) | 977 | **1226** |
| (26, 15, 13) | 351 | **428** |
| (27, 13, 13) | 6308 | **8581** |
| (27, 14, 13) | 1927 | **2536** |
| (27, 15, 13) | 655 | **842** |
| (27, 17, 13) | 114 | **128** |
| (27, 18, 13) | 56 | **60** |
| (28, 16, 14) | 459 | **603** |
| (28, 17, 14) | 194 | **237** |
| (28, 18, 14) | 93 | **103** |
| (29, 15, 14) | 2599 | **3526** |
| (29, 16, 14) | 898 | **1189** |
| (29, 17, 14) | 353 | **439** |
| (29, 18, 14) | 155 | **181** |
| (29, 19, 14) | 77 | **83** |
| (30, 16, 15) | 1767 | **2438** |
| (30, 17, 15) | 546 | **843** |
| (30, 18, 15) | 266 | **334** |
| (30, 19, 15) | 127 | **142** |
| (30, 20, 15) | 65 | **68** |

## Where the previous values come from
The published tables give the maximum over w. We also applied the standard derivations to every published value:
- A(n,d) >= A(n,d+1).
- For even n, A(n+1,d) >= A(n,d): insert the letter A in the middle of every word. Distances between words do not
  change; the middle A faces the T of every reverse complement, so the reverse-complement distances grow by 1.
- A(n+2,d) >= A(n,d) (insert two letters in the middle).
- A(n-1,d-1) >= A(n,d)/2 for odd n (delete the middle position, keep one GC class) and A(n-2,d-2) >= A(n,d)/3
  (delete two symmetric positions, keep the largest GC class). For (23,15) and (25,14), even a derivation that kept
  every word of its source code would stay below the new sizes. For n = 26..30 the "best value" column is the largest
  value obtained from the tables (n <= 30) by all these rules; we had no tables for n = 31, 32, whose codes could, after
  deleting positions, give more at n = 29, 30.

Previous values:
- (23,15): 57 is the direct table value (Montemanni, Smith and Koul, as given in N. Aboluion, *The construction of DNA codes using a computer algebra system*,
  PhD thesis, University of Glamorgan, 2011, Table 10.72; also survey
  arXiv:1607.00266, Table XIII). Lifting A(22,15) >= 44 (idkyet312/dna-gc-code-bounds, December 2026) gives less.
  Deleting two symmetric positions from the 65-word code at (25,17) guarantees only 22 words, and can never give more than 65.

Not claimed: our 206-word code for (22,13). The tables give 192, but deleting two symmetric positions from Aboluion's
320-word linear code at (24,16) guarantees 107 words and could give up to 320; we could not rebuild that code to check.
- n = 26..30: values from Aboluion 2011 Tables 10.64 and 10.72, survey Table XIII and idkyet312, after the derivations.
- (25,14): 480 is the direct table value (same sources). Lifting Aboluion's linear code A(24,16) >= 320 (Tables 10.64 and 10.72)
  gives less, and no code of length 26 to 29 with enough distance has more than 591 words in these tables.

Also checked: P. Gaborit and O. D. King's online table (n <= 20 only), owhs/DNA_GC_codes_2026 (n <= 16), and the
pending contributions to the Left to Solve biology problem `dna-codes-constant-gc-content` (none for n >= 21).
If you know of a larger code for any of these parameters, please open an issue.

## Files
`codes/GCRC_n<n>_d<d>_w<w>_M<size>.txt`: the set C ∪ rc(C), 2·size words, one per line (first line is a comment).

## Verification
`check.py` is a short stand-alone Python checker (no shared code with the search). It checks length, alphabet,
GC-content, distinct words, every pairwise distance and every reverse-complement distance:

    python3 check.py codes/GCRC_n23_d15_w11_M66.txt 23 15

## How they were found
`grow.c`: iterated greedy growth. A word is found by local search that has distance >= d to every word of the current
code and to its own reverse complement; it is added with its reverse complement. When no word can be added, a third
of the pairs is removed at random and the growth restarts. About one to two minutes per cell on 4 cores.

    gcc -O3 -o grow grow.c
    ./grow 23 15 0 4000 80 100 11 > code.txt

Author: Cyrus White (whiteshade15). Found and checked with the help of Claude (Anthropic), an AI assistant. Previous values credited to
N. Aboluion (PhD thesis, 2011), Montemanni, Smith and Koul, and the survey arXiv:1607.00266.
