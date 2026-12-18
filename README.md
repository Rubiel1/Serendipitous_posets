<h1 align="center">Serendipitous_posets</h1>

<p align="center">
  <img alt="C" src="https://img.shields.io/badge/language-C-blue">
  <img alt="License" src="https://img.shields.io/badge/license-MIT-yellow">
  <a href="https://arxiv.org/abs/2612.29035">
  <img alt="Preprint in arXiv"
       src="https://img.shields.io/badge/Paper-arXiv-blue?style=flat">
</a>
</p>

<p align="center">
  Code created by an AI agent to search for posets with small balance constant.
</p>

This repository contains the two C programs used in the paper:

| file | role in the paper |
|---|---|
| `ladder_search.c` | **Discovery program.** It searches ladders with broken rungs whose gaps between broken rungs are 1, 3 or 4. It uses a closed-form shortcut instead of the transitive closure, and that shortcut is how it found the 23-point poset Q. |
| `ladder_scan.c` | **Verification program.** It takes the full transitive closure and scans *all* 2^(n−3) ladders with broken rungs on n points. It confirmed that Q is below every ladder with broken rungs on 23 points. |

## Quick links

- [Background](#background)
- [Quickstart](#quickstart)
- [`ladder_search.c`: options](#ladder_searchc-options)
- [`ladder_scan.c`: usage](#ladder_scanc-usage)
- [Running tests](#running-tests)
- [Citation](#-citation)

## Background

For a finite poset P, the balance constant is

    δ(P) = max over incomparable pairs {x,y} of min( Pr(x<y), Pr(y<x) ),

where Pr is the probability over a uniformly random linear extension. The 1/3–2/3 conjecture says that δ(P) ≥ 1/3 whenever P is not a chain.

Peczarski's ladder with broken rungs L_{n,B} has elements 0, 1, …, n−1, built as follows:
- **Chains:** i < i+2 for every i, so the even labels form one chain and the odd labels form the other.
- **Rungs:** i < i+3 for every i that is not in the set B of broken rungs.

Both programs count linear extensions as lattice paths in the grid of order ideals of the two chains, which is the standard method for width-two posets.

## Quickstart

Build both programs (any C99 compiler; `ladder_search.c` needs `__int128`, available in gcc and clang):

```bash
gcc -O2 -o ladder_search ladder_search.c
gcc -O2 -o ladder_scan   ladder_scan.c
```

Evaluate the poset Q of the paper:

```bash
./ladder_search -n 23 -S 1,5,8,9,10,11,14,18
# delta = 35030/100409 = 0.348873108984  e = 100409
```

Check that no ladder with broken rungs on 23 points does better:

```bash
./ladder_scan 23
# n=23 min=0.348906104741246
# B=1,5,8,11,14,18, 0.348906104741246
```

Since 35030/100409 = 1130/3239 ≈ 0.348873 < 0.348906 ≈ 28148/80675, Q beats every ladder with broken rungs on 23 points.

## `ladder_search.c`: options

```
./ladder_search -n N [-shard K -shards M] [-top T] [-parts 1,3,4] [-free-ends]
./ladder_search -n N -S s1,s2,...,sk
```

| option | meaning | default |
|---|---|---|
| `-n N` | number of points, 12 ≤ N ≤ 160 | required |
| `-S list` | evaluate one broken-rung set and stop; prints δ as an exact fraction and e(P) | off |
| `-parts list` | allowed gaps between consecutive broken rungs | `1,3,4` |
| `-free-ends` | allow any part as the first and last gap (otherwise both must be 4) | off |
| `-top T` | how many best sets to report (at most 64) | 10 |
| `-shard K -shards M` | split the search into M pieces and run piece K, for clusters | `0` of `1` |

In search mode the first broken rung is 1 and the last is n−5. The output is one JSON object with the T best sets, each with its exact δ, e(P), the set S and its gap word:

```bash
./ladder_search -n 23 -top 3
# {"n":23,...,"words_total":40,"words_scanned":40,"top":[
#  {"delta":"35030/100409",...,"S":[1,5,8,9,10,11,14,18],"gaps":[4,3,1,1,1,3,4]},
#  {"delta":"28148/80675", ...,"S":[1,5,8,11,14,18],"gaps":[4,3,3,3,4]},
#  ...
```

Large n can be split over many jobs, for example

```bash
for k in $(seq 0 999); do ./ladder_search -n 51 -shard $k -shards 1000 > out_51_$k.json; done
```

**Important: this program does not compute ladders exactly in every case.** It sets the staircases α and β with a closed formula instead of taking the transitive closure. The formula assumes i < i+5 for every i, which fails when the rungs i<i+3 and i+2<i+5 are both broken. In that case the program evaluates the ladder *plus* the extra relation i < i+5. This is how the poset Q (Peczarski's L_{23,1,5,8,9,10,11,14,18} plus 8<13 and 9<14) was found; see the paper, Section "How we discovered the posets". Use `ladder_scan.c`, or any program that takes the closure, to evaluate true ladders.

## `ladder_scan.c`: usage

```
./ladder_scan N
```

It enumerates every B ⊆ {0, …, N−4}, which is 2^(N−3) ladders, and computes the full order by transitive closure. It skips linear sums, then prints:
- the minimum δ, and
- up to 20 sets B whose δ is within 1e-9 of that minimum.

Values are computed in double precision for screening; recheck the winners exactly, for example with `ladder_search -S`, which uses exact integers. Memory use is 8·2^(N−3) bytes (8 MB at N = 23), and N = 23 takes about 2–3 seconds.

## Running tests

Each command below should print the value shown.

| command | expected |
|---|---|
| `./ladder_search -n 23 -S 1,5,8,9,10,11,14,18` | `35030/100409` (the poset Q, δ = 1130/3239) |
| `./ladder_search -n 23 -S 1,5,8,11,14,18` | `28148/80675` (Peczarski's L_23) |
| `./ladder_search -n 50 -S 1,5,8,9,12,13,17,20,21,25,26,29,33,34,37,38,41,45` | `39148472052/112223608848` (Peczarski's L_50 = U_1) |
| `./ladder_search -n 49 -shard 0 -shards 1 -top 1` | `24064660548/68984122608` (Peczarski's L_49) |
| `./ladder_scan 17` | `min=0.348943002408349`, `B=1,5,8,12,` (Peczarski's L_17) |
| `./ladder_scan 23` | `min=0.348906104741246`, `B=1,5,8,11,14,18,` (unique minimiser) |

The values for n = 17, 23, 49 and 50 are those of Peczarski's Tables 1 and 2 (Exp. Math. 28, 2019).

## 📚 Citation

If you use this code, please cite:

```bibtex
@misc{dolorescuenca2026serendipitousposetssmallbalance,
      title={Serendipitous posets with small balance constants}, 
      author={Eric Dolores-Cuenca and Jose L. Mendoza-Cortes},
      year={2026},
      eprint={2612.29035},
      archivePrefix={arXiv},
      primaryClass={math.CO},
      url={https://arxiv.org/abs/2612.29035}, 
}
```
