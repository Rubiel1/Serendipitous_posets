/* ladder_search.c -- exhaustive balance-constant search over the ladder family.
 *
 * FAMILY.  Start from the ladder L_n on {v_1..v_n} with  v_i < v_j  iff  j-i >= 2.
 * Pick S = {s_1 < ... < s_k} subset of {1..n-5} with s_1 = 1, s_k = n-5, and every
 * consecutive difference s_{m+1}-s_m in PARTS (default {1,3,4}).  L_{n,S} is L_n with
 * the relation v_{s+1} < v_{s+4} DELETED for each s in S.  Width stays 2.
 *
 * Chains:  a_i = v_{2i-1}  (i=1..s),  b_j = v_{2j}  (j=1..t),  s=ceil(n/2), t=floor(n/2).
 *   alpha[j] = 0 if j==1 else max(0, (j-1) - [2j-4 in S])      a_i < b_j  iff i <= alpha[j]
 *   beta[i]  = 0 if i<=2 else max(0, (i-2) - [2i-5 in S])      b_j < a_i  iff j <= beta[i]
 *
 * delta(P) = max over incomparable pairs of min(p, 1-p), computed exactly as a rational.
 *
 * BUILD    gcc -O2 -o ladder_search ladder_search.c
 * RUN      ./ladder_search -n 51 -shard 0 -shards 1000 > out_51_0000.json
 * VERIFY   ./ladder_search -n 49 -shard 0 -shards 1      (expect 0.348843467717)
 *          ./ladder_search -n 51 -S 1,5,8,9,12,13,17,20,21,24,25,28,32,33,36,37,40,44,46
 *
 * Known values to check against:
 *   n=29  739884/2120952        0.3488452355
 *   n=33  6122484/17550720      0.3488451756
 *   n=41  350888940/1005863472  0.3488435059
 *   n=45  2907777132/8335478160 0.3488434708
 *   n=49  24064660548/68984122608 0.3488434677
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned long long u64;
typedef __int128 i128;

#define MAXN 160
#define MAXH 96          /* >= ceil(MAXN/2)+2 */
#define MAXTOP 64

static int n, s, t, Smax;
static int parts[8], nparts = 3;
static int freeEnds = 0;         /* 1 => first/last gap may be any part */
static int topM = 10;

static int Sv[MAXN], Sn;
static unsigned char inS[MAXN * 2];

static int alp[MAXH], bet[MAXH];
static u64 F[MAXH][MAXH], B[MAXH][MAXH];
static u64 Gc[MAXH], Sf[MAXH + 1];

/* ---- exact leaf counting, for O(1) subtree skipping ---- */
static u64 memo0[MAXN], memo1[MAXN];
static char have0[MAXN], have1[MAXN];

static int okFirst(int p) { return freeEnds ? 1 : (p == 4); }
static int okLast (int p) { return freeEnds ? 1 : (p == 4); }

static u64 cnt(int rem, int isFirst)
{
    if (rem == 0) return 1;
    if (isFirst) { if (have1[rem]) return memo1[rem]; }
    else         { if (have0[rem]) return memo0[rem]; }
    u64 tot = 0;
    for (int k = 0; k < nparts; k++) {
        int p = parts[k];
        if (p > rem) continue;
        if (isFirst && !okFirst(p)) continue;
        if (p == rem && !okLast(p)) continue;
        tot += cnt(rem - p, 0);
    }
    if (isFirst) { memo1[rem] = tot; have1[rem] = 1; }
    else         { memo0[rem] = tot; have0[rem] = 1; }
    return tot;
}

/* ---- top-M table, exact rational ordering ---- */
static struct { u64 m, e; int S[MAXN], Sn; } top[MAXTOP + 1];
static int topN = 0;

static int lessThan(u64 m1, u64 e1, u64 m2, u64 e2)
{ return (i128)m1 * (i128)e2 < (i128)m2 * (i128)e1; }

static void offer(u64 m, u64 e)
{
    if (topN == topM && !lessThan(m, e, top[topN - 1].m, top[topN - 1].e)) return;
    int pos = topN;
    while (pos > 0 && lessThan(m, e, top[pos - 1].m, top[pos - 1].e)) {
        if (pos < topM) top[pos] = top[pos - 1];
        pos--;
    }
    if (pos >= topM) return;
    top[pos].m = m; top[pos].e = e; top[pos].Sn = Sn;
    memcpy(top[pos].S, Sv, sizeof(int) * Sn);
    if (topN < topM) topN++;
}

/* ---- evaluate the poset currently described by Sv[0..Sn-1] ---- */
static void evaluate(void)
{
    for (int j = 1; j <= t; j++) {
        int v = (j <= 1) ? 0 : ((j - 1) - ((2 * j - 4 >= 1) && inS[2 * j - 4]));
        alp[j] = v < 0 ? 0 : v;
    }
    for (int i = 1; i <= s; i++) {
        int v = (i <= 2) ? 0 : ((i - 2) - ((2 * i - 5 >= 1) && inS[2 * i - 5]));
        bet[i] = v < 0 ? 0 : v;
    }
    for (int i = 0; i <= s; i++) for (int j = 0; j <= t; j++) F[i][j] = 0;
    F[0][0] = 1;
    for (int i = 0; i <= s; i++) for (int j = 0; j <= t; j++) {
        u64 v = F[i][j]; if (!v) continue;
        if (i < s && bet[i + 1] <= j) F[i + 1][j] += v;
        if (j < t && alp[j + 1] <= i) F[i][j + 1] += v;
    }
    u64 L = F[s][t];
    if (!L) return;

    for (int i = 0; i <= s; i++) for (int j = 0; j <= t; j++) B[i][j] = 0;
    B[s][t] = 1;
    for (int i = s; i >= 0; i--) for (int j = t; j >= 0; j--) {
        u64 v = B[i][j]; if (!v) continue;
        if (i > 0 && bet[i] <= j) B[i - 1][j] += v;
        if (j > 0 && alp[j] <= i) B[i][j - 1] += v;
    }

    /* prune against the incumbent M-th best once the table is full */
    int useThr = (topN == topM);
    u64 thrM = useThr ? top[topM - 1].m : 0, thrE = useThr ? top[topM - 1].e : 1;

    u64 dm = 0;
    for (int j = 1; j <= t; j++) {
        for (int ip = 0; ip <= s; ip++)
            Gc[ip] = (ip >= alp[j]) ? F[ip][j - 1] * B[ip][j] : 0;
        Sf[s + 1] = 0;
        for (int ip = s; ip >= 0; ip--) Sf[ip] = Sf[ip + 1] + Gc[ip];
        for (int i = 1; i <= s; i++) {
            if (i <= alp[j] || j <= bet[i]) continue;     /* comparable */
            u64 c = Sf[i];
            u64 bal = (c < L - c) ? c : (L - c);
            if (bal > dm) {
                dm = bal;
                if (useThr && !lessThan(dm, L, thrM, thrE)) return;
            }
        }
    }
    if (dm == 0) return;                                   /* chain: no pair */
    offer(dm, L);
}

/* ---- sharded DFS over gap words ---- */
static u64 idx = 0, shardLo, shardHi, scanned = 0;

static void dfs(int cur, int rem, int isFirst)
{
    if (rem == 0) {
        if (idx >= shardLo && idx < shardHi) { scanned++; evaluate(); }
        idx++;
        return;
    }
    for (int k = 0; k < nparts; k++) {
        int p = parts[k];
        if (p > rem) continue;
        if (isFirst && !okFirst(p)) continue;
        if (p == rem && !okLast(p)) continue;
        u64 c = cnt(rem - p, 0);
        if (idx + c <= shardLo || idx >= shardHi) { idx += c; continue; }
        Sv[Sn++] = cur + p; inS[cur + p] = 1;
        dfs(cur + p, rem - p, 0);
        inS[cur + p] = 0; Sn--;
    }
}

int main(int argc, char **argv)
{
    long shard = 0, shards = 1;
    char *single = NULL;
    parts[0] = 1; parts[1] = 3; parts[2] = 4; nparts = 3;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-n"))            n       = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-shard"))   shard   = atol(argv[++i]);
        else if (!strcmp(argv[i], "-shards"))  shards  = atol(argv[++i]);
        else if (!strcmp(argv[i], "-top"))     topM    = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-S"))       single  = argv[++i];
        else if (!strcmp(argv[i], "-free-ends")) freeEnds = 1;
        else if (!strcmp(argv[i], "-parts")) {
            nparts = 0; char *q = strtok(argv[++i], ",");
            while (q && nparts < 8) { parts[nparts++] = atoi(q); q = strtok(NULL, ","); }
        } else { fprintf(stderr, "unknown arg %s\n", argv[i]); return 2; }
    }
    if (n < 12 || n > MAXN) { fprintf(stderr, "need 12 <= n <= %d\n", MAXN); return 2; }
    if (topM > MAXTOP) topM = MAXTOP;
    s = (n + 1) / 2; t = n / 2; Smax = n - 5;
    memset(inS, 0, sizeof(inS));

    if (single) {                       /* evaluate one explicit S and stop */
        Sn = 0; char *q = strtok(single, ",");
        while (q) { int v = atoi(q); Sv[Sn++] = v; inS[v] = 1; q = strtok(NULL, ","); }
        topM = 1; evaluate();
        if (topN) printf("delta = %llu/%llu = %.12f  e = %llu\n",
                         top[0].m, top[0].e, (double)top[0].m / top[0].e, top[0].e);
        else printf("no incomparable pair\n");
        return 0;
    }

    u64 total = cnt(n - 6, 1);
    if (shards < 1) shards = 1;
    if (shard < 0 || shard >= shards) { fprintf(stderr, "bad shard\n"); return 2; }
    shardLo = (u64)((i128)total * shard / shards);
    shardHi = (u64)((i128)total * (shard + 1) / shards);

    Sn = 0; Sv[Sn++] = 1; inS[1] = 1;
    dfs(1, n - 6, 1);

    printf("{\"n\":%d,\"shard\":%ld,\"shards\":%ld,\"parts\":[", n, shard, shards);
    for (int i = 0; i < nparts; i++) printf("%s%d", i ? "," : "", parts[i]);
    printf("],\"free_ends\":%d,\"words_total\":%llu,\"words_scanned\":%llu,\"top\":[",
           freeEnds, total, scanned);
    for (int r = 0; r < topN; r++) {
        printf("%s\n {\"delta\":\"%llu/%llu\",\"delta_float\":%.12f,\"linear_extensions\":%llu,\"S\":[",
               r ? "," : "", top[r].m, top[r].e, (double)top[r].m / top[r].e, top[r].e);
        for (int k = 0; k < top[r].Sn; k++) printf("%s%d", k ? "," : "", top[r].S[k]);
        printf("],\"gaps\":[");
        for (int k = 1; k < top[r].Sn; k++)
            printf("%s%d", k > 1 ? "," : "", top[r].S[k] - top[r].S[k - 1]);
        printf("]}");
    }
    printf("\n]}\n");
    return 0;
}
