/* SPLIT445-1 candidate enumerator v3 (= v2 + branching restricted to the RREF free variables, given after the equations as "nb v1 .. vnb") (own code): exact DFS with interval propagation for a 0/1
 * system  sum_j a_ij x_j = b_i  with SIGNED integer coefficients (base equations + their exact rational RREF scaled to
 * integers, supplied by the wrapper).  Input (stdin): nv ne, then per equation: b k v1 a1 ... vk ak.
 * Output: one line per solution (indices of the ones), then "COUNT c NODES m".  */
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
static int nv, ne;
static ll *eb; static int *ek, **evar; static ll **ecoef;
static int *vdeg, **veq; static ll **vco;
static int *val; static ll *cur, *mn, *mx;   /* mn = sum of negative free coefs, mx = sum of positive free coefs */
static int *trail, tlen;
static ll count = 0, nodes = 0;
static int *inq, *queue, qh, qt; static int *isbr;

static void push(int e) { if (!inq[e]) { inq[e] = 1; queue[qt] = e; qt = (qt + 1) % (ne + 1); } }
static int assign(int v, int x) {
    val[v] = x; trail[tlen++] = v;
    int ok = 1;
    for (int t = 0; t < vdeg[v]; t++) {
        int e = veq[v][t]; ll c = vco[v][t];
        if (c > 0) mx[e] -= c; else mn[e] -= c;
        if (x) cur[e] += c;
        if (cur[e] + mn[e] > eb[e] || cur[e] + mx[e] < eb[e]) ok = 0;
        push(e);
    }
    return ok;
}
static void undo(int to) {
    while (tlen > to) {
        int v = trail[--tlen];
        for (int t = 0; t < vdeg[v]; t++) {
            int e = veq[v][t]; ll c = vco[v][t];
            if (c > 0) mx[e] += c; else mn[e] += c;
            if (val[v]) cur[e] -= c;
        }
        val[v] = -1;
    }
}
static void clearq(void) { while (qh != qt) { inq[queue[qh]] = 0; qh = (qh + 1) % (ne + 1); } }
static int propagate(void) {
    while (qh != qt) {
        int e = queue[qh]; qh = (qh + 1) % (ne + 1); inq[e] = 0;
        if (cur[e] + mn[e] > eb[e] || cur[e] + mx[e] < eb[e]) { clearq(); return 0; }
        for (int t = 0; t < ek[e]; t++) {
            int v = evar[e][t]; if (val[v] >= 0) continue;
            ll c = ecoef[e][t]; int force = -1;
            if (c > 0) {
                if (cur[e] + mn[e] + c > eb[e]) force = 0;
                else if (cur[e] + mx[e] - c < eb[e]) force = 1;
            } else {
                if (cur[e] + mx[e] + c < eb[e]) force = 0;
                else if (cur[e] + mn[e] - c > eb[e]) force = 1;
            }
            if (force >= 0) { if (!assign(v, force)) { clearq(); return 0; } }
        }
    }
    return 1;
}
static void dfs(void) {
    nodes++;
    int mark = tlen;
    if (!propagate()) { undo(mark); return; }
    int best = -1, bf = 1 << 30;
    for (int e = 0; e < ne; e++) {
        int f = 0; for (int t = 0; t < ek[e]; t++) if (val[evar[e][t]] < 0 && isbr[evar[e][t]]) f++;
        if (f > 0 && f < bf) { bf = f; best = e; }
    }
    if (best < 0) {
        for (int e = 0; e < ne; e++) if (cur[e] != eb[e]) { fprintf(stderr, "leaf check failed\n"); exit(3); }
        for (int v = 0; v < nv; v++) if (val[v] < 0) { fprintf(stderr, "free var unconstrained\n"); exit(2); }
        count++;
        int first = 1;
        for (int v = 0; v < nv; v++) if (val[v] == 1) { printf(first ? "%d" : " %d", v); first = 0; }
        printf("\n");
        undo(mark); return;
    }
    int v = -1; for (int t = 0; t < ek[best]; t++) if (val[evar[best][t]] < 0 && isbr[evar[best][t]]) { v = evar[best][t]; break; }
    for (int x = 1; x >= 0; x--) {
        int m2 = tlen;
        if (assign(v, x)) dfs(); else clearq();
        undo(m2);
    }
    undo(mark);
}
int main(void) {
    if (scanf("%d %d", &nv, &ne) != 2) return 1;
    eb = malloc(ne * sizeof(ll)); ek = malloc(ne * sizeof(int));
    evar = malloc(ne * sizeof(int *)); ecoef = malloc(ne * sizeof(ll *));
    vdeg = calloc(nv, sizeof(int));
    for (int e = 0; e < ne; e++) {
        if (scanf("%lld %d", &eb[e], &ek[e]) != 2) return 1;
        evar[e] = malloc((ek[e] + 1) * sizeof(int)); ecoef[e] = malloc((ek[e] + 1) * sizeof(ll));
        for (int t = 0; t < ek[e]; t++) { if (scanf("%d %lld", &evar[e][t], &ecoef[e][t]) != 2) return 1; vdeg[evar[e][t]]++; }
    }
    isbr = malloc(nv * sizeof(int)); { int nb; if (scanf("%d", &nb) == 1 && nb > 0) { for (int v = 0; v < nv; v++) isbr[v] = 0; for (int i = 0; i < nb; i++) { int v; if (scanf("%d", &v) != 1) return 1; isbr[v] = 1; } } else { for (int v = 0; v < nv; v++) isbr[v] = 1; } }
    veq = malloc(nv * sizeof(int *)); vco = malloc(nv * sizeof(ll *));
    int *fill = calloc(nv, sizeof(int));
    for (int v = 0; v < nv; v++) { veq[v] = malloc((vdeg[v] + 1) * sizeof(int)); vco[v] = malloc((vdeg[v] + 1) * sizeof(ll)); }
    for (int e = 0; e < ne; e++) for (int t = 0; t < ek[e]; t++) { int v = evar[e][t]; veq[v][fill[v]] = e; vco[v][fill[v]] = ecoef[e][t]; fill[v]++; }
    val = malloc(nv * sizeof(int)); for (int v = 0; v < nv; v++) val[v] = -1;
    cur = calloc(ne, sizeof(ll)); mn = calloc(ne, sizeof(ll)); mx = calloc(ne, sizeof(ll));
    for (int e = 0; e < ne; e++) for (int t = 0; t < ek[e]; t++) { if (ecoef[e][t] > 0) mx[e] += ecoef[e][t]; else mn[e] += ecoef[e][t]; }
    trail = malloc((nv + 1) * sizeof(int)); tlen = 0;
    inq = calloc(ne, sizeof(int)); queue = malloc((ne + 1) * sizeof(int)); qh = qt = 0;
    for (int e = 0; e < ne; e++) push(e);
    dfs();
    printf("COUNT %lld NODES %lld\n", count, nodes);
    return 0;
}
