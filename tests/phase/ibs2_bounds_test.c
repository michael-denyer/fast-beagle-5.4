/*
 * Bounds tests for ibs2.c partition() and genotype_index().
 */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "phase/ibs2.c"

typedef struct {
    const stage1_gt *gt;
    const samp_clust *parent;
    clust_list *out;
} part_call;

static void call_partition(void *arg) {
    const part_call *c = arg;
    partition(c->gt, c->parent, 0, c->out);
}

static void check_reject(const char *name, int n_al, const int *const *ov_alleles, int n_samples, const char *want) {
    gt_rec rec = {0};
    rec.marker.n_alleles = n_al;
    rec.n_haps = n_samples * 2;
    gt_rec *targs[1] = {&rec};
    window w = {0};
    w.targ = targs;
    int s1_to_2[1] = {0};
    fixed_phase_data fpd = {0};
    fpd.win = &w;
    fpd.overlap = 1;
    fpd.overlap_alleles = ov_alleles;
    fpd.stage1_to2 = s1_to_2;
    stage1_gt gt = {&fpd, 1, n_samples};
    int samples[4] = {0, 1, 2, 3};
    samp_clust parent = {samples, n_samples, true};
    clust_list out = {0};
    part_call c = {&gt, &parent, &out};
    char *err = util_try(call_partition, &c);
    assert(err != NULL && strstr(err, want) != NULL);
    free(err);
    printf("PASS %s\n", name);
}

static void free_clust_list(clust_list *l) {
    for (int i = 0; i < l->n; ++i) free(l->v[i].samples);
    free(l->v);
}

static void run_partition_case(int n_al, const int *const *ov, int n_samples, bool parent_is_hom, clust_list *out) {
    gt_rec rec = {0};
    rec.marker.n_alleles = n_al;
    rec.n_haps = n_samples * 2;
    gt_rec *targs[1] = {&rec};
    window w = {0};
    w.targ = targs;
    int s1_to_2[1] = {0};
    fixed_phase_data fpd = {0};
    fpd.win = &w;
    fpd.overlap = 1;
    fpd.overlap_alleles = ov;
    fpd.stage1_to2 = s1_to_2;
    stage1_gt gt = {&fpd, 1, n_samples};
    int *samples = util_malloc((size_t)(n_samples > 0 ? n_samples : 1) * sizeof *samples);
    for (int s = 0; s < n_samples; ++s) samples[s] = s;
    samp_clust parent = {samples, n_samples, parent_is_hom};
    *out = (clust_list){0};
    partition(&gt, &parent, 0, out);
    free(samples);
}

static void test_valid_partition(void) {
    /* 3 alleles, 4 diploid samples: S0=0/2, S1=2/0 (het match), S2=-1/1 (missing -> joins all), S3=1/1 (hom). */
    int h0[1] = {0}, h1[1] = {2};
    int h2[1] = {2}, h3[1] = {0};
    int h4[1] = {-1}, h5[1] = {1};
    int h6[1] = {1}, h7[1] = {1};
    const int *ov[8] = {h0, h1, h2, h3, h4, h5, h6, h7};
    clust_list out;
    run_partition_case(3, ov, 4, true, &out);
    /* Expect 2 clusters: (1,1) hom with {S2, S3} and (0,2) het with {S0, S1, S2}. */
    assert(out.n == 2);
    assert(out.v[0].n == 2 && out.v[0].is_hom && out.v[0].samples[0] == 2 && out.v[0].samples[1] == 3);
    assert(out.v[1].n == 3 && !out.v[1].is_hom && out.v[1].samples[0] == 0 && out.v[1].samples[1] == 1 && out.v[1].samples[2] == 2);
    free_clust_list(&out);
    puts("PASS ibs2 partition valid 3-allele case");
}

static void test_large_n_alleles_sparse(void) {
    /* n_al = 65535 with only 2 observed alleles (0 and 65534) must use tiny memory
     * and emit groups in exact genotype-index order: (0,0) < (0,65534) < (65534,65534). */
    int h0[1] = {65534}, h1[1] = {65534};  /* S0: 65534/65534 (hom) */
    int h2[1] = {0},     h3[1] = {65534};  /* S1: 0/65534 (het) */
    int h4[1] = {-1},    h5[1] = {0};      /* S2: missing -> joins all */
    int h6[1] = {0},     h7[1] = {0};      /* S3: 0/0 (hom) */
    int h8[1] = {65534}, h9[1] = {0};      /* S4: 65534/0 (het) */
    int h10[1] = {65534}, h11[1] = {65534}; /* S5: 65534/65534 (hom) */
    const int *ov[12] = {h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11};
    clust_list out;
    run_partition_case(65535, ov, 6, true, &out);
    assert(out.n == 3);
    /* (0,0): {S2, S3}, hom */
    assert(out.v[0].n == 2 && out.v[0].is_hom && out.v[0].samples[0] == 2 && out.v[0].samples[1] == 3);
    /* (0,65534): {S1, S2, S4}, het */
    assert(out.v[1].n == 3 && !out.v[1].is_hom && out.v[1].samples[0] == 1 && out.v[1].samples[1] == 2 && out.v[1].samples[2] == 4);
    /* (65534,65534): {S0, S2, S5}, hom */
    assert(out.v[2].n == 3 && out.v[2].is_hom && out.v[2].samples[0] == 0 && out.v[2].samples[1] == 2 && out.v[2].samples[2] == 5);
    free_clust_list(&out);
    puts("PASS ibs2 partition n_al=65535 sparse observed genotypes");
}

static void test_multiallele_order_and_missing(void) {
    /* 4 alleles, 8 samples in scrambled genotype-index order without missing genotypes:
     * S0=2/3 (g=8), S1=0/1 (g=1), S2=1/1 (g=2, singleton), S3=0/2 (g=3, singleton),
     * S4=3/2 (g=8), S5=0/0 (g=0), S6=1/0 (g=1), S7=0/0 (g=0). */
    int h0[1] = {2}, h1[1] = {3};
    int h2[1] = {0}, h3[1] = {1};
    int h4[1] = {1}, h5[1] = {1};
    int h6[1] = {0}, h7[1] = {2};
    int h8[1] = {3}, h9[1] = {2};
    int h10[1] = {0}, h11[1] = {0};
    int h12[1] = {1}, h13[1] = {0};
    int h14[1] = {0}, h15[1] = {0};
    const int *ov[16] = {h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15};
    clust_list out;
    run_partition_case(4, ov, 8, true, &out);
    assert(out.n == 3);
    assert(out.v[0].n == 2 && out.v[0].is_hom && out.v[0].samples[0] == 5 && out.v[0].samples[1] == 7);
    assert(out.v[1].n == 2 && !out.v[1].is_hom && out.v[1].samples[0] == 1 && out.v[1].samples[1] == 6);
    assert(out.v[2].n == 2 && !out.v[2].is_hom && out.v[2].samples[0] == 0 && out.v[2].samples[1] == 4);
    free_clust_list(&out);

    /* parent->is_hom == false must keep child clusters non-homozygous. */
    run_partition_case(4, ov, 8, false, &out);
    assert(out.n == 3 && !out.v[0].is_hom && !out.v[1].is_hom && !out.v[2].is_hom);
    free_clust_list(&out);

    /* All missing genotypes produce zero clusters. */
    int m0[1] = {-1}, m1[1] = {-1}, m2[1] = {0}, m3[1] = {-1};
    const int *all_miss[4] = {m0, m1, m2, m3};
    run_partition_case(65535, all_miss, 2, true, &out);
    assert(out.n == 0);
    free_clust_list(&out);
    puts("PASS ibs2 partition multi-allele order, is_hom propagation, and all-missing");
}

static void ref_dense_partition(int n_al, const int *const *ov, const samp_clust *parent, clust_list *out) {
    size_t n_gt = ((size_t)n_al * ((size_t)n_al + 1)) >> 1;
    int_list *lists = util_malloc(n_gt * sizeof *lists);
    bool *created = util_malloc(n_gt * sizeof *created);
    for (size_t k = 0; k < n_gt; ++k) {
        lists[k] = (int_list){0};
        created[k] = false;
    }
    int_list missing = {0};
    for (int j = 0; j < parent->n; ++j) {
        int s = parent->samples[j];
        int a1 = ov[s << 1][0], a2 = ov[(s << 1) | 1][0];
        if (a1 < 0 || a2 < 0) {
            int_list_add(&missing, s);
            for (size_t k = 0; k < n_gt; ++k) {
                if (created[k]) int_list_add(&lists[k], s);
            }
        } else {
            size_t hi = (size_t)(a1 <= a2 ? a2 : a1);
            size_t lo = (size_t)(a1 <= a2 ? a1 : a2);
            size_t g = ((hi * (hi + 1)) >> 1) + lo;
            if (!created[g]) {
                created[g] = true;
                for (int i = 0; i < missing.n; ++i) int_list_add(&lists[g], missing.v[i]);
            }
            int_list_add(&lists[g], s);
        }
    }
    for (size_t k = 0; k < n_gt; ++k) {
        if (created[k] && lists[k].n > 1) {
            bool is_hom_gt = false;
            for (size_t a = 0; a < (size_t)n_al; ++a) is_hom_gt |= k == (((a * (a + 1)) >> 1) + a);
            clust_list_add(out, (samp_clust){lists[k].v, lists[k].n, parent->is_hom && is_hom_gt});
        } else {
            free(lists[k].v);
        }
    }
    free(missing.v);
    free(created);
    free(lists);
}

static void test_matches_dense_reference(void) {
    uint32_t rng = 0x51a7beefu;
    for (int trial = 0; trial < 200; ++trial) {
        rng = rng * 1664525u + 1013904223u;
        int n_al = 1 + (int)(rng % 10u);
        rng = rng * 1664525u + 1013904223u;
        int n_samples = (int)(rng % 17u);
        bool parent_is_hom = (trial & 1) == 0;
        int haps[32];
        const int *ov[32];
        for (int h = 0; h < n_samples * 2; ++h) {
            rng = rng * 1664525u + 1013904223u;
            haps[h] = (rng % 5u == 0u) ? -1 : (int)((rng >> 4) % (uint32_t)n_al);
            ov[h] = &haps[h];
        }
        int samples[16];
        for (int s = 0; s < n_samples; ++s) samples[s] = s;
        samp_clust parent = {samples, n_samples, parent_is_hom};
        clust_list got = {0}, want = {0};
        run_partition_case(n_al, ov, n_samples, parent_is_hom, &got);
        ref_dense_partition(n_al, ov, &parent, &want);
        assert(got.n == want.n);
        for (int c = 0; c < got.n; ++c) {
            assert(got.v[c].n == want.v[c].n);
            assert(got.v[c].is_hom == want.v[c].is_hom);
            assert(memcmp(got.v[c].samples, want.v[c].samples, (size_t)got.v[c].n * sizeof(int)) == 0);
        }
        free_clust_list(&got);
        free_clust_list(&want);
    }
    puts("PASS ibs2 sparse partition matches dense reference across 200 multi-allele trials");
}

int main(void) {
    int h0[1] = {0}, h1[1] = {0}, h2[1] = {4}, h3[1] = {0};
    const int *ok_ov[2] = {h0, h1};
    const int *oob_ov[2] = {h2, h3};
    check_reject("ibs2 rejects n_al = 65536 (32-bit overflow)", 65536, ok_ov, 1, "too many alleles (65536)");
    check_reject("ibs2 rejects n_al = 0", 0, ok_ov, 1, "invalid allele count 0");
    check_reject("ibs2 rejects out-of-bounds allele", 3, oob_ov, 1, "allele index out of bounds");
    test_valid_partition();
    test_large_n_alleles_sparse();
    test_multiallele_order_and_missing();
    test_matches_dense_reference();
    return 0;
}
