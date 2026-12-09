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

static void test_valid_partition(void) {
    /* 3 alleles, 4 diploid samples: S0=0/2, S1=2/0 (het match), S2=-1/1 (missing -> joins all), S3=1/1 (hom). */
    int h0[1] = {0}, h1[1] = {2};
    int h2[1] = {2}, h3[1] = {0};
    int h4[1] = {-1}, h5[1] = {1};
    int h6[1] = {1}, h7[1] = {1};
    const int *ov[8] = {h0, h1, h2, h3, h4, h5, h6, h7};
    gt_rec rec = {0};
    rec.marker.n_alleles = 3;
    rec.n_haps = 8;
    gt_rec *targs[1] = {&rec};
    window w = {0};
    w.targ = targs;
    int s1_to_2[1] = {0};
    fixed_phase_data fpd = {0};
    fpd.win = &w;
    fpd.overlap = 1;
    fpd.overlap_alleles = ov;
    fpd.stage1_to2 = s1_to_2;
    stage1_gt gt = {&fpd, 1, 4};
    int samples[4] = {0, 1, 2, 3};
    samp_clust parent = {samples, 4, true};
    clust_list out = {0};
    partition(&gt, &parent, 0, &out);
    /* Expect 2 clusters: (1,1) hom with {S2, S3} and (0,2) het with {S0, S1, S2}. */
    assert(out.n == 2);
    assert(out.v[0].n == 2 && out.v[0].is_hom && out.v[0].samples[0] == 2 && out.v[0].samples[1] == 3);
    assert(out.v[1].n == 3 && !out.v[1].is_hom && out.v[1].samples[0] == 0 && out.v[1].samples[1] == 1 && out.v[1].samples[2] == 2);
    for (int i = 0; i < out.n; ++i) free(out.v[i].samples);
    free(out.v);
    puts("PASS ibs2 partition valid 3-allele case");
}

int main(void) {
    int h0[1] = {0}, h1[1] = {0}, h2[1] = {4}, h3[1] = {0};
    const int *ok_ov[2] = {h0, h1};
    const int *oob_ov[2] = {h2, h3};
    check_reject("ibs2 rejects n_al = 65536 (32-bit overflow)", 65536, ok_ov, 1, "too many alleles (65536)");
    check_reject("ibs2 rejects n_al = 0", 0, ok_ov, 1, "invalid allele count 0");
    check_reject("ibs2 rejects out-of-bounds allele", 3, oob_ov, 1, "allele index out of bounds");
    test_valid_partition();
    return 0;
}
