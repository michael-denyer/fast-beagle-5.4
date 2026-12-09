/*
 * Bounds tests for imp_ibs.c code_step() seq_map overflow and index checks.
 */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "imp/imp_ibs.c"

typedef struct {
    const imp_data *id;
    int start, end;
    int *seq;
} code_step_call;

static void call_code_step(void *arg) {
    const code_step_call *c = arg;
    code_step(c->id, c->start, c->end, c->seq);
}

static void test_code_step_overflow(void) {
    /* 50,000 distinct target haplotypes in cluster 0 produce seq_cnt = 50,001.
     * Cluster 1 has n_seq = 50,000, so seq_cnt * n_alleles = 2,500,050,000 > INT32_MAX,
     * which previously wrapped negative in signed 32-bit int under -fwrapv. */
    int n_targ = 50000;
    int *t0 = util_malloc((size_t)n_targ * sizeof *t0);
    int *t1 = util_malloc((size_t)n_targ * sizeof *t1);
    for (int h = 0; h < n_targ; ++h) {
        t0[h] = h;
        t1[h] = 0;
    }
    hap_seq_map maps[2] = {
        {.group = NULL, .ref_seq = NULL, .targ_seq = t0, .n_seq = n_targ},
        {.group = NULL, .ref_seq = NULL, .targ_seq = t1, .n_seq = n_targ},
    };
    imp_data id = {0};
    id.n_ref_haps = 0;
    id.n_targ_haps = n_targ;
    id.n_haps = n_targ;
    id.n_clusters = 2;
    id.hap_to_seq = maps;
    int *seq = util_malloc((size_t)n_targ * sizeof *seq);
    code_step_call call = {&id, 0, 2, seq};
    char *err = util_try(call_code_step, &call);
    assert(err != NULL && strstr(err, "seq_map size overflow (50001 * 50000)") != NULL);
    free(err);
    free(seq);
    free(t0);
    free(t1);
    puts("PASS imp_ibs code_step rejects seq_map size overflow > INT32_MAX");
}

static void test_code_step_oob_and_valid(void) {
    int ref0[2] = {0, 1}, targ0[2] = {1, 0};
    int ref1[2] = {0, 1}, targ1[2] = {0, 1};
    hap_seq_map maps[2] = {
        {.group = NULL, .ref_seq = ref0, .targ_seq = targ0, .n_seq = 2},
        {.group = NULL, .ref_seq = ref1, .targ_seq = targ1, .n_seq = 2},
    };
    imp_data id = {0};
    id.n_ref_haps = 2;
    id.n_targ_haps = 2;
    id.n_haps = 4;
    id.n_clusters = 2;
    id.hap_to_seq = maps;
    int seq[4];
    int n_seq = code_step(&id, 0, 2, seq);
    /* targ haps: (1,0)->1, (0,1)->2. ref haps: (0,0)->0, (1,1)->0. */
    assert(n_seq == 3);
    assert(seq[0] == 0 && seq[1] == 0 && seq[2] == 1 && seq[3] == 2);
    puts("PASS imp_ibs code_step valid numbering");

    targ0[0] = 2; /* >= n_seq (2) */
    code_step_call call = {&id, 0, 1, seq};
    char *err = util_try(call_code_step, &call);
    assert(err != NULL && strstr(err, "sequence index out of bounds") != NULL);
    free(err);
    puts("PASS imp_ibs code_step rejects out-of-bounds sequence index");
}

int main(void) {
    test_code_step_overflow();
    test_code_step_oob_and_valid();
    return 0;
}
