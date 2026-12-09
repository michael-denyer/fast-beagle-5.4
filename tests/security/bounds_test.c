/*
 * Security regression tests for bref3_it, pbwt updaters, and vcf_index bounds.
 * Interposes malloc/realloc inside blbutil/utilities.c to assert allocation
 * request bounds even on overcommitting allocators; production needs no hook.
 */
#ifndef __APPLE__
#define _POSIX_C_SOURCE 200809L
#endif
#include <assert.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "blbutil/utilities.h"

static size_t max_alloc_req;
static size_t total_alloc_req;

static void reset_alloc_stats(void) {
    max_alloc_req = 0;
    total_alloc_req = 0;
}

static void *track_malloc(size_t size) {
    if (size > max_alloc_req) max_alloc_req = size;
    total_alloc_req += size;
    return malloc(size);
}

static void *track_realloc(void *p, size_t size) {
    if (size > max_alloc_req) max_alloc_req = size;
    total_alloc_req += size;
    return realloc(p, size);
}

#define malloc track_malloc
#define realloc track_realloc
#include "blbutil/utilities.c"
#undef malloc
#undef realloc

#include "beagleutil/pbwt_div_updater.h"
#include "beagleutil/pbwt_updater.h"
#include "bref/bref3_it.h"
#include "main/vcf_index.h"
#include "vcf/ref_gt_rec.h"

static void put_be32(FILE *f, uint32_t v) {
    uint8_t b[4] = {(uint8_t)(v >> 24), (uint8_t)(v >> 16), (uint8_t)(v >> 8), (uint8_t)v};
    assert(fwrite(b, 1, 4, f) == 4);
}

static void put_be16(FILE *f, uint16_t v) {
    uint8_t b[2] = {(uint8_t)(v >> 8), (uint8_t)v};
    assert(fwrite(b, 1, 2, f) == 2);
}

static void put_utf(FILE *f, const char *s) {
    size_t n = strlen(s);
    put_be16(f, (uint16_t)n);
    assert(fwrite(s, 1, n, f) == n);
}

static FILE *make_tmp(char *tmpl) {
    int fd = mkstemp(tmpl);
    assert(fd >= 0);
    FILE *f = fdopen(fd, "wb");
    assert(f != NULL);
    return f;
}

static void open_bref3_fn(void *arg) {
    const char *path = arg;
    sample_file_it it = bref3_it_open(path, NULL);
    sample_file_it_close(it);
}

static void test_bref3_zero_samples(void) {
    char path[] = "/tmp/fb_bref3_zero_XXXXXX";
    FILE *f = make_tmp(path);
    put_be32(f, 2055763188u);
    put_utf(f, "test");
    put_be32(f, 0u);
    assert(fclose(f) == 0);
    char *err = util_try(open_bref3_fn, path);
    unlink(path);
    assert(err != NULL && strstr(err, "All samples in the bref3 file have been excluded") != NULL);
    free(err);
    puts("PASS bref3 rejects 0 samples");
}

static void test_bref3_truncated_huge_n_ids(void) {
    char path[] = "/tmp/fb_bref3_nids_XXXXXX";
    FILE *f = make_tmp(path);
    put_be32(f, 2055763188u);
    put_utf(f, "test");
    /* INT_MAX / 4 = 0x1FFFFFFF would have attempted a 4.3 GB upfront malloc. */
    put_be32(f, 0x1fffffffu);
    assert(fclose(f) == 0);
    reset_alloc_stats();
    char *err = util_try(open_bref3_fn, path);
    unlink(path);
    assert(err != NULL && strstr(err, "java.io.EOFException") != NULL);
    assert(max_alloc_req > 0 && max_alloc_req <= 65536);
    assert(total_alloc_req <= 65536);
    free(err);
    puts("PASS bref3 truncated large n_ids hits EOF with bounded allocation (<= 64 KiB)");
}

static void write_bref3_one_sample_allele_header(FILE *f, int snv_code) {
    put_be32(f, 2055763188u);
    put_utf(f, "test");
    put_be32(f, 1u);         /* 1 sample -> 2 haps */
    put_utf(f, "S1");
    put_be32(f, 1u);         /* 1 record in block */
    put_utf(f, "1");         /* chrom */
    put_be16(f, 1u);         /* n_seq = 1 */
    put_be16(f, 0u);         /* hap 0 -> seq 0 */
    put_be16(f, 0u);         /* hap 1 -> seq 0 */
    put_be32(f, 100u);       /* pos */
    assert(fputc(0, f) != EOF);          /* 0 IDs */
    assert(fputc(snv_code, f) != EOF);   /* SNV code: perm 0, (1 + (code & 3)) alleles */
    assert(fputc(1, f) != EOF);          /* ALLELE_CODED */
}

static void test_bref3_allele_record_len_exceeds_n_haps(uint32_t bad_len, const char *label) {
    char path[] = "/tmp/fb_bref3_alen_XXXXXX";
    FILE *f = make_tmp(path);
    write_bref3_one_sample_allele_header(f, 1); /* 2 alleles (A, C) */
    put_be32(f, bad_len);    /* len > n_haps (2) */
    assert(fclose(f) == 0);
    reset_alloc_stats();
    char *err = util_try(open_bref3_fn, path);
    unlink(path);
    assert(err != NULL && strstr(err, "java.lang.IllegalArgumentException: invalid array") != NULL);
    assert(max_alloc_req <= 65536);
    free(err);
    printf("PASS bref3 %s\n", label);
}

static void test_bref3_duplicate_hap_across_alleles(void) {
    /* 3-allele record (A, C, G) with hap 0 assigned to both allele 1 and allele 2. */
    char path[] = "/tmp/fb_bref3_dup_XXXXXX";
    FILE *f = make_tmp(path);
    write_bref3_one_sample_allele_header(f, 2); /* 3 alleles (A, C, G) */
    put_be32(f, 0xffffffffu); /* allele 0: major (NULL) */
    put_be32(f, 1u);          /* allele 1: [0] */
    put_be32(f, 0u);
    put_be32(f, 1u);          /* allele 2: [0] (duplicate across alleles!) */
    put_be32(f, 0u);
    put_be32(f, 0u);          /* end-of-data block */
    assert(fclose(f) == 0);
    char *err = util_try(open_bref3_fn, path);
    unlink(path);
    assert(err != NULL && strstr(err, "java.lang.IllegalArgumentException: invalid array") != NULL);
    free(err);

    /* Valid 3-allele record with distinct haps across allele 1 ([0]) and allele 2 ([1]). */
    char ok_path[] = "/tmp/fb_bref3_ok3_XXXXXX";
    f = make_tmp(ok_path);
    write_bref3_one_sample_allele_header(f, 2); /* 3 alleles (A, C, G) */
    put_be32(f, 0xffffffffu); /* allele 0: major (NULL) */
    put_be32(f, 1u);          /* allele 1: [0] */
    put_be32(f, 0u);
    put_be32(f, 1u);          /* allele 2: [1] */
    put_be32(f, 1u);
    put_be32(f, 0u);          /* end-of-data block */
    assert(fclose(f) == 0);
    sample_file_it it = bref3_it_open(ok_path, NULL);
    ref_gt_rec *rec = sample_file_it_next(it);
    assert(rec != NULL);
    assert(ref_gt_rec_get(rec, 0) == 1 && ref_gt_rec_get(rec, 1) == 2);
    ref_gt_rec_release(rec);
    assert(sample_file_it_next(it) == NULL);
    sample_file_it_close(it);
    unlink(ok_path);
    puts("PASS bref3 rejects duplicate hap across alleles and accepts distinct alleles");
}

typedef struct {
    pbwt_updater *u;
    const int *alleles;
    int n_alleles;
    int *prefix;
} pbwt_call;

static void call_pbwt(void *arg) {
    const pbwt_call *c = arg;
    pbwt_updater_update(c->u, c->alleles, c->n_alleles, c->prefix);
}

typedef struct {
    pbwt_div_updater *u;
    const int *alleles;
    int n_alleles;
    int *prefix;
    int *div;
} pbwt_div_call;

static void call_pbwt_div_fwd(void *arg) {
    const pbwt_div_call *c = arg;
    pbwt_div_updater_fwd(c->u, c->alleles, c->n_alleles, 0, c->prefix, c->div);
}

static void call_pbwt_div_bwd(void *arg) {
    const pbwt_div_call *c = arg;
    pbwt_div_updater_bwd(c->u, c->alleles, c->n_alleles, 1, c->prefix, c->div);
}

static void test_pbwt_negative_allele(void) {
    pbwt_updater u;
    pbwt_updater_init(&u, 2);
    int alleles[2] = {0, -1};
    int prefix[2] = {0, 1};
    pbwt_call c = {&u, alleles, 2, prefix};
    char *err = util_try(call_pbwt, &c);
    assert(err != NULL && strstr(err, "java.lang.IndexOutOfBoundsException: -1") != NULL);
    free(err);
    pbwt_updater_free(&u);

    pbwt_div_updater du;
    pbwt_div_updater_init(&du, 2);
    int div[2] = {0, 0};
    pbwt_div_call dc = {&du, alleles, 2, prefix, div};
    err = util_try(call_pbwt_div_fwd, &dc);
    assert(err != NULL && strstr(err, "java.lang.IndexOutOfBoundsException: -1") != NULL);
    free(err);
    err = util_try(call_pbwt_div_bwd, &dc);
    assert(err != NULL && strstr(err, "java.lang.IndexOutOfBoundsException: -1") != NULL);
    free(err);
    pbwt_div_updater_free(&du);
    puts("PASS pbwt updaters reject negative allele");
}

static void call_vcf_index_write(void *arg) {
    vcf_index *idx = arg;
    vcf_index_write(idx, 10);
}

static void check_short_bgzf(uint16_t bsize, size_t file_len, const char *want_msg) {
    char vcf_path[] = "/tmp/fb_bgzf_short_XXXXXX";
    char tbi_path[] = "/tmp/fb_bgzf_tbi_XXXXXX";
    FILE *f = make_tmp(vcf_path);
    int tfd = mkstemp(tbi_path);
    assert(tfd >= 0);
    close(tfd);
    uint8_t buf[32] = {
        31, 139, 8, 4, 0, 0, 0, 0, 0, 255,
        6, 0, 'B', 'C', 2, 0, (uint8_t)(bsize & 0xff), (uint8_t)(bsize >> 8)
    };
    assert(file_len <= sizeof buf);
    assert(fwrite(buf, 1, file_len, f) == file_len);
    assert(fclose(f) == 0);
    vcf_index *idx = vcf_index_new(vcf_path, tbi_path, 1);
    char *err = util_try(call_vcf_index_write, idx);
    unlink(vcf_path);
    unlink(tbi_path);
    assert(err != NULL && strstr(err, want_msg) != NULL);
    free(err);
}

static void test_vcf_index_short_bgzf_block(void) {
    check_short_bgzf(0, 22, "invalid BGZF block size 1");
    check_short_bgzf(26, 27, "invalid BGZF block size 27");
    puts("PASS vcf_index rejects BGZF block size < 28 (including 27-byte boundary)");
}

int main(void) {
    test_bref3_zero_samples();
    test_bref3_truncated_huge_n_ids();
    test_bref3_allele_record_len_exceeds_n_haps(3u, "rejects allele list len > n_haps");
    test_bref3_allele_record_len_exceeds_n_haps(0x7fffffffu, "rejects huge allele list len before malloc");
    test_bref3_duplicate_hap_across_alleles();
    test_pbwt_negative_allele();
    test_vcf_index_short_bgzf_block();
    return 0;
}
