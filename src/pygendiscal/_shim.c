/*
 * See _shim.h. This file includes GenDisCal's genosig.c verbatim: that is the
 * only way to reach ``struct genosig_t`` without patching the vendored code.
 * genosig.c must therefore NOT be compiled a second time on its own.
 */
#include "genosig.c"

#include "_shim.h"

/* keep the public constants in step with the private ones of genosig.c */
#define PGD_STATIC_ASSERT(cond, name) typedef char pgd_assert_##name[(cond) ? 1 : -1]
PGD_STATIC_ASSERT(PGD_SIGTYPE_I32 == _SIGTYPE_I32, sigtype_i32);
PGD_STATIC_ASSERT(PGD_SIGTYPE_I64 == _SIGTYPE_I64, sigtype_i64);
PGD_STATIC_ASSERT(PGD_SIGTYPE_DBL == _SIGTYPE_DBL, sigtype_dbl);
PGD_STATIC_ASSERT(PGD_SIGTYPE_SZT == _SIGTYPE_SZT, sigtype_szt);
PGD_STATIC_ASSERT(PGD_SIGTYPE_MUXED == _SIGTYPE_MUXED, sigtype_muxed);
PGD_STATIC_ASSERT(PGD_SIGNAME_COUNTS == _SIGNAME_COUNTS, signame_counts);
PGD_STATIC_ASSERT(PGD_SIGNAME_FREQPROF == _SIGNAME_FREQPROF, signame_freqprof);
PGD_STATIC_ASSERT(PGD_SIGNAME_MMZ == _SIGNAME_MMZ, signame_mmz);
PGD_STATIC_ASSERT(PGD_SIGNAME_KARLIN == _SIGNAME_KARLIN, signame_karlin);
PGD_STATIC_ASSERT(PGD_SIGNAME_HASHLIST == _SIGNAME_HASHLIST, signame_hashlist);
PGD_STATIC_ASSERT(PGD_SIGNAME_MUXED == _SIGNAME_MUXED, signame_muxed);
PGD_STATIC_ASSERT(PGD_SIGNAME_GC == _SIGNAME_GC, signame_gc);
PGD_STATIC_ASSERT(PGD_SIGNAME_GENOMELEN == _SIGNAME_GENOMELEN, signame_genomelen);
PGD_STATIC_ASSERT(PGD_SIGNAME_KARLINL == _SIGNAME_KARLINL, signame_karlinl);

/*
 * The tail of get_signatures() in GenDisCal.c: optional windowing, the basis
 * function, then dropping the genome. For minhash the command line program
 * passes the k-mer length as the window and the number of hashes (always
 * 3000) as the basis argument, so the same is done here.
 */
static genosig_t* pgd_apply_basis(genosig_t* sig, int basis, size_t k) {
    static const genosig_bf functions[PGD_BASIS_MAX] = {
        genosig_GC, genosig_kmerfreq, genosig_karlinsig, genosig_karlinsigL,
        genosig_mmz, genosig_mmz_inf, genosig_length, genosig_minhash
    };
    size_t window = 0;
    size_t basis_arg = k;
    if (basis < 0 || basis >= PGD_BASIS_MAX) {
        genosig_free(sig);
        return NULL;
    }
    if (basis == PGD_BASIS_MINHASH) {
        window = k;
        basis_arg = 3000; /* the signature length GenDisCal hard-codes for minhash */
    }
    if (window > 0) sig = genosig_makewindows(sig, window, 1);
    sig = functions[basis](sig, basis_arg);
    genosig_cleargenomedata(sig);
    return sig;
}

static int pgd_set_name(genosig_t* sig, const char* name);

/* whether any contig holds k bases in a row other than N */
static int pgd_has_kmer(nucseq** contigs, size_t n, size_t k) {
    size_t i, j, run;
    for (i = 0; i < n; i++) {
        run = 0;
        for (j = 0; j < contigs[i]->len; j++) {
            if (contigs[i]->seq[j] == nucN) run = 0;
            else if (++run >= k) return 1;
        }
    }
    return 0;
}

int pgd_is_undefined(const genosig_t* sig) {
    const double* values;
    size_t i;
    if (!sig->sigdata || sig->sigtype != _SIGTYPE_DBL) return 0;
    values = (const double*)sig->sigdata;
    for (i = 0; i < sig->siglen; i++) {
        if (!isfinite(values[i])) return 1;
    }
    return 0;
}

genosig_t* pgd_from_sequences(const char* const* seqs, const size_t* lens, size_t n,
                              size_t minlen, int single_strand, int basis, size_t k,
                              const char* name, size_t* n_kept, size_t* n_invalid,
                              int* no_kmer) {
    nucseq** contigs;
    genosig_t* sig;
    size_t i, kept, invalid;
    int empty;

    /* same shape as the array nucseq_array_from_fasta returns */
    contigs = (nucseq**)calloc(n + 1, sizeof(nucseq*));
    if (!contigs) return NULL;
    kept = invalid = 0;
    for (i = 0; i < n; i++) {
        /* the FASTA reader never yields an empty sequence, whatever minlen is */
        if (lens[i] < minlen || lens[i] == 0) continue;
        contigs[kept] = (nucseq*)calloc(1, sizeof(nucseq));
        if (!contigs[kept]) {
            while (kept > 0) {
                kept--;
                clear_nucseq(contigs[kept]);
                free(contigs[kept]);
            }
            free(contigs);
            return NULL;
        }
        /* a rejected sequence stays in the array as an empty contig */
        if (nucseq_from_string(contigs[kept], (char*)seqs[i]) == 0) invalid++;
        kept++;
    }
    if (n_kept) *n_kept = kept;
    if (n_invalid) *n_invalid = invalid;

    empty = 0;
    if (basis != PGD_BASIS_GC && basis != PGD_BASIS_LEN && k > 0)
        empty = pgd_has_kmer(contigs, kept, k) ? 0 : PGD_NO_KMER;

    sig = genosig_fullgenome(contigs, kept, single_strand, COPYLVL_INTEGRATE);
    sig = pgd_apply_basis(sig, basis, k);
    /* one k-mer in 44 is sampled, so a short sequence may yield no hash */
    if (sig && sig->sigdata && sig->signame == _SIGNAME_HASHLIST
        && minhash_count((int64_t*)sig->sigdata, sig->siglen) <= 1 && !empty) empty = PGD_NO_HASH;
    if (no_kmer) *no_kmer = empty;
    if (sig && name && pgd_set_name(sig, name)) {
        genosig_free(sig);
        return NULL;
    }
    return sig;
}

genosig_t* pgd_from_raw(int signame, int sigtype, size_t siglen, const void* data,
                        size_t nbytes, const char* name) {
    genosig_t* sig;
    sig = genosig_alloc();
    if (!sig) return NULL;
    sig->sigdata = malloc(nbytes > 0 ? nbytes : 1);
    if (!sig->sigdata) {
        genosig_free(sig);
        return NULL;
    }
    if (nbytes > 0) memcpy(sig->sigdata, data, nbytes);
    sig->sigsize = nbytes;
    sig->siglen = siglen;
    sig->sigtype = (int16_t)sigtype;
    sig->signame = (int16_t)signame;
    sig->weight = 1.0;
    if (name && pgd_set_name(sig, name)) {
        genosig_free(sig);
        return NULL;
    }
    return sig;
}

void pgd_free(genosig_t* sig) { genosig_free(sig); }

int pgd_signame(const genosig_t* sig) { return sig->signame; }
int pgd_sigtype(const genosig_t* sig) { return sig->sigtype; }
size_t pgd_siglen(const genosig_t* sig) { return sig->siglen; }
size_t pgd_sigsize(const genosig_t* sig) { return sig->sigsize; }
const void* pgd_data(const genosig_t* sig) { return sig->sigdata; }
const char* pgd_name(const genosig_t* sig) { return sig->name; }

static int pgd_set_name(genosig_t* sig, const char* name) {
    char* copy;
    size_t len;
    copy = NULL;
    if (name) {
        len = strlen(name);
        copy = (char*)malloc(len + 1);
        if (!copy) return 1;
        memcpy(copy, name, len + 1);
    }
    if (sig->name && sig->allocatedname) free(sig->name);
    sig->name = copy;
    sig->allocatedname = (copy != NULL);
    return 0;
}

char* pgd_asbin(genosig_t* sig, size_t* outsize) { return genosig_asbin(sig, outsize); }
void pgd_free_buffer(void* buffer) { free(buffer); }

int pgd_check(int method, const genosig_t* a, const genosig_t* b) {
    if (method < 0 || method >= PGD_METHOD_MAX) return PGD_ERR_METHOD;
    if (!a->sigdata || !b->sigdata || a->siglen == 0 || b->siglen == 0) return PGD_ERR_EMPTY;
    if (a->sigtype != b->sigtype || a->signame != b->signame) return PGD_ERR_KIND;
    if (method == PGD_METHOD_APPROXANI || method == PGD_METHOD_APPROXANI_BINOMIAL) {
        /* sorted hash lists: the lengths are allowed to differ */
        if (a->sigtype != _SIGTYPE_I64 || a->signame != _SIGNAME_HASHLIST) return PGD_ERR_METHOD;
        /* element 0 is the number of sampled k-mers; a genome too short to
           yield a single hash leaves only padding behind it */
        if (minhash_count((int64_t*)a->sigdata, a->siglen) <= 1) return PGD_ERR_EMPTY;
        if (minhash_count((int64_t*)b->sigdata, b->siglen) <= 1) return PGD_ERR_EMPTY;
        return PGD_OK;
    }
    if (a->sigtype != _SIGTYPE_DBL) return PGD_ERR_METHOD;
    if (method == PGD_METHOD_PASITL && a->signame != _SIGNAME_KARLINL) return PGD_ERR_METHOD;
    if (a->siglen != b->siglen) return PGD_ERR_LENGTH;
    /* a correlation needs values that vary: for a single value (GC) the
       result is 0/0, or whatever rounding makes of it */
    if ((method == PGD_METHOD_PEARSON || method == PGD_METHOD_SPEARMAN) && a->siglen < 2)
        return PGD_ERR_METHOD;
    return PGD_OK;
}

/* the function set_method_function() in GenDisCal.c would pick */
static genosig_df pgd_method_function(int method, int common_format) {
    switch (method) {
        case PGD_METHOD_MANHATTAN: return genodist_manhattan;
        case PGD_METHOD_EUCLID: return genodist_euclidian;
        case PGD_METHOD_PASIT: return genodist_satman;
        case PGD_METHOD_PASITL: return genodist_PaSiTL;
        case PGD_METHOD_SATEUCL: return genodist_sateucl;
        case PGD_METHOD_PEARSON: return common_format ? genodist_pearscorr_unbound : genodist_pearscorr;
        case PGD_METHOD_SPEARMAN: return common_format ? genodist_rankcorr_unbound : genodist_rankcorr;
        case PGD_METHOD_APPROXANI: return common_format ? genodist_approxANI_unbound : genodist_approxANI;
        case PGD_METHOD_APPROXANI_BINOMIAL:
            return common_format ? genodist_approxANI_binomial_unbound : genodist_approxANI_binomial;
        default: return NULL;
    }
}

double pgd_distance(int method, int common_format, genosig_t* a, genosig_t* b, double param) {
    genosig_df function;
    any_t arg;
    function = pgd_method_function(method, common_format);
    if (!function) return -1.0;
    memset(&arg, 0, sizeof(arg));
    arg.d = param;
    return function(a, b, arg);
}

void pgd_distance_pairs(int method, int common_format, genosig_t** as, genosig_t** bs,
                        size_t n, size_t stride, double param, double* out) {
    genosig_df function;
    any_t arg;
    size_t i;
    function = pgd_method_function(method, common_format);
    memset(&arg, 0, sizeof(arg));
    arg.d = param;
    for (i = 0; i < n; i += stride) {
        if (!function) out[i] = -1.0;
        else out[i] = function(as[i], bs[i], arg);
    }
}

void pgd_distance_many(int method, int common_format, genosig_t* a, genosig_t** others,
                       size_t n, double param, double* out) {
    genosig_df function;
    any_t arg;
    size_t i;
    function = pgd_method_function(method, common_format);
    memset(&arg, 0, sizeof(arg));
    arg.d = param;
    for (i = 0; i < n; i++) {
        if (!function) out[i] = -1.0;
        else out[i] = function(a, others[i], arg);
    }
}
