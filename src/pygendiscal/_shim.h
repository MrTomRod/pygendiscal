/*
 * Thin C layer between the Cython module and the vendored GenDisCal sources.
 *
 * GenDisCal keeps ``struct genosig_t`` private to ``genosig.c`` and keeps the
 * glue that turns files into signatures inside its command line program.
 * ``_shim.c`` includes ``genosig.c`` verbatim, so that it can see the struct,
 * and reproduces that glue step for step, so the vendored sources need no patch.
 */
#ifndef PYGENDISCAL_SHIM_H
#define PYGENDISCAL_SHIM_H

#include <stddef.h>

typedef struct genosig_t genosig_t;

/* signature bases, named after the values of GenDisCal's ``--basis`` */
#define PGD_BASIS_GC        0
#define PGD_BASIS_FREQ      1
#define PGD_BASIS_KARL      2
#define PGD_BASIS_KARLL     3
#define PGD_BASIS_EXP       4
#define PGD_BASIS_MMZINF    5
#define PGD_BASIS_LEN       6
#define PGD_BASIS_MINHASH   7
#define PGD_BASIS_MAX       8

/* distance methods, named after the values of GenDisCal's ``--method`` */
#define PGD_METHOD_MANHATTAN    0
#define PGD_METHOD_EUCLID       1
#define PGD_METHOD_PASIT        2
#define PGD_METHOD_PASITL       3
#define PGD_METHOD_SATEUCL      4
#define PGD_METHOD_PEARSON      5
#define PGD_METHOD_SPEARMAN     6
#define PGD_METHOD_APPROXANI    7
#define PGD_METHOD_APPROXANI_BINOMIAL 8
#define PGD_METHOD_MAX          9

/* values of ``sigtype`` and ``signame`` that the Python layer deals with */
#define PGD_SIGTYPE_I32     2
#define PGD_SIGTYPE_I64     3
#define PGD_SIGTYPE_DBL     4
#define PGD_SIGTYPE_SZT     5
#define PGD_SIGTYPE_MUXED   8

#define PGD_SIGNAME_COUNTS      2
#define PGD_SIGNAME_FREQPROF    3
#define PGD_SIGNAME_MMZ         4
#define PGD_SIGNAME_KARLIN      5
#define PGD_SIGNAME_HASHLIST    7
#define PGD_SIGNAME_MUXED       9
#define PGD_SIGNAME_GC          10
#define PGD_SIGNAME_GENOMELEN   11
#define PGD_SIGNAME_KARLINL     13

/* results of pgd_check */
#define PGD_OK              0
#define PGD_ERR_EMPTY       1
#define PGD_ERR_KIND        2
#define PGD_ERR_LENGTH      3
#define PGD_ERR_METHOD      4

/*
 * Build a signature from sequences held in memory. Each sequence must be
 * NUL-terminated and must not contain other NUL bytes. Sequences shorter than
 * ``minlen`` are dropped, like GenDisCal's ``--filtershort``. ``n_kept``
 * receives the number of sequences that passed the filter and ``n_invalid``
 * how many of those GenDisCal rejected (anything but ACGTUN, either case);
 * rejected sequences count as empty, as they do in GenDisCal.
 * Returns NULL if memory ran out. *no_kmer is PGD_NO_KMER when the basis counts
 * k-mers and the sequences do not contain a single one (k bases in a row other
 * than N), PGD_NO_HASH when they do but none was sampled into a minhash
 * signature, and 0 otherwise.
 */
#define PGD_NO_KMER 1
#define PGD_NO_HASH 2
genosig_t* pgd_from_sequences(const char* const* seqs, const size_t* lens, size_t n,
                              size_t minlen, int single_strand, int basis, size_t k,
                              const char* name, size_t* n_kept, size_t* n_invalid,
                              int* no_kmer);

/* Whether a signature holds values that are not finite. Such a signature comes
 * from a genome too short or too repetitive for its basis, and no distance
 * computed from it means anything. */
int pgd_is_undefined(const genosig_t* sig);

/* Build a signature from its raw values (used for loading and unpickling). */
genosig_t* pgd_from_raw(int signame, int sigtype, size_t siglen, const void* data,
                        size_t nbytes, const char* name);

void pgd_free(genosig_t* sig);

int pgd_signame(const genosig_t* sig);
int pgd_sigtype(const genosig_t* sig);
size_t pgd_siglen(const genosig_t* sig);
size_t pgd_sigsize(const genosig_t* sig);
const void* pgd_data(const genosig_t* sig);
const char* pgd_name(const genosig_t* sig);

/* Serialise like GenDisCal's genosig_asbin; release with pgd_free_buffer. */
char* pgd_asbin(genosig_t* sig, size_t* outsize);
void pgd_free_buffer(void* buffer);

/* Can ``method`` compare these two signatures? Returns one of PGD_OK/PGD_ERR_*. */
int pgd_check(int method, const genosig_t* a, const genosig_t* b);

/*
 * Distance between two signatures, exactly as GenDisCal computes it.
 * ``common_format`` mirrors ``--common_format``, which turns correlations and
 * approxANI into similarities. Call pgd_check first.
 */
double pgd_distance(int method, int common_format, genosig_t* a, genosig_t* b, double param);

/* Distances from ``a`` to each of ``others[0..n)``, written to ``out``. */
void pgd_distance_many(int method, int common_format, genosig_t* a, genosig_t** others,
                       size_t n, double param, double* out);


/* Distances of the pairs ``as[i], bs[i]`` for ``i`` in 0, stride, 2*stride ... below n. */
void pgd_distance_pairs(int method, int common_format, genosig_t** as, genosig_t** bs,
                        size_t n, size_t stride, double param, double* out);

#endif
