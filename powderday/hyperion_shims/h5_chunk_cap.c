/*
 * h5_chunk_cap.c -- cap the size of the HDF5 chunks that hyperion requests.
 *
 * Why this exists
 * ---------------
 * hyperion's Fortran HDF5 layer writes every array as ONE chunk the size of
 * the whole dataset (h5pset_chunk_f(dprop, rank, dims) with dims = the array
 * shape), and HDF5 refuses any chunk of 4 GiB or more.  The frequency-resolved
 * specific energy that powderday needs for the PAH model
 * ('specific_energy_nu', shape [n_nu, n_dust, n_cells]) exceeds that once a
 * model has more than 2^32 / (n_nu * n_dust * 8) cells, where n_nu is the
 * number of frequencies in the dust opacity files and n_dust the number of
 * dust types (one per grain size bin of each grain species, graphite and
 * silicate, when powderday builds the dust from a simulation's grain size
 * distributions).  As an illustration, 201 frequencies and 32 dust types
 * (16 size bins of each species) give a limit of about 83,000 cells.  Above
 * the limit hyperion dies with
 *     "HDF5 returned an error in hdf5_write_k_string"
 * after the radiative transfer has already finished.
 *
 * What it does
 * ------------
 * It is loaded into the hyperion process with LD_PRELOAD (powderday does this
 * when HYPERION_H5_CHUNK_SHIM = True) and replaces exactly one HDF5 call,
 * H5Pset_chunk:
 *   - a request that fits under the cap is passed to HDF5 unchanged, so
 *     models that worked before produce byte-for-byte the same files;
 *   - a request over the cap is rewritten into several smaller chunks by
 *     shrinking the LEADING dimension(s) only.  For specific_energy_nu the
 *     leading dimension on disk is frequency, so each chunk holds a whole
 *     number of frequencies for all dust types and all cells.  powderday's
 *     reader (pah/isrf_decompose.get_u_lambda) walks the file in those same
 *     chunks, so every chunk is decompressed exactly once.
 * The data that hyperion computes and writes are not changed in any way; only
 * the internal layout of the dataset in the file differs, and that layout is
 * invisible to anything reading it (h5py, hyperion's ModelOutput).
 *
 * The element size is not known when H5Pset_chunk is called (the datatype is
 * given later, at H5Dcreate), so the cap is applied assuming 8 bytes per
 * element, the largest type hyperion writes.
 *
 * Environment
 * -----------
 *   PD_H5_CHUNK_CAP_BYTES   cap in bytes (default 1 GiB; must be < 4 GiB).
 *                           Lowering it is only useful for testing.
 *   PD_H5_CHUNK_CAP_VERBOSE if set, report every rewritten request on stderr.
 *
 * Requirements: Linux (LD_PRELOAD), a hyperion binary linked DYNAMICALLY
 * against HDF5 >= 1.10 (64-bit hid_t).  No HDF5 headers are needed to build:
 *     cc -O2 -fPIC -shared h5_chunk_cap.c -o libpd_h5_chunk_cap.so -ldl
 * (powderday.hyperion_shims.build_chunk_cap() does this.)
 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <link.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* HDF5 >= 1.10 ABI, declared here so the HDF5 headers are not required. */
typedef int64_t hid_t;
typedef uint64_t hsize_t;
typedef int herr_t;

#define PD_MAX_RANK 32
#define PD_ELEMENT_BYTES 8ULL
#define PD_DEFAULT_CAP (1ULL << 30) /* 1 GiB */
#define PD_HDF5_LIMIT (1ULL << 32)  /* HDF5: a chunk must be smaller than this */

static unsigned long long pd_cap_bytes(void)
{
    const char *s = getenv("PD_H5_CHUNK_CAP_BYTES");
    unsigned long long cap = PD_DEFAULT_CAP;
    if (s && *s) {
        unsigned long long v = strtoull(s, NULL, 10);
        if (v >= PD_ELEMENT_BYTES && v < PD_HDF5_LIMIT)
            cap = v;
    }
    return cap;
}

typedef herr_t (*set_chunk_fn)(hid_t, int, const hsize_t *);

herr_t H5Pset_chunk(hid_t plist_id, int ndims, const hsize_t *dim);

/* Fallback lookup for processes that loaded HDF5 privately (dlopen without
 * RTLD_GLOBAL, e.g. h5py inside python), where dlsym(RTLD_NEXT) cannot see
 * it: walk the loaded objects and take H5Pset_chunk from the HDF5 library. */
static int pd_find_in_object(struct dl_phdr_info *info, size_t size, void *data)
{
    set_chunk_fn *found = (set_chunk_fn *)data;
    void *handle, *sym;
    (void)size;
    if (!info->dlpi_name || !strstr(info->dlpi_name, "hdf5"))
        return 0;
    handle = dlopen(info->dlpi_name, RTLD_LAZY | RTLD_NOLOAD);
    if (!handle)
        return 0;
    sym = dlsym(handle, "H5Pset_chunk");
    dlclose(handle);
    if (sym && sym != (void *)H5Pset_chunk) {
        *found = (set_chunk_fn)sym;
        return 1; /* stop iterating */
    }
    return 0;
}

static set_chunk_fn pd_real_set_chunk(void)
{
    static set_chunk_fn real = NULL;
    if (!real)
        real = (set_chunk_fn)dlsym(RTLD_NEXT, "H5Pset_chunk"); /* hyperion: HDF5 is a normal dependency */
    if (!real)
        dl_iterate_phdr(pd_find_in_object, &real);
    return real;
}

herr_t H5Pset_chunk(hid_t plist_id, int ndims, const hsize_t *dim)
{
    set_chunk_fn real_set_chunk = pd_real_set_chunk();
    hsize_t capped[PD_MAX_RANK];
    unsigned long long max_elements, total = 1ULL;
    int i, changed = 0;

    if (!real_set_chunk) {
        fprintf(stderr, "[pd_h5_chunk_cap] cannot find the real H5Pset_chunk in this process\n");
        return -1;
    }

    /* anything unusual goes straight through and HDF5 reports its own errors */
    if (ndims < 1 || ndims > PD_MAX_RANK || dim == NULL)
        return real_set_chunk(plist_id, ndims, dim);

    max_elements = pd_cap_bytes() / PD_ELEMENT_BYTES;

    for (i = 0; i < ndims; i++) {
        capped[i] = dim[i];
        if (dim[i] == 0)
            return real_set_chunk(plist_id, ndims, dim);
        /* saturate instead of overflowing on absurd requests */
        if (total > UINT64_MAX / dim[i])
            total = UINT64_MAX;
        else
            total *= dim[i];
    }

    if (total <= max_elements)
        return real_set_chunk(plist_id, ndims, dim); /* the normal case: unchanged */

    /* Shrink the leading dimensions, first to last, until the chunk fits.
     * Trailing dimensions (dust type, cell) stay whole whenever possible, so a
     * chunk of specific_energy_nu is a block of complete frequency slices. */
    for (i = 0; i < ndims && total > max_elements; i++) {
        unsigned long long rest = total / capped[i]; /* elements per unit of dim i */
        unsigned long long n = (rest <= max_elements) ? max_elements / rest : 1ULL;
        if (n < 1ULL)
            n = 1ULL;
        if (n < capped[i]) {
            capped[i] = (hsize_t)n;
            changed = 1;
        }
        total = rest * capped[i];
    }

    if (changed && getenv("PD_H5_CHUNK_CAP_VERBOSE")) {
        fprintf(stderr, "[pd_h5_chunk_cap] chunk request (");
        for (i = 0; i < ndims; i++)
            fprintf(stderr, "%s%llu", i ? ", " : "", (unsigned long long)dim[i]);
        fprintf(stderr, ") rewritten to (");
        for (i = 0; i < ndims; i++)
            fprintf(stderr, "%s%llu", i ? ", " : "", (unsigned long long)capped[i]);
        fprintf(stderr, ")\n");
    }
    return real_set_chunk(plist_id, ndims, capped);
}
