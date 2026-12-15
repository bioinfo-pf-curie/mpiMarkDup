/* Native BAM serialization and CSI indexing (SAM/BAM and CSI v1 formats). */
#define _GNU_SOURCE
#include "bam.h"
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "bgzf.h"
#include "khash.h"
#include "mpiLargeTransfer.h"
#include "memoryProfile.h"

KHASH_MAP_INIT_STR(bam_refs, int)
static khash_t(bam_refs) *refs;
static int nref;

typedef struct {
    uint8_t *data;
    size_t size, capacity;
} Bytes;
static Bytes binary_header;

static void fail(const char *message) {
    fprintf(stderr, "mpiMarkDup BAM: %s\n", message);
    MPI_Abort(MPI_COMM_WORLD, 1);
    abort();
}

static void reserve(Bytes *b, size_t extra) {
    if (extra > SIZE_MAX - b->size) fail("buffer length overflow");
    size_t needed = b->size + extra;
    if (needed <= b->capacity) return;
    size_t cap = b->capacity <= SIZE_MAX / 2 ? b->capacity * 2 : SIZE_MAX;
    if (cap < 256) cap = 256;
    if (cap < needed) cap = needed;
    b->data = realloc(b->data, cap);
    if (!b->data) fail("out of memory");
    b->capacity = cap;
}

static void append(Bytes *b, const void *data, size_t n) {
    if (!n) return;
    reserve(b, n);
    memcpy(b->data + b->size, data, n);
    b->size += n;
}

static void store_le(uint8_t *p, uint64_t value, int width) {
    for (int i = 0; i < width; ++i) {
        p[i] = (uint8_t)value;
        value >>= 8;
    }
}

static void number(Bytes *b, uint64_t value, int width) {
    reserve(b, width);
    store_le(b->data + b->size, value, width);
    b->size += width;
}

static int64_t integer(const char *s, int64_t low, int64_t high) {
    char *end;
    errno = 0;
    long long value = strtoll(s, &end, 10);
    if (errno || end == s || *end || value < low || value > high)
        fail("integer outside its BAM field range");
    return value;
}

static int reference_id(const char *s) {
    if (!strcmp(s, "*")) return -1;
    khiter_t it = kh_get(bam_refs, refs, s);
    if (it == kh_end(refs)) fail("reference is missing from @SQ");
    return kh_val(refs, it);
}

void bam_init(const char *header, char **names, int count) {
    refs = kh_init(bam_refs);
    nref = count;
    if (!refs) fail("out of memory");
    for (int i = 0; i < count; ++i) {
        int added;
        khiter_t it = kh_put(bam_refs, refs, names[i], &added);
        if (added <= 0) fail("invalid reference dictionary");
        kh_val(refs, it) = i;
    }
    /* mpiMarkDup prepends its output sort order to the original SAM header. */
    Bytes text = {0}, dictionary = {0};
    char *copy = strdup(header), *cursor = copy, *line;
    if (!copy) fail("out of memory");
    int sq = 0;
    char *generated = strsep(&cursor, "\n");
    if (cursor && !strncmp(cursor, "@HD\t", 4)) {
        char *sort_order = strstr(generated, "\tSO:");
        if (!sort_order) fail("missing output sort order");
        char *original = strsep(&cursor, "\n") + 4, *field;
        append(&text, "@HD", 3);
        while ((field = strsep(&original, "\t"))) {
            if (!strncmp(field, "SO:", 3) || !strncmp(field, "SS:", 3)) continue;
            number(&text, '\t', 1);
            append(&text, field, strlen(field));
        }
        append(&text, sort_order, strlen(sort_order));
    } else {
        append(&text, generated, strlen(generated));
    }
    number(&text, '\n', 1);
    while ((line = strsep(&cursor, "\n"))) {
        if (!*line) continue;
        append(&text, line, strlen(line));
        number(&text, '\n', 1);
        if (strncmp(line, "@SQ\t", 4)) continue;
        char *fields = line + 4, *field, *name = NULL;
        int length = 0;
        while ((field = strsep(&fields, "\t"))) {
            if (!strncmp(field, "SN:", 3)) name = field + 3;
            if (!strncmp(field, "LN:", 3)) length = integer(field + 3, 1, INT32_MAX);
        }
        if (!name || !length || reference_id(name) != sq++) fail("invalid @SQ line");
        size_t bytes = strlen(name) + 1;
        if (bytes > INT32_MAX) fail("reference name too long");
        number(&dictionary, bytes, 4);
        append(&dictionary, name, bytes);
        number(&dictionary, length, 4);
    }
    if (sq != count || text.size > INT32_MAX) fail("invalid BAM header");
    append(&binary_header, "BAM\1", 4);
    number(&binary_header, text.size, 4);
    append(&binary_header, text.data, text.size);
    number(&binary_header, count, 4);
    append(&binary_header, dictionary.data, dictionary.size);
    free(copy);
    free(text.data);
    free(dictionary.data);
}

int bam_enabled(void) { return refs != NULL; }

void bam_destroy(void) {
    kh_destroy(bam_refs, refs);
    refs = NULL;
    free(binary_header.data);
    binary_header = (Bytes){0};
}

/* Find the smallest enclosing bin for a zero-based half-open interval. */
static uint32_t region_bin(uint32_t begin, uint64_t end, int depth) {
    for (int level = depth, shift = 14; level > 0; --level, shift += 3) {
        if ((begin >> shift) == ((end - 1) >> shift))
            return ((1u << (3 * level)) - 1) / 7 + (begin >> shift);
    }
    return 0;
}

static void aux_value(Bytes *b, char type, const char *s) {
    if (type == 'f' || type == 'd') {
        char *end;
        if (type == 'f') {
            float value = strtof(s, &end);
            uint32_t bits;
            memcpy(&bits, &value, sizeof(bits));
            number(b, bits, 4);
        } else {
            double value = strtod(s, &end);
            uint64_t bits;
            memcpy(&bits, &value, sizeof(bits));
            number(b, bits, 8);
        }
        if (end == s || *end) fail("invalid floating-point tag");
        return;
    }
    switch (type) {
        case 'c': number(b, integer(s, INT8_MIN, INT8_MAX), 1); break;
        case 'C': number(b, integer(s, 0, UINT8_MAX), 1); break;
        case 's': number(b, integer(s, INT16_MIN, INT16_MAX), 2); break;
        case 'S': number(b, integer(s, 0, UINT16_MAX), 2); break;
        case 'i': number(b, integer(s, INT32_MIN, INT32_MAX), 4); break;
        case 'I': number(b, integer(s, 0, UINT32_MAX), 4); break;
        default: fail("unknown BAM array subtype");
    }
}

static void aux_tag(Bytes *b, char *tag) {
    if (strlen(tag) < 5 || tag[2] != ':' || tag[4] != ':') fail("invalid SAM tag");
    char type = tag[3], *value = tag + 5;
    append(b, tag, 2);
    if (type == 'i') {
        int64_t n = integer(value, INT32_MIN, UINT32_MAX);
        type = n < 0 ? 'i' : 'I';
        number(b, type, 1);
        number(b, n, 4);
        return;
    }
    number(b, type, 1);
    switch (type) {
        case 'A':
            if (strlen(value) != 1) fail("invalid character tag");
            number(b, *value, 1);
            break;
        case 'H':
        case 'Z':
            append(b, value, strlen(value) + 1);
            break;
        case 'f':
        case 'd':
            aux_value(b, type, value);
            break;
        case 'B': {
            char *sub = strsep(&value, ",");
            if (strlen(sub) != 1 || !strchr("cCsSiIf", *sub)) fail("invalid array tag");
            number(b, *sub, 1);
            size_t offset = b->size;
            number(b, 0, 4);
            uint32_t count = 0;
            while (value) {
                if (count == UINT32_MAX) fail("array tag too long");
                aux_value(b, *sub, strsep(&value, ","));
                ++count;
            }
            store_le(b->data + offset, count, 4);
            break;
        }
        default: fail("unsupported SAM tag type");
    }
}

static uint32_t encode_cigar(Bytes *out, const char *s, uint64_t *span, uint64_t *query) {
    static const char ops[] = "MIDNSHP=XB";
    uint32_t count = 0;
    if (!strcmp(s, "*")) return 0;
    while (*s) {
        char *end;
        unsigned long len = strtoul(s, &end, 10);
        if (!isdigit((unsigned char)*s) || !len || len > 0xfffffff || !*end)
            fail("invalid CIGAR length");
        const char *op = strchr(ops, *end);
        if (!op) fail("invalid CIGAR operation");
        number(out, (len << 4) | (unsigned)(op - ops), 4);
        if (strchr("MDN=X", *op)) *span += len;
        if (strchr("MIS=X", *op)) *query += len;
        if (count == UINT32_MAX) fail("CIGAR too long");
        ++count;
        s = end + 1;
    }
    return count;
}

static void encode_record(Bytes *out, Bytes *cigar, char *line) {
    char *f[11];
    for (size_t i = 0; i < 11; ++i)
        if (!(f[i] = strsep(&line, "\t"))) fail("SAM record has fewer than 11 fields");
    size_t name_len = strlen(f[0]) + 1;
    size_t seq_len = !strcmp(f[9], "*") ? 0 : strlen(f[9]);
    if (name_len > UINT8_MAX || seq_len > INT32_MAX) fail("read name or sequence too long");
    int ref = reference_id(f[2]), pos = integer(f[3], 0, INT32_MAX) - 1;
    int mate = !strcmp(f[6], "=") ? ref : reference_id(f[6]);
    unsigned flag = integer(f[1], 0, UINT16_MAX);
    unsigned mapq = integer(f[4], 0, UINT8_MAX);
    uint64_t span = 0, query = 0;
    cigar->size = out->size = 0;
    uint32_t count = encode_cigar(cigar, f[5], &span, &query);
    if (seq_len && count && seq_len != query) fail("CIGAR and sequence length disagree");
    int long_cigar = count > UINT16_MAX;
    unsigned bin = pos < 0 ? 4680 : region_bin(pos, pos + ((flag & 4) || !span ? 1 : span), 5);
    number(out, 0, 4); /* patched with the record size below */
    number(out, ref, 4);
    number(out, pos, 4);
    number(out, name_len, 1);
    number(out, mapq, 1);
    number(out, bin, 2);
    number(out, long_cigar ? 2 : count, 2);
    number(out, flag, 2);
    number(out, seq_len, 4);
    number(out, mate, 4);
    number(out, integer(f[7], 0, INT32_MAX) - 1, 4);
    number(out, integer(f[8], INT32_MIN, INT32_MAX), 4);
    append(out, f[0], name_len);
    if (long_cigar) {
        if (seq_len > 0xfffffff || span > 0xfffffff) fail("long CIGAR placeholder overflow");
        number(out, (seq_len << 4) | 4, 4);
        number(out, (span << 4) | 3, 4);
    } else append(out, cigar->data, cigar->size);
    static const char bases[] = "=ACMGRSVTWYHKDBN";
    for (size_t i = 0; i < seq_len; ++i) {
        const char *base = strchr(bases, toupper((unsigned char)f[9][i]));
        unsigned code = base ? (unsigned)(base - bases) : 15;
        if (i & 1) out->data[out->size - 1] |= code;
        else number(out, code << 4, 1);
    }
    int missing = !strcmp(f[10], "*");
    if (!missing && strlen(f[10]) != seq_len) fail("sequence and quality lengths disagree");
    for (size_t i = 0; i < seq_len; ++i) {
        int qual = missing ? 255 : (unsigned char)f[10][i] - 33;
        if (!missing && (qual < 0 || qual > 93)) fail("invalid base quality");
        number(out, qual, 1);
    }
    while (line) aux_tag(out, strsep(&line, "\t"));
    if (long_cigar) {
        append(out, "CGBI", 4);
        number(out, count, 4);
        append(out, cigar->data, cigar->size);
    }
    if (out->size - 4 > INT32_MAX) fail("record too large for BAM");
    store_le(out->data, out->size - 4, 4);
}

static void bgzf_bytes(BGZF *stream, const uint8_t *data, size_t size) {
    while (size) {
        int n = size > INT_MAX ? INT_MAX : (int)size;
        if (bgzf_write(stream, data, n) != n) fail("BGZF write failed");
        data += n;
        size -= n;
    }
}

void bam_write_partition(char *records, const char *directory, const char *name,
                         int level, MPI_Comm comm, MPI_Info info) {
    int rank, ranks;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    char *compressed = NULL;
    size_t size = 0;
    BGZF block = {0};
    block.file = open_memstream(&compressed, &size);
    block.open_mode = 'w';
    block.compress_level = level < 0 || level > 9 ? -1 : level;
    block.uncompressed_block_size = 65280; /* fits BGZF even without compression */
    block.compressed_block_size = 65536;
    block.uncompressed_block = malloc(block.uncompressed_block_size);
    block.compressed_block = malloc(block.compressed_block_size);
    if (!block.file || !block.uncompressed_block || !block.compressed_block) fail("out of memory");
    if (!rank) bgzf_bytes(&block, binary_header.data, binary_header.size);
    Bytes record = {0}, cigar = {0};
    char *line;
    while ((line = strsep(&records, "\n"))) {
        if (!*line) continue;
        encode_record(&record, &cigar, line);
        bgzf_bytes(&block, record.data, record.size);
    }
    free(record.data);
    free(cigar.data);
    if (bgzf_flush(&block)) fail("BGZF flush failed");
    if (rank == ranks - 1) {
        static const uint8_t eof[28] = {31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,27,0,3};
        if (fwrite(eof, 1, sizeof(eof), block.file) != sizeof(eof)) fail("BGZF EOF write failed");
    }
    if (fclose(block.file)) fail("BGZF stream close failed");
    free(block.uncompressed_block);
    free(block.compressed_block);
    memory_profile("writer.compressed_and_marked_live");
    MPI_Offset offset = mpi_rank_write_offset(size, 0, comm);
    char *path;
    if (asprintf(&path, "%s/%s.bam", directory, name) < 0) fail("out of memory");
    MPI_File file;
    if (MPI_File_open(comm, path, MPI_MODE_WRONLY | MPI_MODE_CREATE | MPI_MODE_EXCL, info, &file)
        != MPI_SUCCESS) fail(path);
    if (MPI_File_set_view(file, offset, MPI_BYTE, MPI_BYTE, "native", info) != MPI_SUCCESS)
        fail("MPI file view failed");
    memory_profile("writer.before_mpi_write");
    if (mpi_file_write_all_bytes_large(file, compressed, size, comm) != MPI_SUCCESS ||
        MPI_File_close(&file) != MPI_SUCCESS) fail("MPI BAM write failed");
    memory_profile("writer.after_mpi_write");
    free(path);
    free(compressed);
}

typedef struct {
    uint32_t bin;
    uint64_t start, end;
} Chunk;

static int chunk_order(const void *left, const void *right) {
    const Chunk *a = left, *b = right;
    if (a->bin != b->bin) return a->bin < b->bin ? -1 : 1;
    return (a->start > b->start) - (a->start < b->start);
}

static uint32_t load32(const uint8_t *p) {
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 |
           (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

static uint64_t virtual_offset(const BGZF *fp) {
    if (fp->block_address < 0 || (uint64_t)fp->block_address > (UINT64_MAX >> 16))
        fail("file too large for CSI virtual offsets");
    return (uint64_t)fp->block_address << 16 | (unsigned)fp->block_offset;
}

static void skip_bytes(BGZF *fp, size_t remaining) {
    uint8_t scratch[8192];
    while (remaining) {
        int n = remaining > sizeof(scratch) ? (int)sizeof(scratch) : (int)remaining;
        if (bgzf_read(fp, scratch, n) != n) fail("truncated BAM");
        remaining -= n;
    }
}

/* A chromosome BAM contains one reference's records but retains the complete
 * dictionary. Store runs of adjacent records in the same CSI bin. */
void bam_index_partition(const char *bam_path, const char *index_path, int reference) {
    enum { depth = 6 }; /* 14 + 3*6 bits covers all BAM coordinates */
    BGZF *fp = bgzf_open(bam_path, "r");
    if (!fp) fail(bam_path);
    skip_bytes(fp, binary_header.size);
    uint64_t first = virtual_offset(fp), last = first, mapped = 0, unmapped = 0;
    int32_t previous = -1;
    Bytes runs = {0};
    uint8_t core[32], word[4];
    int n;
    while ((n = bgzf_read(fp, word, 4)) == 4) {
        uint32_t size = load32(word);
        if (size < 32 || size > INT32_MAX || bgzf_read(fp, core, 32) != 32)
            fail("invalid BAM record size while indexing");
        int32_t pos = (int32_t)load32(core + 4);
        if ((int32_t)load32(core) != reference || pos < 0 || pos < previous)
            fail("chromosome BAM is not coordinate sorted");
        previous = pos;
        unsigned cigar_count = load32(core + 12) & 65535;
        unsigned flag = load32(core + 12) >> 16;
        uint32_t used = 32 + core[8] + cigar_count * 4;
        if (used > size) fail("invalid BAM CIGAR length");
        skip_bytes(fp, core[8]);
        uint64_t span = 0;
        for (unsigned i = 0; i < cigar_count; ++i) {
            if (bgzf_read(fp, word, 4) != 4) fail("truncated BAM CIGAR");
            uint32_t op = load32(word);
            switch (op & 15) {
                case 0: case 2: case 3: case 7: case 8: /* M,D,N,=,X */
                    span += op >> 4;
            }
        }
        skip_bytes(fp, size - used);
        if (flag & 4) { ++unmapped; span = 1; }
        else ++mapped;
        uint32_t bin = region_bin(pos, pos + (span ? span : 1), depth);
        Chunk current = {bin, last, virtual_offset(fp)};
        Chunk *chunks = (Chunk *)runs.data;
        size_t count = runs.size / sizeof(Chunk);
        if (count && chunks[count - 1].bin == bin) chunks[count - 1].end = current.end;
        else append(&runs, &current, sizeof(current));
        last = current.end;
    }
    if (n != 0 || bgzf_close(fp)) fail("error reading BAM for CSI");
    size_t count = runs.size / sizeof(Chunk);
    Chunk *chunks = (Chunk *)runs.data;
    if (count) qsort(chunks, count, sizeof(Chunk), chunk_order);
    uint32_t bins = 0;
    for (size_t i = 0; i < count; ++i)
        if (!i || chunks[i].bin != chunks[i-1].bin) ++bins;

    Bytes index = {0};
    append(&index, "CSI\1", 4);
    number(&index, 14, 4);
    number(&index, depth, 4);
    number(&index, 0, 4); /* no auxiliary data */
    number(&index, nref, 4);
    for (int ref = 0; ref < nref; ++ref) {
        if (ref != reference || !count) { number(&index, 0, 4); continue; }
        number(&index, bins + 1, 4);
        for (size_t i = 0; i < count;) {
            size_t end = i + 1;
            while (end < count && chunks[end].bin == chunks[i].bin) ++end;
            if (end - i > INT32_MAX) fail("too many chunks in CSI bin");
            number(&index, chunks[i].bin, 4);
            number(&index, first, 8); /* conservative lower bound, including overlapping bins */
            number(&index, end - i, 4);
            for (; i < end; ++i) {
                number(&index, chunks[i].start, 8);
                number(&index, chunks[i].end, 8);
            }
        }
        number(&index, ((1u << (3 * (depth + 1))) - 1) / 7 + 1, 4);
        number(&index, 0, 8);
        number(&index, 2, 4);
        number(&index, first, 8);
        number(&index, last, 8);
        number(&index, mapped, 8);
        number(&index, unmapped, 8);
    }
    number(&index, 0, 8); /* no unplaced records in a chromosome BAM */
    free(runs.data);
    BGZF *out = bgzf_open(index_path, "w");
    if (!out) fail(index_path);
    bgzf_bytes(out, index.data, index.size);
    if (bgzf_close(out)) fail("CSI write failed");
    free(index.data);
}
