/*
   This file is part of mpiMarkDup
   
   Copyright Institut Curie 2020
   
   This software is a computer program whose purpose is to sort SAM file and mark duplicates.
   
   You can use, modify and/ or redistribute the software under the terms of license (see the LICENSE file for more details).
   
   The software is distributed in the hope that it will be useful, but "AS IS" WITHOUT ANY WARRANTY OF ANY KIND. Users are therefore encouraged to test the software's suitability as regards their requirements in conditions enabling the security of their systems and/or data. 
   
   The fact that you are presently reading this means that you have had knowledge of the license and that you accept its terms.
*/

/*
   Module:
     perfectHash.c
     
   Authors:
    Frederic Jarlier,   Institut Curie
    Firmin Martin,     Paris Descartes University
*/

#include "perfectHash.h"
#include <stdint.h>

/**
 *   @date 2018 Feb 26
 *   @file perfectHash.c
 *   @brief Perfect hashing implementation adapted to multiple processes context.
 *   @details Each process implement a perfect hashing table with a *common main universal hash function*. 
 *            Hence, processes can exchange read which have a locally given fingerprint.
 *
 *            Illustration : 
 *
   @verbatim
               main table            universal        second level table
                                     hash function    
                                     parameters
                                     of each second
                                     table
               
                                     m    a    b
              +---------+          +----+----+----++----+
           0  |    x-------------->| 1  | 0  | 0  || r1 |
              +---------+          +----+----+----++----+
           1  |    /    |                                    
              +---------+          +----+----+----++----+----+----+----+
           2  |    x-------------->| 4  | 10 | 18 || r1 | r2 | // | // |
              +---------+          +----+----+----++----+----+----+----+
           3  |    /    |
              +---------+
           4  |    /    |
              +---------+          +----+----+----++----+
           5  |    x-------------->| 1  | 0  | 0  || r3 |
              +---------+          +----+----+----++----+
           6  |    /    |
              +---------+          +----+----+----++----+----+----+----+----+----+----+----+----+
           7  |    x-------------->| 9  | 23 | 88 || r4 | // | // | r5 | // | // | // | // | r6 |
              +---------+          +----+----+----++----+----+----+----+----+----+----+----+----+
           8  |    /    |
              +---------+
   @endverbatim
 *
 *    Algorithm to construct perfect hash table in a single process  
 *    ===============================================================
 *
 *    Pseudocode
 *    ----------
 *
 * @verbatim 
         Repeat
           choose a main universal hash function among H_{p, m}
         Until \sum_{i=0}^{n-1} n^2_i <= 2n
         For each slot i 
             Repeat
               choose an universal hash function among H_{p, n_i^2}
             Until there is not collision
   @endverbatim 
 *
 *    Algorithm to construct perfect hash table in multiple processes  
 *    ===============================================================
 *
 *    This algorithm permit us to exchange reads between processes because
 *    all main table share the same hash function.
 * 
 *    Pseudocode
 *    ----------
 *
 * @verbatim 
         Gather the max size of table through process (MPI_Allreduce)
         If rank == 0 Then
             a = b = rand() + 1
             find p > m such that \sum_{i=0}^{n-1} n^2_i <= 2n
             send main table hash function parameters a, b, m, p (MPI_Bcast)
         For each slot i 
             Repeat
               choose an universal hash function among H_{p, n_i^2}
             Until there is not collision
   @endverbatim 
 *
 *   @note 
 *      - Original paper : Michael L. Fredman, Janos Komlos, and Endre Szemeredi. Storing a sparse table with O(1) worst case access time. Journal of the ACM, 31(3):538–544, 1984.
 *      - For an explenation to perfect hashing, see : Thomas H. Cormen, Charles E. Leiserson, Ronald L. Rivest, and Clifford Stein. 2009. Introduction to Algorithms, Third Edition (3rd ed.). p277-282.
 *      - For a summary of result, see : https://www.it.uu.se/edu/course/homepage/avalgo/vt11/PerfectHash.pdf
 */

/**
 *   @date 2018 Feb 26
 *   @brief extended modulo function, always return a positif integer
 *   @param[in] a an integer
 *   @param[in] b an integer
 */

static size_t mod(size_t a, size_t b) {
    size_t r = a % b;
    return r = 0 ? r + b : r;
}

/**
 *   @date 2018 Feb 26
 *   @brief verify if an integer is prime or not
 *   @param[in] n an integer
 *   @return 1 if n is prime, 0 otherwise
 */

static size_t isPrime (size_t n) {
    if (n < 2) { return 0; }
    if (n == 2) { return 1; }
    if (n % 2 == 0) { return 0; }
    if (n == 3) { return 1; }
    if (n % 3 == 0) { return 0; }
    for (size_t i = 3; i <= sqrt(n); i += 2) if (n % i == 0) { return 0; }
    return 1;
}

/**
 *   @date 2018 Feb 26
 *   @brief return the next prime greater than @p m
 *   @param[in] m an integer
 *   @return the next prime
 */

static size_t getPrimeGT(size_t m) {
    size_t p = m % 2 == 0 ? m + 1 : m + 2;

    while (!isPrime(p)) {
        p += 2;
    }

    return p;
}

/* RFC 1321, section 3.4. Used only for the existing read-name fingerprints. */
static void md5_block(uint32_t state[4], const unsigned char block[64]) {
    static const uint32_t constants[64] = {
        0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
        0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
        0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
        0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
        0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
        0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
        0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
        0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391
    };
    static const unsigned rotations[4][4] = {
        {7, 12, 17, 22}, {5, 9, 14, 20}, {4, 11, 16, 23}, {6, 10, 15, 21}
    };
    uint32_t words[16];
    for (unsigned i = 0; i < 16; ++i) {
        const unsigned char *p = block + 4 * i;
        words[i] = (uint32_t)p[0] | (uint32_t)p[1] << 8 |
                   (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
    }
    uint32_t a = state[0], b = state[1], c = state[2], d = state[3];
    for (unsigned i = 0; i < 64; ++i) {
        uint32_t f;
        unsigned word;
        switch (i / 16) {
            case 0: f = (b & c) | (~b & d); word = i; break;
            case 1: f = (d & b) | (~d & c); word = (5 * i + 1) % 16; break;
            case 2: f = b ^ c ^ d; word = (3 * i + 5) % 16; break;
            default: f = c ^ (b | ~d); word = (7 * i) % 16; break;
        }
        uint32_t sum = a + f + constants[i] + words[word];
        unsigned shift = rotations[i / 16][i % 4];
        a = d;
        d = c;
        c = b;
        b += (sum << shift) | (sum >> (32 - shift));
    }
    state[0] += a;
    state[1] += b;
    state[2] += c;
    state[3] += d;
}

size_t string2MD5(const char *str) {
    uint32_t state[4] = {0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476};
    size_t length = strlen(str);
    const unsigned char *input = (const unsigned char *)str;
    size_t remaining = length;
    while (remaining >= 64) {
        md5_block(state, input);
        input += 64;
        remaining -= 64;
    }
    unsigned char tail[128] = {0};
    size_t padded = remaining < 56 ? 64 : 128;
    memcpy(tail, input, remaining);
    tail[remaining] = 0x80;
    uint64_t bits = (uint64_t)length * 8;
    for (unsigned i = 0; i < 8; ++i)
        tail[padded - 8 + i] = (unsigned char)(bits >> (8 * i));
    md5_block(state, tail);
    if (padded == 128) md5_block(state, tail + 64);

    /* Preserve the original native-size XOR fold on all architectures. */
    unsigned char digest[16];
    for (unsigned i = 0; i < sizeof(digest); ++i)
        digest[i] = (unsigned char)(state[i / 4] >> (8 * (i % 4)));
    size_t a, b;
    memcpy(&a, digest, sizeof(a));
    memcpy(&b, digest + 8, sizeof(b));
    // XOR them to get a shorter fingerprint 
    return a ^ b;
}

/**
 *   @date 2018 Feb 26
 *   @brief Compute the fingerprint of a read.
 *   @details This function take account the Qname and the order in a pair
 *            i.e. first in pair or second in pair. Hence, we can distinguish
 *            a read from its mate.
 *   @param read a read
 *   @return the associated fingerprint of @p read
 */

size_t read2Fingerprint(readInfo *read) {
    assert(read->pair_num == 1 || read->pair_num == 2);
    size_t length = strlen(read->Qname);
    char *buffer = malloc(length + 2);
    if (!buffer) abort();
    memcpy(buffer, read->Qname, length);
    buffer[length] = digit2char(read->pair_num);
    buffer[length + 1] = '\0';
    size_t fingerprint = string2MD5(buffer);
    assert(fingerprint);
    free(buffer);
    return fingerprint;
}


/**
 *   @date 2018 Feb 26

 *   @brief A universal hash function \f[ h(k) = (ak + b \pmod p) \pmod m \f]
 *   @param hp hash parameter
 *   @param p prime number greater than @p hp.m
 *   @param k key i.e. fingerprint of a read
 *   @return hash value of @p k
 *   @note 
 *         - Original paper : Carter, Larry; Wegman, Mark N. (1979). "Universal Classes of Hash Functions". Journal of Computer and System Sciences. 18 (2): 143–154.
 */

int univHash(hashParam hp, int p, size_t k) {
    return mod(mod(hp.a * k + hp.b, p), hp.m);
}

/**
 *   @date 2018 Feb 26
 *   @brief Compute space using by the hash function
 *   @param hp hash parameter
 *   @param p prime number greater than @p hp.m
 *   @param arr an array of reads
 *   @param size the size of @p arr
 *   @return the amount of slots in the second level.
 */

size_t computeSpace(hashParam hp, int p, readInfo **arr, size_t size) {
    size_t i, sum = 0;
    int *count = calloc(hp.m, sizeof(int));

    for ( i = 0; i < size; i++) {
        if (arr[i]) {
            count[univHash(hp, p, arr[i]->fingerprint)]++;
        }
    }

    // for each slot in the main table,
    // we will allocate the square of elements which collide
    // in the second level table.
    for ( i = 0; i < hp.m; i++ ) {
        sum += count[i] * count[i];
    }

    free(count);
    return sum;
}

/**
 *   @date 2018 Feb 26
 *   @brief Given hash parameters, construct main universal hash function
 *   @param hp hash parameter
 *   @param p prime number greater than @p hp.m
 *   @param arr an array of reads
 *   @param size the size of @p arr
 */

void constructMainUnivHashWithHp(hashParam hp, int *p, readInfo **arr, size_t size) {

    *p = getPrimeGT(hp.m);

    size_t result = 0;
    // We search a prime number so that the hash table size is less than
    // twice of elements to store. In fact, E[\sum_{i=0}^{n-1} m_i] < 2n.
    while ((result = computeSpace(hp, *p, arr, size)) >= 2 * hp.m) {
        *p = getPrimeGT(*p);
    }

}

/**
 *   @date 2018 Feb 26
 *   @brief Construct main universal hash function
 *   @param hp hash parameter
 *   @param p prime number greater than @p hp.m
 *   @param arr an array of reads
 *   @param size the size of @p arr
 */

void constructMainUnivHash(hashParam *hp, int *p, readInfo **arr, size_t size) {

    // There is only one element in the second level hash table, 
    // we know that its index is 0, so choose a, b, p equal to 0.
    if (hp->m == 1) {
        hp->a = hp->b = *p = 0;

    // We choose a, b randomly and search a prime so that the
    // hash table size is reasonable.
    } else {
        hp->a = rand() + 1;
        hp->b = rand() + 1;
        constructMainUnivHashWithHp(*hp, p, arr, size);
    }

}

/**
 *   @date 2018 Feb 26
 *   @brief Test whether or not an universal hash function has collision.
 *   @param hp hash parameter
 *   @param p prime number greater than @p hp.m
 *   @param arr an array of reads
 *   @param size the size of @p arr
 *   @note This function is use to ensure that we are collision-free in second level hash table.
 */

int haveCollision(hashParam hp, int prime, size_t *arr, size_t size) {
    char *count = calloc(hp.m, sizeof(char));
    int flag = 0;
    size_t i;

    for ( i = 0; i < size; i++) {
        assert(arr[i]);
        int h = univHash(hp, prime, arr[i]);

        if (count[h]) {
            flag = 1;
            break;
        }

        count[h] = 1;
    }

    free(count);
    return flag;
}

static int compareFingerprintKeys(const void *a, const void *b) {
    const readInfo *left = *(readInfo * const *)a;
    const readInfo *right = *(readInfo * const *)b;
    if (left->fingerprint < right->fingerprint) return -1;
    if (left->fingerprint > right->fingerprint) return 1;
    int names = strcmp(left->Qname, right->Qname);
    if (names) return names;
    return (left->pair_num > right->pair_num) - (left->pair_num < right->pair_num);
}

/* Detect distinct keys with the same fingerprint in one rank's input. */
int findFingerprintCollision(readInfo **arr, size_t size,
                             const readInfo **first, const readInfo **second) {
    *first = NULL;
    *second = NULL;
    if (size == 0) return 0;
    readInfo **sorted = malloc(size * sizeof(*sorted));
    if (!sorted) {
        fprintf(stderr, "Unable to allocate memory for fingerprint collision check\n");
        return -1;
    }
    size_t count = 0;
    for (size_t i = 0; i < size; i++) {
        if (arr[i]) {
            if (!arr[i]->Qname) {
                fprintf(stderr, "Cannot check fingerprint collision: read has no QNAME\n");
                free(sorted);
                return -1;
            }
            sorted[count++] = arr[i];
        }
    }
    qsort(sorted, count, sizeof(*sorted), compareFingerprintKeys);
    for (size_t i = 1; i < count; i++) {
        if (sorted[i - 1]->fingerprint == sorted[i]->fingerprint &&
            (sorted[i - 1]->pair_num != sorted[i]->pair_num ||
             strcmp(sorted[i - 1]->Qname, sorted[i]->Qname) != 0)) {
            *first = sorted[i - 1];
            *second = sorted[i];
            free(sorted);
            return 1;
        }
    }
    free(sorted);
    return 0;
}

/**
 *   @date 2018 Feb 26
 *   @brief Construct second level hash table
 *   @param htbl a hash table
 *   @param arr an array of reads
 *   @param size the size of @p arr
 */

void constructSecTable(hashTable *htbl, readInfo **arr, size_t size) {
    // main hash table parameters
    hashParam hp = htbl->h;
    size_t i;
    int bucket;
    int *count = calloc(hp.m, sizeof(int));
    int *index = calloc(hp.m, sizeof(int));
    size_t **subarr = malloc(sizeof(size_t *) * hp.m);
    htbl->secTable = malloc(sizeof(secTable *) * hp.m);

    // allocate all second level hash tables
    for (i = 0; i < hp.m; i++) {
        htbl->secTable[i] = malloc(sizeof(secTable));
        assert(htbl->secTable[i]);
    }

    // count reads distribution on the main table
    for ( i = 0; i < size; i++) {
        if (arr[i]) {
            count[univHash(hp, htbl->prime, arr[i]->fingerprint)]++;
        }
    }

    // allocate each array of read's fingerprint which map to slot i
    for (i = 0; i < hp.m; i++) {
        subarr[i] = malloc(sizeof(size_t) * count[i]);
        assert(subarr[i]);
    }

    // fill these array with fingerprint following distribution 
    for ( i = 0; i < size; i++) {
        if (arr[i]) {
            bucket = univHash(hp, htbl->prime, arr[i]->fingerprint);
            subarr[bucket][index[bucket]++] = arr[i]->fingerprint;
        }
    }

    /* compute hash param for each second table */
    for ( i = 0; i < hp.m; i++) {
        // second hash table parameters
        // allocate second level hash table with quadratic size
        hashParam sechp = {.a = rand() + 1, .b = rand() + 1, .m = count[i] * count[i]};
        htbl->secTable[i]->table = calloc(sechp.m, sizeof(readInfo *));

        // If there is only one element, we can choose directly a, b equal to 0
        if (sechp.m <= 1) {
            sechp.a = sechp.b = 0;

        } else {
            int collisionCounter = 0;

            // If we use an universal hash function to hash n keys into n^2 slots,
            // the probability of any collisions is less than 1/2.
            // We choose randomly a and b until there is not collision.
            while (haveCollision(sechp, htbl->prime, subarr[i], count[i])) {
                collisionCounter++;

                if (collisionCounter >= 1000) {
                   md_log_error("Cannot construct perfect hash table. Input data is probably not valid.\n");
                   exit(EXIT_FAILURE);
                }

                sechp.a = rand() + 1;
                sechp.b = rand() + 1;
            }
        }

        htbl->secTable[i]->h = sechp;

    }

    // insert read in their dedicated slot
    for ( i = 0; i < size; i++) {
        if (arr[i]) {
            hashTableInsert(htbl, arr[i]);
        }
    }

    for ( i = 0; i < hp.m; i++) {
        free(subarr[i]);
    }

    free(subarr);
    free(index);
    free(count);
}

/**
 *   @date 2018 Mar 23
 *   @brief Replace hashed read by another
 *   @param[out] htbl a hash table
 *   @param[in] read a read
 */

void hashTableInsert(hashTable *htbl, readInfo *read) {

    // compute which slot read maps to in the main table
    int h1 = univHash(htbl->h, htbl->prime, read->fingerprint);
    hashParam sechp = htbl->secTable[h1]->h;

    assert(sechp.m != 0) ;

    // compute index in the second level hash table 
    int h2 = univHash(sechp, htbl->prime, read->fingerprint);
    // assign the read in its place
    htbl->secTable[h1]->table[h2]  = read;

}

/**
 *   @date 2018 Feb 26
 *   @brief Given hash parameters, initialize a perfect hashing table.
 *   @param htbl a hash table
 *   @param hp universal hash parameters
 *   @param arr an array of reads
 *   @param size the size of @p arr
 */

void hashTableInitWithHp(hashTable *htbl, hashParam hp, readInfo **arr, size_t size) {
    int prime;

    constructMainUnivHashWithHp(hp, &prime, arr, size);

    htbl->h = hp;
    htbl->prime = prime;
    htbl->size = size;

    constructSecTable(htbl, arr, size);
}

/**
 *   @date 2018 Feb 26
 *   @brief Initialize a perfect hashing table.
 *   @param htbl a hash table
 *   @param arr an array of reads
 *   @param size the size of @p arr
 */
void hashTableInit(hashTable *htbl, readInfo **arr, size_t size) {
    int prime;
    hashParam hp = {.m = size, .a = 0, .b = 0};

    constructMainUnivHash(&hp, &prime, arr, size);

    htbl->h = hp;
    htbl->prime = prime;
    htbl->size = size;

    constructSecTable(htbl, arr, size);
}

/**
 *   @date 2018 Feb 26
 *   @brief Destroy perfect hashing table.
 *   @param htbl a hash table
 *   @note This function doesn't free reads, this task is left to destroyLBList().
 */

void hashTableDestroy(hashTable *htbl) {
    
    size_t i;

    for (i = 0; i < htbl->h.m; i++) {
        secTable *stbl = htbl->secTable[i];
        free(stbl->table);
        free(stbl);
    }

    free(htbl->secTable);
    free(htbl);
}

/**
 *   @date 2018 Feb 26
 *   @brief Print out perfect hashing table.
 *   @param htbl a hash table
 *   @param arr array of reads
 *   @param size size of @p arr
 */

void printPerfectHashTable(hashTable *htbl) {
    printf("Main universal hash function parameters :\na=%d, b=%d, p=%zu, m=%zu\n", htbl->h.a, htbl->h.b, htbl->prime, htbl->h.m);
    printf("allocated space = %zu\n", htbl->size);
    size_t i, j;
    for (i = 0; i < htbl->h.m; i++) {
        hashParam sechp = htbl->secTable[i]->h;
        printf("%zu : a=%-10d, b=%-10d, p=%zu, m=%zu :: ", i, sechp.a, sechp.b, htbl->prime, sechp.m);

        for (j = 0; j < sechp.m; j++) {
            printf("(%zu-%s-%zu)-", j, htbl->secTable[i]->table[j] == NULL ? "X" : htbl->secTable[i]->table[j]->Qname, htbl->secTable[i]->table[j] == NULL ? 0 : htbl->secTable[i]->table[j]->fingerprint);
        }

        puts("");
    }
}

/**
 *   @date 2018 Feb 26
 *   @brief Given a fingerprint return the associated read.
 *   @param htbl a hash table
 *   @param read a read fingerprint
 *   @param if found, the associated read, NULL otherwise.
 */

readInfo *getReadFromFingerprint(hashTable *htbl, size_t fingerprint) {
    
    // compute which slot read maps to in the main table
    int h1 = univHash(htbl->h, htbl->prime, fingerprint);
    hashParam sechp = htbl->secTable[h1]->h;

    // we don't found the read we search
    if (sechp.m == 0) return NULL;
    // compute index in the second level hash table 
    int h2 = univHash(sechp, htbl->prime, fingerprint);
    readInfo *read = htbl->secTable[h1]->table[h2];

    // we don't found the read we search
    if (!read || read->fingerprint != fingerprint) {
	return NULL;

    } else {
        return read;
    }
}

/**
 *   @date 2018 Feb 26
 *   @brief Given a Qname and pair order return the associated read.
 *   @param htbl a hash table
 *   @param Qname the Qname of a read
 *   @param PairNum the order in a pair of reads (i.e. first or second)
 *   @param if found, the associated read, NULL otherwise.
 */

readInfo *getReadFromQnameAndPairNum(hashTable *htbl, char *Qname, int PairNum) {

    //fprintf(stderr, "in PerfectHash [getReadFromQnameAndPairNum] problem with read %s of flag %u \n ", read->Qname);
    assert(Qname);
    assert(PairNum == 1 || PairNum == 2);
    /* first in pair = 64, second in pair = 128 */
    //int flag = PairNum * 64;
    //readInfo read = {.Qname = Qname, .valueFlag = flag};
    readInfo read = {.Qname = Qname, .pair_num = PairNum};
    size_t fingerprint = read2Fingerprint(&read);
    return getReadFromFingerprint(htbl, fingerprint);
}

/**
 *   @date 2018 Mar 23
 *   @brief Given a read return its mate fingerprint
 *   @param[in] read a read
 *   @return @p read's mate fingerprint
 */

size_t read2mateFP(readInfo *read) {


    //unsigned int firstInPair  = readBits(read->valueFlag, 6);
    //unsigned int secondInPair = readBits(read->valueFlag, 7);
    //size_t matePairNum  = 2 * firstInPair + secondInPair;
    size_t matePairNum = 0; 

    assert( (read->pair_num == 1) || (read->pair_num == 2));
    
    if (read->pair_num == 1 ) matePairNum = 2;
    if (read->pair_num == 2 ) matePairNum = 1;

    if (!(matePairNum == 1 || matePairNum == 2))
        fprintf(stderr, "in PerfectHash [read2mateFP] problem with read %s of flag %u \n ", read->Qname, read->valueFlag);

    //matePairNum = 1;
    //assert(matePairNum == 1 || matePairNum == 2);
    size_t mateFlag = matePairNum; // * 64;
    //readInfo mate = {.Qname = read->Qname, .valueFlag = mateFlag};
    readInfo mate = {.Qname = read->Qname, .pair_num = mateFlag};
    return read2Fingerprint(&mate);
}

/**
 *   @date 2018 Feb 26
 *   @brief Given a read return its mate.
 *   @param htbl a hash table
 *   @param read a read
 *   @param if found, the associated mate, NULL otherwise.
 */

readInfo *getMateFromRead(hashTable *htbl, readInfo *read) {
    assert( (read->pair_num == 1) || (read->pair_num == 2));
    size_t mateFP = read2mateFP(read);
    return getReadFromFingerprint(htbl, mateFP);
}

/**
 *   @date 2018 Apr 7
 *   @brief Create MPI derived type corresponding to hashParam
 *   @param[out] HPType the MPI derived type
 *   Comments we don't use this function due to problem
 *   see ShareHPandConstructHtbl function 

static void createHPType(MPI_Datatype *HPType) {

    int blocks[3] = {1, 1, 1};
    MPI_Datatype types[3] = {MPI_INT, MPI_INT, MPI_UNSIGNED_LONG_LONG};
    MPI_Aint displacements[3];

    MPI_Aint intex, ullex, lb;
    MPI_Type_get_extent(MPI_INT, &lb, &intex);
    MPI_Type_get_extent(MPI_UNSIGNED_LONG_LONG, &lb, &ullex);

    displacements[0] = 0;
    displacements[1] = intex;
    displacements[2] = intex * 2;

    MPI_Type_create_struct(3, blocks, displacements, types, HPType);
    MPI_Type_commit(HPType);
}
*/

/**
 *   @date 2018 Feb 26
 *   @brief Construct perfect hashing table through all process.
 *   @param htbl a hash table
 *   @param arr an array of reads
 *   @param size the size of @p arr
 */

void shareHpAndConstructHtbl(hashTable *htbl, readInfo **arr, size_t size, MPI_Comm comm) {

    int rank, numprocs;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &numprocs);
    const readInfo *first, *second;
    int collision = findFingerprintCollision(arr, size, &first, &second);
    if (collision == 1) {
        fprintf(stderr, "Rank %d: fingerprint collision %zu between %s/%u and %s/%u\n",
                rank, first->fingerprint, first->Qname, first->pair_num,
                second->Qname, second->pair_num);
    }
    int local_error = collision != 0;
    int any_error = 0;
    MPI_Allreduce(&local_error, &any_error, 1, MPI_INT, MPI_MAX, comm);
    if (any_error) MPI_Abort(comm, EXIT_FAILURE);
    hashParam  hp ;
    size_t maxSize = 0;
    MPI_Allreduce(&size, &maxSize, 1, MPI_SIZE_T, MPI_MAX, comm);

    if (rank == 0) {
        //hp.a = rand() + 1;
        //hp.b = rand() + 1;
        hp.a=1798187466;
        hp.b=1760399861;
        htbl->prime=123049;

        hp.m = maxSize;

        hashTableInitWithHp(htbl, hp, arr, size);
    }

    /* transfert hash parameter */
    

    // TODO: 
    //we replace MPI_Bcast with DATATYPE because Intel compiler and Intel MPI 2019 
    //complains 
    // TODO: to test in future release with DATATYPE

    MPI_Bcast(&(hp.a), 1, MPI_INT, 0, comm);
    MPI_Bcast(&(hp.b), 1, MPI_INT, 0, comm);
    MPI_Bcast(&(hp.m), 1, MPI_SIZE_T, 0, comm);

    //MPI_Datatype hp_type;
    //createHPType(&hp_type);
    //MPI_Bcast(&hp, 1, hp_type, 0, comm);

    if (rank != 0) {
        hashTableInitWithHp(htbl, hp, arr, size);
    }

    //MPI_Type_free(&hp_type);
}
