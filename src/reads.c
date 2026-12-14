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
     llist.c
     
   Authors:
    Frederic Jarlier,   Institut Curie
    Firmin Martin,     Paris Descartes University
*/

#include "reads.h"
#include <stdio.h>

const char *umiTag = NULL;

void readUmi(readInfo *read, const char *optionalFields) {
    if (!umiTag) return;
    for (const char *tag = optionalFields; *tag;) {
        size_t length = strcspn(tag, "\t\r\n");
        if (length > 5 && strncmp(tag, umiTag, 2) == 0 && strncmp(tag + 2, ":Z:", 3) == 0) {
            read->umi = strndup(tag + 5, length - 5);
            if (!read->umi) MPI_Abort(MPI_COMM_WORLD, MPI_ERR_NO_MEM);
            return;
        }
        if (tag[length] != '\t') break;
        tag += length + 1;
    }
    fprintf(stderr, "Read %s requires a nonempty %s:Z: UMI tag\n", read->Qname, umiTag);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
}

int compareUmis(const readInfo *a, const readInfo *b) {
    if (a->umi == b->umi) return 0;
    if (!a->umi) return -1;
    if (!b->umi) return 1;
    return strcmp(a->umi, b->umi);
}

void checkMateUmis(const readInfo *a, const readInfo *b) {
    if (compareUmis(a, b) != 0) {
        fprintf(stderr, "Mates of %s have different %s UMIs\n", a->Qname ? a->Qname : b->Qname, umiTag);
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }
}


/**
 *   @date 2018 Mar 23
 *   @brief free a read
 *   @param[out] read a read
 */

int freeRead(readInfo* read) {

    if (!read){
        return -1;
    }
    free(read->umi);
    read->umi = NULL;

    if (read->Qname) {
        free(read->Qname);
        read->Qname = NULL;
    }

    if (read->cigar) {
        free(read->cigar);
        read->cigar = NULL;
    }
    
    //free(read);
    return 0;
}

/**
 *   @date 2018 Feb 26
 *   @brief Compare two mates by their rank
 *   @param[in] a a mate
 *   @param[in] b another mate
 *   @return the difference between @p a and @p mate rank.
 */

int cmpMateRank(const void *a, const void *b) {
    mateInfo *mateA = (mateInfo *) a;
    mateInfo *mateB = (mateInfo *) b;
    return mateA->mateRank - mateB->mateRank;
}

/**
 *   @date 2018 Mar 23
 *   @brief Create MPI derived type corresponding to CMInfo
 *   @param[out] CMtype the MPI derived type
 */

void createCMType(MPI_Datatype *CMtype) {

    int blocks[3] = {1, 1, 1};
    MPI_Datatype types[3] = {MPI_SIZE_T, MPI_SIZE_T, MPI_UNSIGNED_LONG_LONG};
    MPI_Aint displacements[3] = {0};
    MPI_Aint sizeEx, lb;

    MPI_Type_get_extent(MPI_SIZE_T, &lb, &sizeEx);

    for (int i = 1; i < 3; i++) {
        displacements[i] = i * sizeEx;
    }

    MPI_Type_create_struct(3, blocks, displacements, types, CMtype);
    MPI_Type_commit(CMtype);
}

/**
 *   @date 2018 Feb 26
 *   @brief Create MPI derived type corresponding to mateInfo
 *   @param[out] mate_type the MPI derived type
 *   @todo we exchange more field than we need for commodity, remove them for release.
 */

void createMateType(MPI_Datatype *mate_type) {
    
    int blocks[11] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};

    MPI_Datatype types[11] = {MPI_SIZE_T, MPI_SIZE_T, 
        MPI_SIZE_T, MPI_SIZE_T, MPI_SIZE_T, 
            MPI_SIZE_T, MPI_SIZE_T, MPI_SIZE_T, 
                MPI_SIZE_T, MPI_UNSIGNED, MPI_UNSIGNED };

    MPI_Aint displacements[11] = {0};
    MPI_Aint sizeEx, unintex, lb;

    MPI_Type_get_extent(MPI_SIZE_T, &lb, &sizeEx);
    MPI_Type_get_extent(MPI_UNSIGNED, &lb, &unintex);

    displacements[0] = 0;
    displacements[1] = displacements[0] + sizeEx;
    displacements[2] = displacements[1] + sizeEx;
    displacements[3] = displacements[2] + sizeEx;
    displacements[4] = displacements[3] + sizeEx;
    displacements[5] = displacements[4] + sizeEx;
    displacements[6] = displacements[5] + sizeEx;
    displacements[7] = displacements[6] + sizeEx;
    displacements[8] = displacements[7] + sizeEx;
    displacements[9] = displacements[8] + unintex;   // for valueFlag
    displacements[10] = displacements[9] + unintex;  // for pairnum   

    MPI_Type_create_struct(11, blocks, displacements, types, mate_type);
    MPI_Type_commit(mate_type);
}



/**
 * @date 2018 Mar 23
 * @brief Clone a read
 * @param[in] read a readArrWithExternal
 * @return a read cloned
 */

void cloneRead(readInfo *read, readInfo *clonedRead) {
    //readInfo *clonedRead = calloc(1, sizeof(readInfo));
    clonedRead->fingerprint = read->fingerprint;
    clonedRead->Qname   = strdup(read->Qname);
    if (read->umi) {
        clonedRead->umi = strdup(read->umi);
        if (!clonedRead->umi) MPI_Abort(MPI_COMM_WORLD, MPI_ERR_NO_MEM);
    }
    clonedRead->cigar   = strdup(read->cigar);
    clonedRead->mate_rank = read->mate_rank;
    clonedRead->readLb = read->readLb;
    clonedRead->readGroup = read->readGroup;
    clonedRead->readChromosome = read->readChromosome;
    clonedRead->mateChromosome = read->mateChromosome;
    clonedRead->d = read->d;
    clonedRead->checked = read->checked;
    clonedRead->check_with_bruck = read->check_with_bruck;
    clonedRead->external = read->external;
    clonedRead->isOpticalDuplicate = read->isOpticalDuplicate;
    clonedRead->coordPos = read->coordPos;
    clonedRead->unclippedCoordPos = read->unclippedCoordPos;
    clonedRead->coordMatePos = read->coordMatePos;
    clonedRead->phred_score = read->phred_score;
    clonedRead->pairPhredScore = read->pairPhredScore;
    clonedRead->valueFlag = read->valueFlag;
    clonedRead->indexAfterSort = read->indexAfterSort;
    clonedRead->mateIndexAfterSort = read->mateIndexAfterSort;
    clonedRead->physicalLocation = read->physicalLocation;
    clonedRead->orientation = read->orientation;
    clonedRead->pair_num = read->pair_num;

    //return clonedRead;
}

/**
 * @date 2018 Apr 12
 * @brief Compute orientation (reverse strand x first/second in pair) for a given read
 * @param[in] read1 first read in one pair
 * @param[in] isPaired read is paired ?
 * @note Documentation in MarkDuplicates (function getOrientationByte in class sam.util.ReadEnds) :
 *       Returns a single byte that encodes the orientation of the two reads in a pair.
 */

unsigned int getOrientation (readInfo *read, const int isPaired) {

    unsigned int readReverseStrand = readBits((unsigned int)read->valueFlag, 4);

    if (!isPaired) {
        //return readReverseStrand ? R : F;
        return readReverseStrand ? 1 : 0;
    } else {
        unsigned int mateReverseStrand = readBits((unsigned int)read->valueFlag, 5);

        int read1NegativeStrand = readReverseStrand;;
        int read2NegativeStrand = mateReverseStrand;;

        if (read1NegativeStrand) {
            if (read2NegativeStrand) {
                //return RR;
                return 4;

            } else {
                //return RF;
                return 5;
            }

        } else {
            if (read2NegativeStrand) {
                //return FR;
                return 3;

            } else {
                //return FF;
                return 2;
            }
        }
    }
}


unsigned int getOrientation_v2 (const int isPaired, unsigned int read_flag, unsigned int mate_flag) {

    unsigned int readReverseStrand = read_flag;

    if (!isPaired) {
        //return readReverseStrand ? R : F;
        return readReverseStrand ? 1 : 0;
    } else {
        unsigned int mateReverseStrand = mate_flag;

        int read1NegativeStrand = readReverseStrand;;
        int read2NegativeStrand = mateReverseStrand;;

        if (read1NegativeStrand) {
            if (read2NegativeStrand) {
                //return RR;
                return 4;

            } else {
                //return RF;
                return 5;
            }

        } else {
            if (read2NegativeStrand) {
                //return FR;
                return 3;

            } else {
                //return FF;
                return 2;
            }
        }
    }
}

/**
 * @date 2018 Apr 15
 * @brief Verify if a read is paired
 * @details Note that a read is not paired if its mate is unmapped according markDuplicate
 * @param[in] read
 */

inline int isPaired(readInfo *read) {
    unsigned int readPaired = readBits((unsigned int)read->valueFlag, 0);
    unsigned int mateUnmapped = readBits((unsigned int)read->valueFlag, 3);
    return readPaired && !mateUnmapped;

}
