# mpiMarkDup

This software allows the sorting and the marking of duplicates reads for high-throughput sequencing data after alignment from [SAM files](https://samtools.github.io/hts-specs/). `mpiMarkDup` relies on the [Message Passing Interface (MPI)](https://en.wikipedia.org/wiki/Message_Passing_Interface) standard to perform the parallelisation of the sorting processing over multiple cores and nodes of high performance computing clusters.

* [Installation](docs/INSTALL.md)
* [Documentation](docs/README.md)
* [Credits](#credits)
* [Acknowledgements](#acknowledgements)
* [Release notes](CHANGELOG.md)
* [Citation](#citation)

# Quick introduction

The programm sorts and markduplicates SAM files. 

The programm needs a power of two number of cores. \
The SAM files must contain at least one read group. \
The SAM files must have fix mate information. 

This programm has only been tested for short pair-end reads and upon whole genome. \
Its better if duplicates are balanced along the the entire genome. \
The total memory needed is approximately 2 times the SAM file size. \
It produces BGZF files for each chromosome present in the header and are
compatible with samtools. \
The programm markduplicates discordant reads and optical duplicates. \
Discordant reads are also marked in a separates BGZF file. 

To sort and mark duplicates using four MPI ranks:

```sh
mkdir -p marked
mpirun -n 4 mpiMarkDup input.sam marked -q 0 -d 1000 -v 4
```

For reads tagged with a **unique molecular identifier (UMI)**, add `-u RX`
if the barcode is stored in the `RX:Z:` SAM tag. This marks duplicates only
when the library, fragment endpoints, and UMI match. Without `-u`, mpiMarkDup
ignores UMI tags. See [UMI-aware duplicate marking](docs/README.md#umi-aware-duplicate-marking)
for input requirements and examples.

## Contacts

Contacts: [frederic.jarlier@curie.fr](mailto:frederic.jarlier@curie.fr])

