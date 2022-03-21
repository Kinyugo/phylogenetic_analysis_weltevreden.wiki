## Introduction
We used a nextflow pipeline from [nf-core bactmap](https://nf-co.re/bactmap) that mapped short reads from bacterial whole genome sequencing to a reference sequence, creating VCF files, making pseudogenomes based on high quality positions in the VCF files and optionally creating and alignment of the pseudogenomes.

It uses Singularity containers making results highly reproducible.

## Pipeline summary
![pipeline](https://raw.githubusercontent.com/nf-core/bactmap/1.0.0/docs/images/Bactmap_pipeline.png)

The pipeline is composed of the following steps:

1. Index reference fasta file ([`BWA index`](https://github.com/lh3/bwa))
2. Trim reads for quality and adapter sequence ([`fastp`](https://github.com/OpenGene/fastp))
3. Estimate genome size ([`mash sketch`](https://mash.readthedocs.io/en/latest/index.html))
4. Downsample fastq files ([`Rasusa`](https://github.com/mbhall88/rasusa))
5. Variant calling
    1. Read mapping ([`BWA mem`](https://github.com/lh3/bwa))
    2. Sort and index alignments ([`SAMtools`](https://sourceforge.net/projects/samtools/files/samtools/))
    3. Call and filter variants ([`BCFtools`](http://samtools.github.io/bcftools/bcftools.html))
    4. Convert filtered bcf to pseudogenome fasta ([`vcf2pseudogenome.py`](https://github.com/nf-core/bactmap/blob/dev/bin/vcf2pseudogenome.py))
6. Create alignment from pseudogenome by concatenating fasta files having first checked that the sample sequences are high quality([`calculate_fraction_of_non_GATC_bases.py`](https://github.com/nf-core/bactmap/blob/dev/bin/))
7. Remove recombination ([`Gubbins`](https://sanger-pathogens.github.io/gubbins/))
8. Extract variant sites from alignment ([`SNP-sites`](https://github.com/sanger-pathogens/snp-sites))
9. Construct phylogenetic tree ([`RAxML-NG`](https://github.com/amkozlov/raxml-ng))

## Pipeline Discussion

### Indexing the Reference genome
```bash
mkdir index
bwa index $options.args -p index/${fasta.baseName} $fasta 
echo \$(bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//' > ${software}.version.txt
```

### Quality and adapter training
```
```
