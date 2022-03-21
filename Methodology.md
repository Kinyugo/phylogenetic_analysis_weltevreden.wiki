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
```bash
[ ! -f  ${prefix}.fastq.gz ] && ln -s $reads ${prefix}.fastq.gz
        fastp \\
            --in1 ${prefix}.fastq.gz \\
            --out1 ${prefix}.trim.fastq.gz \\
            --thread $task.cpus \\
            --json ${prefix}.fastp.json \\
            --html ${prefix}.fastp.html \\
            $fail_fastq \\
            $options.args \\
            2> ${prefix}.fastp.log
        echo \$(fastp --version 2>&1) | sed -e "s/fastp //g" > ${software}.version.txt
```

### Estimating the genome size
```bash
 mash \\
        sketch \\
        $options.args \\
        -p $task.cpus \\
        -o ${prefix} \\
        -r $reads \\
        2> ${prefix}.mash_stats
 echo \$(mash --version 2>&1) > ${software}.version.txt
```

### Downsampling fastq files
```bash
rasusa \\
        $options.args \\
        --coverage $depth_cutoff \\
        --genome-size $genome_size \\
        --input $reads \\
        $output
echo \$(rasusa --version 2>&1) | sed -e "s/rasusa //g" > ${software}.version.txt
```
### SNPs calling
#### Mappping the reads
```bash
INDEX=`find -L ./ -name "*.amb" | sed 's/.amb//'`

bwa mem \\
        $options.args \\
        $read_group \\
        -t $task.cpus \\
        \$INDEX \\
        $reads \\
        | samtools view $options.args2 -@ $task.cpus -bhS -o ${prefix}.bam -

echo \$(bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//' > ${software}.version.txt
```

#### Sorting and indexing the alignments
```bash
samtools sort $options.args -@ $task.cpus -o ${prefix}.bam -T $prefix $bam
echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//' > ${software}.version.txt
```
```bash
samtools index $bam
echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//' > ${software}.version.txt
```

#### Calling and filtering the variants
```bash
echo "${meta.id}" > sample_name.list
bcftools mpileup \\
        --fasta-ref $fasta \\
        $options.args \\
        $bam \\
        | bcftools call --output-type v $options.args2 \\
        | bcftools reheader --samples sample_name.list \\
        | bcftools view --output-file ${prefix}.vcf.gz --output-type z $options.args3
tabix -p vcf -f ${prefix}.vcf.gz
bcftools stats ${prefix}.vcf.gz > ${prefix}.bcftools_stats.txt
echo \$(bcftools --version 2>&1) | sed 's/^.*bcftools //; s/ .*\$//' > ${software}.version.txt
```

```bash
bcftools filter \\
        --output ${prefix}.vcf.gz \\
        $options.args \\
        $vcf

echo \$(bcftools --version 2>&1) | sed 's/^.*bcftools //; s/ .*\$//' > ${software}.version.txt
```
#### Construction of a pseudogenome
```bash
vcf2pseudogenome.py  -r ${reference} -b ${vcf} -o ${meta.id}.fas
```

### Aligning from the pseudogenome
```bash
touch low_quality_pseudogenomes.tsv
touch aligned_pseudogenomes.fas
for pseudogenome in ${pseudogenomes}
do
    fraction_non_GATC_bases=\$(calculate_fraction_of_non_GATC_bases.py -f \$pseudogenome | tr -d '\\n')
    if awk 'BEGIN { exit !(\$fraction_non_GATC_bases < ${params.non_GATC_threshold}) }'; then
            cat \$pseudogenome >> aligned_pseudogenomes.fas
    else
            echo "\$pseudogenome\t\$fraction_non_GATC_bases" >> low_quality_pseudogenomes.tsv
    fi
done
reference2single_sequence.py -r ${reference} -o final_reference.fas
cat final_reference.fas >> aligned_pseudogenomes.fas

NUM_ALIGNMENT_GENOMES=\$(grep -c ">" aligned_pseudogenomes.fas)
```

### Removing the recombinations
```bash
run_gubbins.py \\
        --threads $task.cpus \\
        $options.args \\
        $alignment
echo \$(run_gubbins.py --version 2>&1) > ${software}.version.txt
```

### Extracting variant sites from the alignment
```bash
snp-sites \\
        $alignment \\
        > filtered_alignment.fas

echo \$(snp-sites -C $alignment) > constant.sites.txt

CONSTANT_SITES=\$(cat constant.sites.txt)

echo \$(snp-sites -V 2>&1) | sed 's/snp-sites //' > ${software}.version.txt
```

### Constructing a phylogenetic tree using RAxML
```bash
raxml-ng \\
        $options.args \\
        --msa $alignment \\
        --threads $task.cpus \\
        --prefix output

echo \$(raxml-ng --version 2>&1) | sed 's/^.*RAxML-NG v. //; s/released.*\$//' > ${software}.version.txt
```