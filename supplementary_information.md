# Supplementary Information for “Genome assembly and gene annotation of Babesia ovis Israeli strain using PacBio HiFi sequencing”

*Guilherme Borges Dias, Gisele Albuquerque, Hannes Yngve, Monica L. Mazuz, Ana Domingos, Sandra Antunes*

The following document provides the command line arguments used in all computational analyses mentioned in the Methods and Technical validation sections of the manuscript. For each section, the software versions, command line, and additional comments are provided where applicable.

## PacBio Data Downsampling

- seqtk v1.3-r106

```bash
seqtk sample -s2 ${READS} 0.1 > bovis_sample0.1.fastq
```

## K-mer-based genome properties

- FastK v1.1.0
- GeneScopeFK v1.0.0

```bash
FastK -t1 -P. -T16 -k21 -N${PREFIX}_K21 ${READS}
Histex -G ${PREFIX}_K21.hist > ${PREFIX}_K21.histex.tbl
GeneScopeFK.R -i ${PREFIX}_K21.histex.tbl \
 -o ${PREFIX}.K21 \
 -k 21 \
 -p 1 --verbose
```

## Genome assembly

```bash
hifiasm -o bovis_0.1 -t 16 ${READS}
awk '/^S/{print ">"$2;print $3}' \
 bovis_0.1.bp.p_ctg.gfa > bovis_0.1.p_ctg.fa
```

## Contamination screening and filtering

- Blobtoolkit v4.1.7

```bash
bash blobtools.sh blobtools.config.sh
blobtools filter --json ${LIST} --fasta ${ASM} \
 --output ${OUTDIR} ${BLOBDIR}
```

Note: the files blobtools.sh and blobtools.config.sh are available on github at: [https://github.com/gbdias/b_ovis_supplementary_code](https://github.com/gbdias/b_ovis_supplementary_code)

## Genome annotation

- RepeatModeler v2.0.2a
- RepeatMasker v4.1.5
- BRAKER v3.0.3
- Nextflow v22.10.6.5843
- Pipelines-nextflow (subworkflow functional_annotation) v2.0.0
- tRNAscan-SE v2.0.12
- Barrnap v0.9

```bash
# repeat masking
RepeatModeler -database ${DB} -engine ncbi -pa 16
RepeatMasker -dir . -gff -u -no_is -xsmall -e ncbi -lib ${LIBRARY} -pa 16 genome.fasta
# structural annotation
braker.pl --genome="$genome" --prot_seq=${protein} \
 --workingdir=${PWD} --gff3 --threads=16 \
 --verbosity=3 --nocleanup --species=bov_bra_p
# functional annotation
nextflow run /home/guibo205/git/NBIS/pipelines-nextflow \
  -profile singularity,nbis -params-file params.yml \
  -with-report report.html -with-trace -resume
# non-coding RNAs annotation
tRNAscan-SE -E --gff trnas.gff --thread 16 ${GENOME}
barrnap --kingdom euk ${GENOME} > rrnas.gff
```

The params.yml file used in the functional annotation pipeline is the following:

```bash
subworkflow: 'functional_annotation'
genome: 'bovis_0.1_final_fold.fa'
gff_annotation: '/path/to/braker.gff3'
blast_db_fasta: '/databases/uniprot/2022-12/uniprot_sprot.fasta'
outdir: 'results'
merge_annotation_identifier : 'BOVIS'
```

## Apicoplast assembly and annotation

- Minimap2 2.24-r1122
- Samtools 1.7
- MBG v1.0.16
- Awk v5.1.0
- Wtdbg2 v2.5
- Bedtools v2.26.0
- Sed 4.4
- Prokka v1.14.6

```bash
# MBG parameters
KMER=2501
WIN=2470
MINK=10
MINU=50

# map reads to apicoplast contig
minimap2 -ax map-hifi --secondary=no \
    -t ${SLURM_NPROCS} ptg000012c.fa \
    ${READS} > mapped_reads.sam

# extract mapped reads
samtools fasta -@ ${SLURM_NPROCS} -F4 -F0x800 \
    mapped_reads.sam > mapped_reads.fasta

# assemble reads
MBG -i mapped_reads.fasta -o apc.gfa -k ${KMER} \
 -w ${WIN} -a ${MINK} -u ${MINU} -t 8
awk '/^S/{print ">"$2;print $3}' apc.gfa > apc.fasta

# map reads to apicoplast assembly
minimap2 -t ${SLURM_NPROCS} -ax map-hifi \
 -r2k apc.fasta mapped_reads.fasta |\ 
 samtools sort -@4 > apc.bam
samtools view -F0x900 apc.bam > apc_f.bam

# polish (consensus)
wtpoa-cns -t ${SLURM_NPROCS} -d apc.fasta \
 -i apc_f.bam -fo apc.cns.fasta

# rotate sequence
echo -e "1\t9191\t34948\n1\t0\t9191" > apc.bed
bedtools getfasta -fi apc.fasta -bed apc.bed |\
 awk '$1 !~ /^>/' | tr -d '\n' > apc_flip.fasta
sed -i '1i>apc' apc_flip.fasta

# annotate with Prokka
prokka --outdir ${OUTDIR} --force --prefix bovis_apc \
 --addgenes --locustag BOVISAPC --increment 10 --gffver 3 \
 --centre IHMT --compliant --genus Babesia --species ovis \
 --gcode 11 apc.fasta --proteins bovis_jp_apc.gb
```

## Mitochondria assembly and annotation

- Minimap2 2.24-r1122
- Samtools 1.7
- MBG v1.0.16
- Awk v5.1.0
- Mitofinder v1.4.2

```bash
# map reads to reference mtdna
minimap2 -ax map-hifi --secondary=no \
 -t ${SLURM_NPROCS} bbovis_mtdna.fa \
 ${READS} > mapped_reads.sam
# extract mapped reads
samtools fasta -@ ${SLURM_NPROCS} -F4 -F0x800 \
    mapped_reads.sam > mapped_reads.fasta
# assemble mapped reads
MBG -i mapped_reads.fasta -o mtdna.gfa -k 401 -w 170 -a 10 -u 50 -t 8
awk '/^S/{print ">"$2;print $3}' mtdna.gfa > mtdna.fasta
# annotate assembly
mitofinder -a ../mtdna.fasta -r ../bbovis_mtdna.gb \
 -p ${SLURM_NPROCS} -t trnascan --adjust-direction \
 -o 4 -j annotation_mtdna --new-genes --max-contig-size 10000
```

## Orthofinder

- AGAT v1.4.0
- Orthofinder v2.5.5

```bash
for i in seqs/ncbi_dataset/data/GC*_*
do
    j=$(basename ${i})
    echo "Processing ${j}"
    k=$(awk -v key=${j} '$3 == key { print $1 }' FS='\t' specs.tsv)
    agat_sp_separate_by_record_type.pl --gff seqs/ncbi_dataset/data/${j}/genomic.gff -o analysis/${j}
    agat_sp_keep_longest_isoform.pl --gff analysis/${j}/mrna.gff -o analysis/${j}/${j}_mrna_longest.gff
    agat_sp_extract_sequences.pl -g analysis/${j}/${j}_mrna_longest.gff -f seqs/ncbi_dataset/data/${j}/*_genomic.fna -p -o analysis/${j}/${k}.faa
done

mkdir prots
cp analysis/*/*.faa prots/
cp seqs/bovis/bovis_mrna_longest.faa prots/
orthofinder -f prots
```

## Telomere identification

- ucsc-fasize v482
- Awk v20200816
- tidk v0.2.31
- teloview v0.1.0-alpha ([https://github.com/gbdias/teloview](https://github.com/gbdias/teloview))

```bash
faSize -detailed ${ASM} | awk '{print $1,0,$2}' OFS='\t' > genome.bed
tidk search -s TAACC -o telo -d $PWD -e bedgraph ${ASM}
```

The resulting BED and bedgraph files were uploaded to teloview for visualisation.

## Jupiter plot (Circos Consistency Plot)

- Jupiter v1.1
- Minimap2 v2.26

```bash
jupiter name=bovis fa=$B_OVIS ref=$GENOME ng=100 minBundleSize=10000 maxGap=25000 labels=both gScaff=25000 t=16
```

## Benchmarking Universal Single-Copy Orthologs (BUSCO)

- BUSCO v5.4.6

```bash
busco -i ${INPUT} -o ${PREFIX} -m ${MODE} \
 -l apicomplexa_odb10 --download_path ${BUSCODB} \
 -c ${SLURM_NPROCS}
```
