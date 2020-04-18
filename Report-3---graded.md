# Report 3: ChIP-seq analysis

The goal of the last two practicals was to understand the genomic distribution of the histone mark H3K4me2 in third instar larvae of _Drosophila melanogaster_, and to examine whether it is a mark of active or inactive chromatin.

> (= ФェФ=)

First, a folder SASCHA_module3 was created.

**mkdir /nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module3/**

**cd /nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module3/**

> first steps for everything =]

## 1. ChIP-seq and input read quality 

Two datasets were used:

* Gene expression in Drosophila third instar larvar: [https://www.ncbi.nlm.nih.gov/Traces/study/?acc=ERP003471](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=ERP003471)

> species and genus names have to always be in _italics_ (or in evidence in some other way)

* H3K4me2 ChIP-seq: [https://trace.ncbi.nlm.nih.gov/Traces/sra/?study=SRP023385](https://trace.ncbi.nlm.nih.gov/Traces/sra/?study=SRP023385) 

> always give the links! that's super important! well done!

### Checking the quality of the ChIP-seq reads

The reads were downloaded and cleaned with Trimmomatic [1]. A link was made with the following command:

**ln -s /nfs/scistore03/vicosgrp/Bioinformatics_2019/SASCHA_module3/2-TrimmedReads/SRR&ast; .**

> why did you create this link?

One of the steps of C*H*IP-Seq protocol is a fragmentation of DNA. Since it is not a truly random process, it is required to have a control (*the* <del>an</del> 'input' sample) for each ChIP-Seq experiment. An DNA sample is one that has been cross-linked and sonicated but not immuno-precipitated.

> why do you need to sonicate the DNA? what's the difference between the control and the experimental smaple?

fastqc [2] files were obtained for each. They were in the folder **/nfs/scistore03/vicosgrp/Bioinformatics_2019/BV_module3/3-FastQC/**

![SRR869918_trimmed](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/SRR869918_trimmed_fastqc.png)

**Figure 1. Per base sequence quality SRR869918_trimmed [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/SRR869918_trimmed_fastqc.html)**

> awesome! ƸӜƷ

![SRR869919_trimmed](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/SRR869919_trimmed_fastqc.png)

**Figure 2. Per base sequence quality SRR869919_trimmed [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/SRR869919_trimmed_fastqc.html)**

![SRR869920_trimmed](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/SRR869920_trimmed_fastqc.png)

**Figure 3. Per base sequence quality SRR869920_trimmed [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/SRR869920_trimmed_fastqc.html)**

![SRR869921_trimmed](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/SRR869921_trimmed_fastqc.png)

**Figure 4. Per base sequence quality SRR869921_trimmed [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/SRR869921_trimmed_fastqc.html)**

> awesome figures! ƸӜƷ ƸӜƷ ƸӜƷ

## 2. Preparation and filtering of BAM alignments 

### Alignment of reads to the genome

The _D. melanogaster_ genome was downloaded from [www.ensembl.org](www.ensembl.org) with the following command:

**wget ftp://ftp.ensembl.org/pub/release-99/fasta/drosophila_melanogaster/dna/Drosophila_melanogaster.BDGP6.28.dna.chromosome.*.fa.gz**

> <3

To decompress the chromosome gzipped files so that bowtie2 can use them, and concatenate them into a single file the following command was used (the output was sent to the file DrosophilaChromosomes.fa):

**zcat Drosophila_melanogaster.BDGP6.28.dna.chromosome.*.fa.gz > DrosophilaChromosomes.fa**

Bowtie 2 [3] is an ultrafast and memory-efficient tool for aligning sequencing reads to long reference sequences. 

> great and short description of the program and why to use it

[bowtie2_index.sh](https://github.com/agreshno/bioinf/blob/master/report3/bowtie2_index.sh) - to index the genome

[bowtie2_align.sh](https://github.com/agreshno/bioinf/blob/master/report3/bowtie2_align.sh) - to create the alignment

> I really like that you link your own scripts. That's super smart =]

### Keeping only uniquely mapped reads <del>reads</del>

Some reads have the expression "XS:i:" in their alignment - this means that they map to more than a single place in the genome, which could lead to problems when calling peaks. These reads were removed by telling grep to select only lines that DO NOT (-v) match "XS:i:". 

rm_mult_map.sh - to remove reads which map to more than a single place in the genome.

### Removal of PCR duplicates 

Another common problem that can lead to false positives in the presence of read duplicates that result from over-amplification during the library preparation. 

> great

Picard [4] is a program that can manipulate SAM and BAM files. Here, we will first create a BAM file that has the aligned reads sorted by coordinate on the chromosomes. Picard will then use this sorted BAM alignment to remove PCR duplicates, and store the remaining reads in a new BAM file. [picard.sh](https://github.com/agreshno/bioinf/blob/master/report3/picard.sh) script was used.

For each library Non-Redundant Fraction (NRF) was calculated:

NRF = Number of distinct uniquely mapping reads (i.e. after removing duplicates) / Total number of reads

> great explanation! Always explain what acronyms mean =]

**Table 1. Parameters of the used sequences**
Library | Total | Duplicates | NRF | Complexity [[5](https://www.encodeproject.org/data-standards/terms/#library)]
-|-|-|-|-
SRR869918 | 12530516 | 631231 | 0.95 | Ideal
SRR869919 | 14678512 | 793342 | 0.95 | Ideal
SRR869920 | 13745749 | 2678778 | 0.81 | Compliant
SRR869921 | 13715200 | 2699931 | 0.80 | Compliant

## 3. Peak calling and annotation

### Merge two BAM files into one 

We have two replicates per sample, and we will merge the BAM files for the two controls and the two replicates and get a single set of peaks.

[picard_merge.sh script was used.](https://github.com/agreshno/bioinf/blob/master/report3/picard_merge.sh)

### Call peaks

The program MACS2 [6] to call peaks from the input and the ChIP-seq BAM files was used. 

**Table 2. Options used in macs2.sh script**
Option | Meaning
-|-
-t | treatment (ChIP-seq) BAM file
-c | control (input) BAM file
-f | format
-g | genome size (dm = Drosophila melanogaster)
-n | name to give the output files
-q | false discovery rate

[macs2.sh](https://github.com/agreshno/bioinf/blob/master/report3/macs2.sh) was used. It produced four output files.

**Table 3. Output files produced by macs2**
Name of the output file | Content
-|-
H3K4me2_chip_model.r  | a summary figure of how peaks were estimated from the positive and negative strand reads
H3K4me2_chip_peaks.narrowPeak | a list of peaks, containing the following columns: chromosome, start, end, peak_name, score, strand, fold_enrichment, -log10(p-value), -log10(q-value), relative_summit_position_to_start
H3K4me2_chip_summits.bed | a list of the peak, their summit, their location, and -log10(p-value
H3K4me2_chip_peaks.xls | a user-friendly version of each of the peaks

> this table is awesome!!!!!!!

Peaks were annotated w<del>h</del>ith [PAVIS](https://manticore.niehs.nih.gov/pavis2/) [7] (a tool for Peak Annotation and Visualization)

"Species/Genome Assembly/Gene Set:" option was set to "D. melanogaster Flybase R6.05."

> because it's the same version we used for mapping ;)

"The query peak file to be annotated:" H3K4me2_chip_peaks.narrowPeak

![pie plot](https://github.com/agreshno/bioinf/blob/master/report3/plots/pie_chart.png)

>**Figure 5. Distribution of peaks in relation to _gene region_**                                                         

As we can see from this pie plot the most of peaks came from coding regions (introns or exons).

> these are genic regions. By definition introns are non-coding.

We have obtained enrichment table from PAVIS: [algorithmic_shirt.txt](https://github.com/agreshno/bioinf/blob/master/report3/files/algorithmic_shirt.txt). 

Overall number of peaks is 10147.

## 4. Low and high expression genes

### Downloading RNA-Seq dataset

To download a dataset for analysis *the* script [download.sh](https://github.com/agreshno/bioinf/blob/master/report3/download.sh) was used. This is RNA-Seq data for _Drosophila_ embryo (SRA ID [ERX278741](https://www.ncbi.nlm.nih.gov/sra/ERX278741)).

Assessment of the quality of the reads was performed with a diagnostic tool FastQC. [fastqc.sh](https://github.com/agreshno/bioinf/blob/master/report3/fastqc.sh) script was created to perform the analysis.

![ERR305392_1_fastqc](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/ERR305392_1_fastqc.png)

**Figure 6. Per base sequence quality ERR305392_1 [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/ERR305392_1_fastqc.html)**

![ERR305392_2_fastqc](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/ERR305392_2_fastqc.png)

**Figure 7. Per base sequence quality ERR305392_2 [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/ERR305392_2_fastqc.html)**

> again, ti's great to have the quality plots =]

The program Trimmomatic was used to trim/remove low quality reads or reads that have adapter sequences in them [trimm.sh](https://github.com/agreshno/bioinf/blob/master/report3/trimm.sh) script was used.

To assess the quality of the reads after Trimmomatic [fastqc_paired.sh](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_paired.sh) script was used.

![ERR305392_1_paired_fastqc](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/ERR305392_1_paired_fastqc.png)

**Figure 8. Per base sequence quality ERR305392_1 after Trimmomatic [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/ERR305392_1_paired_fastqc.html)**

![ERR305392_2_paired_fastqc](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/plots/ERR305392_2_paired_fastqc.png)

**Figure 9. Per base sequence quality ERR305392_2 after Trimmomatic [Full report](https://github.com/agreshno/bioinf/blob/master/report3/fastqc_reports/ERR305392_2_paired_fastqc.html)**

As we can see the quality of the reads became much better after the processing with Trimmomatic.

> that's why we use it! \o/

### Download the transcriptome

_Drosophila melanogaster_ cDNA from Ensembl database was downloaded with the following command:

**wget ftp://ftp.ensembl.org/pub/release-99/fasta/drosophila_melanogaster/cdna/Drosophila_melanogaster.BDGP6.28.cdna.all.fa.gz**

> oh right, to write snipets of code you can use `` (and write the code inside =] this way it's looks nicer - and more pro)

### Indexing the transcriptome

Kallistro [8] program was used.

[kallistro_index.sh](https://github.com/agreshno/bioinf/blob/master/report3/kalistro_index.sh) - builds an index from a FASTA formatted file of target sequences

### Getting expression values

[kallistro_quant.sh](https://github.com/agreshno/bioinf/blob/master/report3/kalistro_quant.sh) - runs the quantification algorithm

First, a folder with all the Kallisto output files was created.

**mkdir KalResults**

A folder for the actual Kallisto result files was created with a command:

**mkdir KalFiles**

All the Kallisto results were moved to these folders with a command:

**mv /nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module3/ERR305392 KalFiles**

### Prepare expression files

To reveal the effect of H3K4me2 modification we need to create a list of high-expression and low-expression genes from a table with expression values per transcript.

First, we downloaded a table that has the correspondence between each transcript and its gene name by going to the Ensembl biomart: [http://www.ensembl.org/biomart/martview/](http://www.ensembl.org/biomart/martview/).

DATABASE: Ensembl Genes 99

DATASET: Drosophila melanogaster Genes (BDGP6.28)

**results** > export all results to file: **go**

The subsequent analysis was performed in R version 3.5.2.

### Peak annotation and gene expression

```R

#create new expression and gene naming tables

expression<-read.table("abundance.tsv", sep="\t", head=T)

genes<-read.table("mart_export.txt", sep="\t", head=T)

#create new table with both gene expression and gene name information

fulltable<-merge(expression, genes, by.x="target_id", by.y="Transcript.stable.ID")

#Select only columns 5 and 6 from our full table

tpm<- (fulltable[,c(6,5)])

#create a new table called gene expression, which only contains a single TPM per gene (the sum of all transcript TPMs for that gene)

geneexpression<-(aggregate(tpm$tpm, by=list(Gene=tpm$Gene.stable.ID), sum)) 

#use subset to make 4 new tables of gene names for no, low, medium or high expression genes

genes_noexp<-subset(geneexpression, x<1)$Gene

genes_low<-subset(geneexpression, (x>=1) & x<10)$Gene

genes_medium<-subset(geneexpression, (x>=10) & x<20)$Gene

genes_high<-subset(geneexpression, (x>=20) )$Gene

#output list of genes to text files using write.table

write.table(genes_noexp, file = "genes_noexp.txt", row.names=FALSE, col.names=F, quote=F)

write.table(genes_low, file = "genes_low.txt", row.names=FALSE, col.names=F, quote=F)

write.table(genes_medium, file = "genes_medium.txt", row.names=FALSE, col.names=F, quote=F)

write.table(genes_high, file = "genes_high.txt", row.names=FALSE, col.names=F, quote=F)

#let's make a new table called annotation from the text file large_governor.txt 

annotation<-read.delim("algorithmic_shirt.txt", head=T)

#first create separate tables for peaks that overlap 5'UTRs, CDS/exons, and introns, so that we can analyse them separately.

utr5<-unique(subset(annotation, Category=="5'UTR")[,c(5,6)])

cds<-unique(subset(annotation, Category=="Exon/CD")[,c(5,6)])

introns<-unique(subset(annotation, Category=="Intron")[,c(5,6)])

#Let's now create two tables with high and low expression:

low<-subset(expression, tpm<1)

high<-subset(expression, tpm>40)

low_utr<-dim(merge(low, utr5, by.x="target_id", by.y="Gene.ID"))[1]/dim(low)[1]

high_utr<-dim(merge(high, utr5, by.x="target_id", by.y="Gene.ID"))[1]/dim(high)[1]

low_cds<-dim(merge(low, cds, by.x="target_id", by.y="Gene.ID"))[1]/dim(low)[1]

high_cds<-dim(merge(high, cds, by.x="target_id", by.y="Gene.ID"))[1]/dim(high)[1]

low_intron<-dim(merge(low, introns, by.x="target_id", by.y="Gene.ID"))[1]/dim(low)[1]

high_intron<-dim(merge(high, introns, by.x="target_id", by.y="Gene.ID"))[1]/dim(high)[1]

#produce vector of values

bars<-data.frame(value = c(low_utr, high_utr, low_cds, high_cds, low_intron, high_intron),
                names = c('low_utr', 'high_utr', 'low_cds', 
                          'high_cds', 'low_intron', 'high_intron'))

#print barplot

barplot(bars$value,
       ylab="% of genes overlapping H3K4me2 peak",
       names=c('UTR', '', 'CDS', '', 'Intron', ''),
       space=c(1,0.2,1,0.2,1,0.2),
       col=c('red', 'blue'),
       legend("topleft", 
              legend = c("Low expression", "High expression"),
              col = c("blue", "red"), lty=1, lwd=10)
       )

```

> great! but this R commands would be even better in another script ;)

![Rbarplot.png](https://github.com/agreshno/bioinf/blob/master/report3/plots/Rbarplot.png)

**Figure 10. Low and high expression of genes overlapping with H3K4me2 mark.**

From this barplot we can see that H3K4me2 mark active regions.

> perfect

## 5. Average gene profiles

### Average gene profiles

We used NGSplot [9] to create average H3K4me2 binding gene profiles.

**Index the BAM files**

NGSplot requires indexed BAM files, which we produce using SAMtools (a program that can do all sorts of manipulations on SAM/BAM alignments). [bam_index.sh](https://github.com/agreshno/bioinf/blob/master/report3/bam_index.sh) script was used.

**Average counts around the TSS in the ChIP and input data**

> when you use an abreviaiton for the fiurst time *always* make clear what it means

[average_counts.sh](https://github.com/agreshno/bioinf/blob/master/report3/average_counts.sh) script was used.

**Table 4. Options used in average_counts.sh script**
Option | Meaning
-|-
G dm6 | use the _Drosophila melanogaster_ (version 6) genome as a reference
R tss | The plot will be centered at the transcription start site
L 3000 | the plot will show 3000bps before and after the TSS

![chip_av](https://github.com/agreshno/bioinf/blob/master/report3/plots/ChIP.tss.avgprof-1.png)

**Figure 11. ChIP-Seq average profile**

![input_av](https://github.com/agreshno/bioinf/blob/master/report3/plots/Input.tss.avgprof-1.png)

**Figure 12. Input average profile**

![input_heatmap](https://github.com/agreshno/bioinf/blob/master/report3/plots/Input.tss.heatmap-1.png)

**Figure 13. ChIP-Seq heatmap**

![chipseq_heatmap](https://github.com/agreshno/bioinf/blob/master/report3/plots/ChIP.tss.heatmap-1.png)

**Figure 14. Input heatmap**

As we can see from the comparison of the plots above, there is clear difference between the control and the actual ChIP-Seq signal.

> great

https://epigenie.com/guide-getting-started-with-chip-seq/

> was this website suposed to be linke dto somehting, amybe?

**Enrichment of H3K4me2 along the gene body**

[both_average_counts.sh](https://github.com/agreshno/bioinf/blob/master/report3/both_average_counts.sh) was used.

The job was canceled. The following output file was produced:

> when a job is canceled, it's because you canceled it. If it spontaniously stoped, it failed

```
Configuring variables...
Using database:
/mnt/nfs/clustersw/shared/ngsplot/2.61/database/dm6/dm6.ensembl.genebody.protein_coding.RData
Done
Loading R libraries.....Done
Analyze bam files and calculate coverageWarning messages:
1: In headerIndexBam(bam.list) :
 Aligner for: H3K4me2_chipseq.bam cannot be determined. Style of
standard SAM mapping score will be used. Would you mind submitting an issue
report to us on Github? This will benefit people using the same aligner.
2: In headerIndexBam(bam.list) :
 Aligner for: H3K4me2_input.bam cannot be determined. Style of
standard SAM mapping score will be used. Would you mind submitting an issue
report to us on Github? This will benefit people using the same aligner.
Warning message:
'isNotPrimaryRead' is deprecated.
Use 'isSecondaryAlignment' instead.
See help("Deprecated")
......................................................................................................................................sl$
srun: Job step aborted: Waiting up to 32 seconds for job step to finish.
slurmstepd-bigterra152: error: *** STEP 17939716.0 ON bigterra152 CANCELLED AT 2020-04-11T21:00:04 ***
slurmstepd-bigterra152: error: Exceeded job memory limit
.srun: error: bigterra152: task 0: Killed
```

I tried to rerun some of the previous steps but that didn't help. I think the possible solution could be starting from the very begging this practical and go through each step once again (because I didn't put my every mistake in the report).

> if you read the very last lines, it says you "exceeded job memory limit", this means all you have to do is give it more memory (in the #SBATCH mem=XG line increase X by 10G or something like that)

**H3K4me2 binding profile at high and low expression genes**

[high_low_counts.sh](https://github.com/agreshno/bioinf/blob/master/report3/high_low_counts.sh) was used.

![H3K4me2_av](https://github.com/agreshno/bioinf/blob/master/report3/plots/H3K4me2_highlow.avgprof-1.png)

**Figure 15. Average profile for H3K4me2 mark**

![H3K4me2_heatmap](https://github.com/agreshno/bioinf/blob/master/report3/plots/H3K4me2_highlow.heatmap-1.png)

**Figure 16. Heatmap for H3K4me2 mark**

As we can see from these plots, H3K4me2 associated with open/active chromatin. This result corresponds to what was found previously:

![H3K4me2_av](https://github.com/agreshno/bioinf/blob/master/report3/plots/1-s2.0-S0092867407006009-gr2_lrg.jpg) 

**Figure 17. C - average profile for H3K4me2 mark (form [[10](https://www.sciencedirect.com/science/article/pii/S0092867407006009#fig1)])**

### Sources:

> I love that you have references!!!

[1] - Bolger, A. M., Lohse, M., & Usadel, B. (2014). Trimmomatic: A flexible trimmer for Illumina Sequence Data. Bioinformatics, btu170.

[2] - Andrews, S. (2010). FastQC:  A Quality Control Tool for High Throughput Sequence Data [Online]. Available online at: http://www.bioinformatics.babraham.ac.uk/projects/fastqc/

[3] - Langmead B, Salzberg S. Fast gapped-read alignment with Bowtie 2. Nature Methods. 2012, 9:357-359.

[4] - 2018. Broad Institute, GitHub Repository. http://broadinstitute.github.io/picard/; Broad Institute

[5] - [Encode standards](https://www.encodeproject.org/data-standards/terms/#library)

[6] - Zhang et al. Model-based Analysis of ChIP-Seq (MACS). Genome Biol (2008) vol. 9 (9) pp. R137

[7] - W. Huang, R. Loganantharaj, B. Schroeder, D. Fargo, and L. Li. PAVIS: a tool for Peak Annotation and Visualization. Bioinformatics, 2013, doi:10.1093/bioinformatics/btt520

[8] - Near-optimal probabilistic RNA-seq quantification Bray N.L. Pimentel H. Melsted P. Pachter L. Nature Biotechnology, 2016 

[9] - Shen, L., Shao, N., Liu, X. et al. ngs.plot: Quick mining and visualization of next-generation sequencing data by integrating genomic databases. BMC Genomics 15, 284 (2014). https://doi.org/10.1186/1471-2164-15-284

[10] - [High-Resolution Profiling of Histone Methylations in the Human Genome](https://www.sciencedirect.com/science/article/pii/S0092867407006009#fig1)


***

Dear Sascha,

Just like with the other reports this was very good. It seems you were a bit lost in the beginning of the report/practical, if that was the case, feel free to let me know what was weird/wrong there. Apart from that everything was pretty clear and you did an awesome job.

Well done,
Julia

Item | Grade
-|-
Has title and author(s) (3-1) | 1
All figures and tables have captions (3-1) | 1
Captions are coherent and explain the figure/table (5-1) | 1
All questions proposed were answered (5-1) | 2
Text is well written and easy to read and understand (4-1) | 1
It is possible to re-do the steps to get final product (5-1) | 1
Submission until deadline (up to 0.7) | 0.7
Pretty pictures (up to 0.05) | 0.05
Well formatted text (up to 0.05) | 0.05
References (up to 0.1) | 0.1
Positive comments (up to 0.1) | 0.1
Other | made on GitHub!! +0.05
**Final Grade (5-1)** | ** 0.17 i.e. 1**