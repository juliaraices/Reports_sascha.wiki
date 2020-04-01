# Practical 3: Gene expression (Part 1)

#> 1

First, a folder **SASCHA_module2** was created. 

**mkdir /nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module2/**

**cd /nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module2/**

>again, I really like that you write all the steps! It will be super useful if/when you get back to this =]

## Part I. Estimation of gene expression and detection of differentially expressed transcripts

### Sequencing reads

**Table 1. Reads used in the analysis** 

Phenotype | SRA ID
-|-
DDT-resistant (91-R)| SRR5311882, SRR5311883, SRR5311884
DDT-susceptible (91-C)| SRR5311881, SRR5311880, SRR5311879

> perfect1 always provid the SRA ids ʕっ•ᴥ•ʔっ

Reads were pre-downloaded on the cluster and then simply copied with the following command:

**ln -s /nfs/scistore03/vicosgrp/Bioinformatics_2020/BV_module2/1-Reads/&ast;fastq .**

> do you remember what that command does? Why did we use it?

To find these reads in SRA archive I would go with the following inquiry:

**((transcriptomic[Source]) AND Drosophila melanogaster[Organism]) AND DDT**

> why not use their SRA ids and look for it in the SRA (Short Read Archive)?

However, I could not find the reads which were used in the analysis. But I found alternatives ([SRX1563253](https://www.ncbi.nlm.nih.gov/sra/SRX1563253[accn]), [SRX1542109](https://www.ncbi.nlm.nih.gov/sra/SRX1542109[accn])) which could be a replacement for these reads.

> cool! (⌐■_■)

To find these reads in SRA we can also simply extract SRA id from the article [4].

> exactly! \o/

**Short description of the samples:** we compared gene expression between two strains of _Drosophila melanogaster_: 91-R - DDT resistant flies and 91-C - DDT susceptible flies. The 91-R strain has been continually selected by maintaining the flies in a colony bottle with the presence of a 150-mg DDT/filter paper disk while 91-C was maintained without any exposure to DDT.  A total of 1,000 5-day-old _D.melanogaster_ flies (500 male and 500 female), not exposed to DDT within that generation, were pooled for each of three biological replicates per strain. Total RNA was extracted from each pool using the Qiagen RNeasy Maxi Kit according to the manufacturer’s instructions. Bidirectional Illumina RNA-seq libraries were constructed from each pool, and 160-bp paired-end (PE) sequence read data generated on an Illumina HiSeq 2500. [4]

> ※\(^o^)/※

**Download the transcriptome**

_Drosophila melanogaster_ cDNA from ensembl database was downloaded with the following command:

**wget ftp://ftp.ensembl.org/pub/release-99/fasta/drosophila_melanogaster/cdna/Drosophila_melanogaster.BDGP6.28.cdna.all.fa.gz**

> you can write code using ``` before and after it, to have the code in evidence:

```
it will look like this
```

## Quantification of expression

[kallisto](https://pachterlab.github.io/kallisto/about) is a program for quantifying abundances of transcripts from bulk and single-cell RNA-Seq data, or more generally of target sequences using high-throughput sequencing reads. [5]

> I really love that you explain what the programs do. This is really useful for you and anyone who might read your reports/pipelines

### Indexing the transcriptome

[kallistro_index.sh](https://github.com/agreshno/bioinf/blob/master/kallistro_index.sh) - builds an index from a FASTA formatted file of target sequences

> you can also add a annotation files to the index ;)

[kallistro_quant.sh](https://github.com/agreshno/bioinf/blob/master/kallistro_quant.sh) - runs the quantification algorithm

## 2. SRA exploration 

a. What genes are more highly expressed in the tongue of the panda than in its liver?

**Table 2. Results of the search in SRA db**

SRA inquiry | Output | SRA IDs | Sample description | # Mbases
-|-|-|-|-
((Ailuropoda melanoleuca[Organism]) AND transcriptomic[Source]) AND tongue | [Output1](https://www.ncbi.nlm.nih.gov/sra/?term=((Ailuropoda+melanoleuca%5BOrganism%5D)+AND+transcriptomic%5BSource%5D)+AND+tongue) | SRX1208772 | RNA-Seq of giant panda: tongue | 78890
((Ailuropoda melanoleuca[Organism]) AND transcriptomic[Source]) AND liver | [Output2](https://www.ncbi.nlm.nih.gov/sra/?term=((Ailuropoda+melanoleuca%5BOrganism%5D)+AND+transcriptomic%5BSource%5D)+AND+liver) | SRX1208869 | RNA-Seq of giant panda: liver | 78890

> how would you go about answering that question with this data?

b. What genes are transcribed by the early embryo of Drosophila? 

**Table 3. Results of the search in SRA db**

SRA inquiry | Output | SRA IDs | Sample description | # Mbases
-|-|-|-|-
((Drosophila[Organism]) AND transcriptomic[Source]) AND early embryo AND cDNA | [Output3](https://www.ncbi.nlm.nih.gov/sra/?term=((Drosophila%5BOrganism%5D)+AND+transcriptomic%5BSource%5D)+AND+early+embryo) | ERX1400183 |  Ultra-deep sequencing of ribosome-associated poly-adenylated RNA in early Drosophila embryo; Cytosolic RNA | 45610

**A short remark.** I first started with the following inquiry:

((((Drosophila[Organism]) AND transcriptomic[Source]) AND early embryo) AND strained library) AND GRO-Seq 

But no samples were found. So I gradually reduced my search inquiry to the one in the table. Then I found three samples: ERX1400183 (cytosolic RNA), ERX1400184 (ribosome RNA), ERX1400185 (ribosome RNA). I chose the cytosolic sample.

> perfect, sometimes this is the best approach, mainly if you are trying to find very specific datasets =]

## 3. Detection of differentially expressed genes using Sleuth

### 3.1 Organization of the Kallisto Results obtained by each group

First, a folder with all the Kallisto output files was created.

**mkdir KalResults**

In that folder a [hiseq_info.txt](https://github.com/agreshno/bioinf/blob/master/report2/hiseq_info.txt) file containing info that explains what each SRA sample corresponds to was created. The following command was used:

**pico hiseq_info.txt**

A folder for the actual Kallisto result files was created with a command:

**mkdir KalFiles**

All the Kallisto results were moved to these folders with a command:

**mv /nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module2/SRR53118**&ast;**[0-9] KalFiles**

Now we have one folder of Kallisto results for each of the 6 libraries.

### 3.2 Running Sleuth to obtain differentially expressed genes

Sleuth is an R package that uses the Kallisto output to detect differentially expressed genes. 

To use R the following commands were used:

**module load R/3.5.2**

**R**

`#These are the R commands for running Sleuth`

`#First, load the pre-installed Sleuth Library`

`library("sleuth")`

`#set directory of Kallisto Results`

`base_dir <- "/nfs/scistore03/vicosgrp/Bioinformatics_2020/SASCHA_module2/KalResults"`

`sample_id <- dir(file.path(base_dir, "KalFiles"))`

`kal_dirs <- sapply(sample_id, function(id) file.path(base_dir, "KalFiles", id))`

`#give sample information`

`s2c <- read.table(file.path(base_dir, "hiseq_info.txt"), header = TRUE, stringsAsFactors=FALSE)`

`s2c <- dplyr::select(s2c, sample = run_accession, condition)`

`s2c <- dplyr::mutate(s2c, path = kal_dirs)`

`print(s2c)`

![print(s2c)_output](https://github.com/agreshno/bioinf/blob/master/report2/print(s2c)_output.png)

`#run Sleuth`

`so <- sleuth_prep(s2c, extra_bootstrap_summary = TRUE)`

`so <- sleuth_fit(so, ~condition, 'full')`

`so <- sleuth_fit(so, ~1, 'reduced')`

`so <- sleuth_lrt(so, 'reduced', 'full')`

`#Output the results to tables to be used later`

`#Sleuth produces two kinds of tables, one with q-values, another with the summary of expression values`

`results_table <- sleuth_results(so, 'reduced:full', test_type = 'lrt')`

`SummaryKallisto_table<- sleuth_to_matrix(so, "obs_norm", "tpm")`

`#print these tables to text files`

`write.table(results_table, file = "DEtranscripts_DDT.txt")`

`write.table(SummaryKallisto_table, file = "KallistoSummary_transcripts.txt")`


> this can be in a script file in you github project folder, it doesn't have to be in the wiki (ﾉ◕ヮ◕)ﾉ*:・ﾟ✧


This code created files with transcript expression [DEtranscripts_DDT.txt](https://github.com/agreshno/bioinf/blob/master/report2/DEtranscripts_DDT.txt) and [KallistoSummary_transcripts.txt](https://github.com/agreshno/bioinf/blob/master/report2/KallistoSummary_transcripts.txt) differentially expressed transcripts. 

First, the biomart function of biocLite was used to get the gene names corresponding to each transcript in our cDNA file.

> this next codes can also be a small script in your project folder ;)

`#retrieve gene names from Biomart`

`mart <- biomaRt::useMart(biomart = "ENSEMBL_MART_ENSEMBL",  dataset = "dmelanogaster_gene_ensembl",  host = 'ensembl.org')`

`t2g <- biomaRt::getBM(attributes = c("ensembl_transcript_id", "ensembl_gene_id",    "external_gene_name"), mart = mart)`

`t2g <- dplyr::rename(t2g, target_id = ensembl_transcript_id,  ens_gene = ensembl_gene_id, ext_gene = external_gene_name)`

Next, Sleuth was re-run with the aggregation_column = 'ens_gene' option.

> what's the difference between this run and the one before?

`#run Sleuth for whole genes`

`so_genes <- sleuth_prep(s2c, ~condition, target_mapping = t2g, aggregation_column = 'ens_gene', gene_mode = TRUE, extra_bootstrap_summary = TRUE)`

`so_genes <- sleuth_fit(so_genes, ~condition, 'full')`

`so_genes <- sleuth_fit(so_genes, ~1, 'reduced')`

`so_genes <- sleuth_lrt(so_genes, 'reduced', 'full')`

`#Output the results to tables to be used later`

`sleuth_table <- sleuth_results(so_genes, 'reduced:full', 'lrt', show_all = FALSE)`

`write.table(sleuth_table, file = "DEgenes_DDT.txt")`

`kallisto_table<-sleuth_to_matrix(so_genes, "obs_norm", "tpm")`

`#First column are gene names`

`SummaryTPM <- cbind(rownames(kallisto_table), data.frame(kallisto_table, row.names=NULL))`

`colnames(SummaryTPM)[1] <- "gene"`

`write.table(SummaryTPM, file = "ExpressionSummary_DDT.txt")`

`#put together a last table that has both the qvalues and the expression values`

`final<-merge(sleuth_table, SummaryTPM, by.x="target_id", by.y="gene")`

`write.table(final, file = "DEgenes_expression_DDT.txt")`

![sleuth_table](https://github.com/agreshno/bioinf/blob/master/report2/sleuth_table.png)

Now results are saved in three tables called [DEgenes_DDT.txt](https://github.com/agreshno/bioinf/blob/master/report2/DEgenes_DDT.txt), [ExpressionSummary_DDT.txt](https://github.com/agreshno/bioinf/blob/master/report2/ExpressionSummary_DDT.txt) and [DEgenes_expression_DDT.txt](https://github.com/agreshno/bioinf/blob/master/report2/DEgenes_expression_DDT.txt).

`#tell R to produce a pdf file called Gene_1.pdf`

`pdf("Gene_1.pdf", width=14, height=7)`

`#use Sleuth's plotting command (#1 result)`

`plot_bootstrap(so_genes, "FBgn0053105", units = "scaled_reads_per_base", color_by = "condition")`

`#tell R that your pdf is ready`

`dev.off()`

This command produced [Gene_1.pdf](https://github.com/agreshno/bioinf/blob/master/report2/Gene_1.pdf) file.

![FBgn0053105](https://github.com/agreshno/bioinf/blob/master/report2/FBgn0053105.png)
**Figure 1. Difference between expression of FBgn0053105 in DDT resistant and DDT susceptible lines.**

> great! what can you tell about the samples from this plot?

`#tell R to produce a pdf file called Gene_2.pdf`

`pdf("Gene_2.pdf", width=14, height=7)`

`#use Sleuth's plotting command (#2 result)`

`plot_bootstrap(so_genes, "FBgn0013772", units = "scaled_reads_per_base", color_by = "condition")`

`#tell R that your pdf is ready`

`dev.off()`

This command produced [Gene_2.pdf](https://github.com/agreshno/bioinf/blob/master/report2/Gene_2.pdf) file.

![FBgn0053105](https://github.com/agreshno/bioinf/blob/master/report2/FBgn0013772.png)
**Figure 2. Difference between expression of FBgn0013772 in DDT resistant and DDT susceptible lines.**

> why did you choose this gene? Was it expressed in any particular manner? (or maybe differentialy expressed...?)

`#tell R to produce a pdf file called Gene_3.pdf`

`pdf("Gene_3.pdf", width=14, height=7)`

`#use Sleuth's plotting command (#2 result)`

`plot_bootstrap(so_genes, "FBgn0283433", units = "scaled_reads_per_base", color_by = "condition")`

`#tell R that your pdf is ready`

`dev.off()`

This command produced [Gene_3.pdf](https://github.com/agreshno/bioinf/blob/master/report2/Gene_3.pdf) file.

![FBgn0053105](https://github.com/agreshno/bioinf/blob/master/report2/FBgn0283433.png)
**Figure 3. Difference between expression of FBgn0053105 in DDT resistant and DDT susceptible lines.**

> same question as for figure 2 =]

# Practical 4: Gene expression (Part 2)

## 1. Files for work

**Table 4. Files for work**

Content | File
-|-
A list of transcripts and their respective p-values for differential expression between 91-R and 91-C Drosophila lines | DEtranscripts_DDT.txt
A table containing the normalized expression and counts result for each transcript | KallistoSummary_transcripts.txt
A list of genes and their respective p-values for differential expression between 91-R and 91-C Drosophila lines | DEgenes_DDT.txt 
A table containing the normalized expression and counts result for each genes | ExpressionSummary_DDT.txt
A final table that contains both the normalized expression and the q-values for differential expression | DEgenes_expression_DDT.txt

> what's the difference between p-values and q-values?

## 2. Overview of the expression data

### 2.1 Distribution of the expression value
 Won't it occupy more than i need? is it a good strategy to use? 
To check the distribution of the expression value R/3.5.2 was used. 

This is the code for creating a box plot:

`#create new table called "ddt" from a text file containing our previous results`

`ddt<-read.table("DEgenes_expression_DDT.txt", head=T, sep=" ")`

`#we want to output to a pdf file called Boxplot1.pdf`

`pdf("Boxplot1.pdf", width=14, height=7)`

`#Select only column 14-19 and put them in a new table called "ddt_vals"`

`ddt_vals<- (ddt[,c(14,15,16,17,18,19)])`

`#draw boxplot for each column of ddt_vals, after applying a log2 transformation`

`boxplot(log2(ddt_vals), outline=F, notch=F, col=rainbow(6), ylab="Log2(TPM)") `

![Boxplot1](https://github.com/agreshno/bioinf/blob/master/report2/Boxplot1.png)
**Figure 4. Box-plot of the distributions of RNA-seq datasets for each sample.**

> 	─=≡Σ((( つ◕ل͜◕)つ

On this plot we have distributions of the expression value for different samples. As we can see, mean values for all of our sample are on the same level, which indicates that normalization worked well and we can compare gene expression values between samples.

> (☞ﾟヮﾟ)☞

### 2.2 Correlation of replicates and heatmap 

#print correlation of all columns in the table "ddt"

`cor(ddt_vals, method="pearson")`

`![cor](https://github.com/agreshno/bioinf/blob/master/report2/cor.png)`

All of the values are bigger than 0.9. This results also entitles us to compare values between samples.

`#store list of colors in variable "crazycols" `

`crazycols<-c("lightgreen", "lightgreen", " lightgreen", " grey42", " grey42", " grey42")`

`#we want to output to a pdf file called Heatmap.pdf`

`pdf("Heatmap.pdf", width=10, height=10)`

 `#tell R to use the library gplots`

`library(gplots)`

`#draw the heatmap`

`heatmap.2(cor(ddt_vals, method="pearson"), col= colorRampPalette(c("blue", "white", "red", "firebrick4"))(15), ColSideColors=crazycols, RowSideColors = crazycols, scale="none", symm=T, margins = c(15,15), key=T, trace="none")`

![heatmap](https://github.com/agreshno/bioinf/blob/master/report2/Heatmap.png)
**Figure 5. Heatmap of correlation matrix showing correlation coefficients between samples.**

The potential candidate for resequencing could be SRR5311884, as it didn't form a cluster with SRR5311883 and SRR5311882 as expected. Three other samples (SRR5311879, SRR5311880 and SRR531181) formed a cluster, which makes sense since they are all replicates of 91-C strain.

> great choice and explanation

## 3. Differential gene expression

### 3.1 Overview of genes with significant differential expression

`#select all genes with a q-value below 0.05, and put them in a new table called "significant"`

`significant<-(subset(ddt, qval<0.05))`

`head(significant)`

![significant](https://github.com/agreshno/bioinf/blob/master/report2/significant.png)

`#dim gives the number of rows and columns of a table`

`dim(significant)`

![dim](https://github.com/agreshno/bioinf/blob/master/report2/dim.png)

We can see that there are 1562 significantly different genes.

> *significantly differentialy expressed
> I know it's a weird sentence, but it's the right one >.<

The names of all significant genes were printed in the file [significant_genes.txt](https://github.com/agreshno/bioinf/blob/master/report2/significant_genes.txt) with the following code:

`#print all gene names in significant`

`sink("significant_genes.txt")`

`print(significant$target_id)`

`sink()`

For analysis of the genes data base [www.flymine.org](www.flymine.org) was used.

First, a list of genes was created (Analyse -> advanced -> Choose file (significant_genes.txt) -> Create List -> Save a List of Genes).

The FlyMine website uses the list of genes to detect an enrichment of several features (relative to all the genes in the Drosophila genome). We focused on the following features: Gene ontologies, Protein domain enrichments, Pathways.

**Table 5. Gene Ontology Enrichment**

GO Term | p-value | Matches
-|-|-
oxidation-reduction process [GO:0055114] | 3.340030e-9 | 112
carboxylic acid metabolic process [GO:0019752] | 5.330563e-7 | 77
oxoacid metabolic process [GO:0043436] | 3.318716e-6 | 77
organic acid metabolic process [GO:0006082] | 4.263971e-6 | 77
small molecule metabolic process [GO:0044281] | 1.827348e-5 | 124

**Table 6. Protein Domain Enrichment**

Protein Domain | p-value | Matches
-|-|-
Ecdysteroid kinase-like [IPR004119] | 5.901939e-9 | 26
CHK kinase-like [IPR015897] | 5.901939e-9 | 26
NAD(P)-binding domain superfamily [IPR036291] | 9.152124e-7 | 44
Cytochrome P450 [IPR001128] | 1.491441e-4 | 29
Cytochrome P450 superfamily [IPR036396] | 1.491441e-4 | 29

**Table 7. Pathway Enrichment**

Pathways | p-value | Matches
-|-|-
Metabolism | 5.926107e-10 | 184
Metabolic pathways | 1.527397e-8 | 144
Starch and sucrose metabolism | 7.963166e-5 | 21
Metabolism of lipids | 0.004538 | 71
Metabolism of amino acids and derivatives | 0.007967 | 40

> great! ✿✿✿

According to [Wikipedia](https://en.wikipedia.org/wiki/DDT)

In insects, DDT opens sodium ion channels in neurons, causing them to fire spontaneously, which leads to spasms and eventual death.[22] Insects with certain mutations in their sodium channel gene are resistant to DDT and similar insecticides.[22] DDT resistance is also conferred by up-regulation of genes expressing cytochrome P450 in some insect species,[23] as greater quantities of some enzymes of this group accelerate the toxin's metabolism into inactive metabolites. (The same enzyme family is up-regulated in mammals too, e.g., in response to ethanol consumption.) Genomic studies in the model genetic organism _Drosophila melanogaster_ revealed that high level DDT resistance is polygenic, involving multiple resistance mechanisms.[24]

The results of the analysis of the genes are in concordance with what is known about DDT resistance. Resistance is mediated by complex multi-gene enzyme systems such as esterases, cytochrome P450s and glutathione-S-trans-ferases. [1] Cytochromes P450 are a superfamily of enzymes containing heme as a cofactor that function as monooxygenases. Enzyme  systems  such  as  the  cytochrome  P450s detoxify a wide range of xenobiotic. [2] As we can see from the table with Protein Domain, P450 superfamily is in top 5, which is in agreement with this statement. If one cytochrome P450 was altered to cope with the metabolism of an insecticide, other  related  enzymes  might  be  able  to  take  over  its normal metabolic role. [1] This is an explanation for the observable upregulation of a variety of metabolic pathways.

> if this is a quote, you need to put it between quotation marks, otherwise, you don't need the "According to Wikipedia" part before it

**Table 8. Top three candidates for DDT-resistance**

FlyBase ID | Annotation Symbol | Gene 
-|-|-
FBgn0053105 | CG33105 | p24-related-2 (p24-2) encodes a p24-transporter-type protein involved in post-mating oviposition
FBgn0013772 | CG10248 | Alkane 1-monooxygenase (1.14.15.3)
FBgn0283433 | CG46276 | Sdic3

![Unc-115b](report2/Unc-115b.png)
As we can see from this map, p24-2 gene overlaps with Unc-115b. Therefore, it most possible that the most upregulated gene is Unc-115b and not p24-2. This result is consistent with the results of earlier studies. [4]

> perfect

### 3.2 Selecting genes with large changes between lines

**3.2.1 Genes that are upregulated in the resistant lines **

`#add three new columns to table: mean TPM of susceptible lines, mean TPM of resistant lines, and Resistant:Susceptible TPM ratio`

`significant$susceptible<-(significant$SRR5311879+significant$SRR5311880+significant$SRR5311881)/3`

`significant$resistant<-(significant$SRR5311882+significant$SRR5311883+significant$SRR5311884)/3`

`significant$ratio<-(significant$resistant/significant$susceptible)`

`#subset from the main table`

`upregulated<-subset(significant, ratio>2 & qval<0.001)`

`#print the table "upregulated" after sorting by q-value`

`upregulated[order(upregulated$qval),]`

**Table 9. Top 10 upregulated genes in DDT resistant Drosophila**

target_id | ext_gene 
-|-
FBgn0053105 | **p24-2** -> Unc-115b
FBgn0013772 | **Cyp6a8**  
FBgn0283433 | SdicB 
FBgn0051683 | **CG31683 **
FBgn0034761 | **CG4250 **
FBgn0025454 | **Cyp6g1**  
FBgn0053667 | CG33667 
FBgn0034259 | P32
FBgn0033696 | **Cyp6g2** 
FBgn0035666 | **Jon65Aii**

> what is ext_gene?
> try not to use abreviations in tables, or if you do, right the meaning of it in the table caption

### 3.2.2 Genes that are downregulated in the resistant lines

`#subsetting downregulated genes`

`downregulated<-subset(significant, ratio>2 & qval<0.001)`

**Table 10. Top 10 downregulated genes in DDT resistant Drosophila**

> even in table captions, species and genus name should be evidenced (i.e. in italics)

target_id | ext_gene
-|-              
FBgn0053491 | CR33491
FBgn0039099 | **GILT2**
FBgn0016697 | Prosalpha5
FBgn0037975 | **CG3397**
FBgn0036842 | Ugt316A1
FBgn0039760 | **CG9682**
FBgn0025693 | **ZnT41F**
FBgn0034139 | **CG4927**
FBgn0038719 | **CG16727**
FBgn0035619 | **Alp10**

Genes which are in bold were mentioned in the article [3] and are known to be upregulated/downregulated in DDT resistant lines. As we can see from these tables obtained results are consistent which results from the article. A possible explanation for slightly different results may be that different tools were used for the analysis.

> perfect! great explanation and verification of it all!

[1] [The genetics and genomics of insecticide resistance](https://www.sciencedirect.com/science/article/pii/S0168952504000174?via%3Dihub)

[2] [Cytochrome P450](https://en.wikipedia.org/wiki/Cytochrome_P450)

[3] [Changes in Neuronal Signaling and Cell Stress Response Pathways are Associated with a Multigenic Response of Drosophila melanogaster to DDT Selection](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5737697/)

[4] [Changes in Neuronal Signaling and Cell Stress Response Pathways are Associated with a Multigenic Response of Drosophila melanogaster to DDT Selection](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5737697/)

[5] [kallisto guide](https://pachterlab.github.io/kallisto/about)

> where is reference [22]?

------

> Dear Alexandra,

> Again, I loved it. I really love that you use GitHub not only for your report, but also for your code! It is super nice and it will help you out in the future.

> My one and only criticism is to not copy-paste things, or if you do - which is only ok for this reports, but is very frowned upon in academy - do put it in quotation marks to be very obvious, people can be petty sometimes and view it as plagiarism, even if that was not the case. I'm sorry to go over this so much, but I thought it would be better to be safe than sorry ノ( ゜-゜ノ) 

> Also, because otherwise I would have nothing to teach you, because everything else was spot on! You really managed to improve from last report, which was not only unnecessary, but also hard, because the previous report was awesome as well!

> Well done!

> Julia



Item | Grade
-|-              
Has title and author(s) (3-1) | 1
All figures and tables have captions (3-1) | 1
Captions are coherent and explain the figure/table (5-1) | 2
All questions proposed were answered (5-1) | 1
Text is well written and easy to read and understand (4-1) | 1
It is possible to re-do the steps to get final product (5-1) | 1
Submission until deadline (up to 0.7) | 0.7
Pretty pictures (up to 0.05) | 0.05
Well formatted text (up to 0.05) | 0.05
References (up to 0.1) | 0.09
Positive comments (up to 0.1) | 0.1
Other | for git -> 0.1
**Final Grade (5-1)** | *0.23 i.e. 1*