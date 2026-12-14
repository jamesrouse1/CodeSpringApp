methods_references <- list(
  fastqc = c(
    text = "Andrews S. FastQC: A quality control tool for high throughput sequence data [software]. Babraham Bioinformatics.",
    url = "https://www.bioinformatics.babraham.ac.uk/projects/fastqc/"
  ),
  fastqscreen = c(
    text = "Wingett SW, Andrews S. FastQ Screen: A tool for multi-genome mapping and quality control. F1000Res. 2018;7:1338.",
    url = "https://doi.org/10.12688/f1000research.15931.2"
  ),
  cutadapt = c(
    text = "Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal. 2011;17(1):10–12.",
    url = "https://doi.org/10.14806/ej.17.1.200"
  ),
  star = c(
    text = "Dobin A et al. STAR: ultrafast universal RNA-seq aligner. Bioinformatics. 2013;29:15–21.",
    url = "https://doi.org/10.1093/bioinformatics/bts635"
  ),
  featurecounts = c(
    text = "Liao Y, Smyth GK, Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics. 2014;30:923–930.",
    url = "https://doi.org/10.1093/bioinformatics/btt656"
  ),
  deseq2 = c(
    text = "Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550.",
    url = "https://doi.org/10.1186/s13059-014-0550-8"
  ),
  apeglm = c(
    text = "Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics. 2019;35:2084–2092.",
    url = "https://doi.org/10.1093/bioinformatics/bty895"
  ),
  gseapy = c(
    text = "Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. Bioinformatics. 2023;39:btac757.",
    url = "https://doi.org/10.1093/bioinformatics/btac757"
  ),
  gsea = c(
    text = "Subramanian A et al. Gene set enrichment analysis: A knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci USA. 2005;102:15545–15550.",
    url = "https://doi.org/10.1073/pnas.0506580102"
  ),
  msigdb = c(
    text = "Liberzon A et al. The Molecular Signatures Database Hallmark Gene Set Collection. Cell Syst. 2015;1:417–425.",
    url = "https://doi.org/10.1016/j.cels.2015.12.004"
  ),
  enrichr = c(
    text = "Kuleshov MV et al. Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. Nucleic Acids Res. 2016;44:W90–W97.",
    url = "https://doi.org/10.1093/nar/gkw377"
  ),
  rsem = c(
    text = "Li B, Dewey CN. RSEM: accurate transcript quantification from RNA-Seq data with or without a reference genome. BMC Bioinformatics. 2011;12:323.",
    url = "https://doi.org/10.1186/1471-2105-12-323"
  ),
  kallisto = c(
    text = "Bray NL, Pimentel H, Melsted P, Pachter L. Near-optimal probabilistic RNA-seq quantification. Nat Biotechnol. 2016;34:525–527.",
    url = "https://doi.org/10.1038/nbt.3519"
  ),
  rseqc = c(
    text = "Wang L, Wang S, Li W. RSeQC: quality control of RNA-seq experiments. Bioinformatics. 2012;28:2184–2185.",
    url = "https://doi.org/10.1093/bioinformatics/bts356"
  ),
  gencode = c(
    text = "Frankish A et al. GENCODE 2021. Nucleic Acids Res. 2021;49:D916–D923.",
    url = "https://doi.org/10.1093/nar/gkaa1087"
  ),
  bowtie2 = c(
    text = "Langmead B, Salzberg SL. Fast gapped-read alignment with Bowtie 2. Nat Methods. 2012;9:357–359.",
    url = "https://doi.org/10.1038/nmeth.1923"
  ),
  macs = c(
    text = "Zhang Y et al. Model-based analysis of ChIP-Seq (MACS). Genome Biol. 2008;9:R137.",
    url = "https://doi.org/10.1186/gb-2008-9-9-r137"
  ),
  seacr = c(
    text = "Meers MP, Tenenbaum D, Henikoff S. Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. Epigenetics Chromatin. 2019;12:42.",
    url = "https://doi.org/10.1186/s13072-019-0287-4"
  ),
  diffbind = c(
    text = "Stark R, Brown G. DiffBind: Differential binding analysis of ChIP-Seq peak data [R package]. Bioconductor.",
    url = "https://doi.org/10.18129/B9.bioc.DiffBind"
  ),
  bedtools = c(
    text = "Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 2010;26:841–842.",
    url = "https://doi.org/10.1093/bioinformatics/btq033"
  ),
  homer = c(
    text = "Heinz S et al. Simple combinations of lineage-determining transcription factors prime cis-regulatory elements required for macrophage and B cell identities. Mol Cell. 2010;38:576–589.",
    url = "https://doi.org/10.1016/j.molcel.2010.05.004"
  ),
  nfcore = c(
    text = "Ewels PA et al. The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol. 2020;38:276–278.",
    url = "https://doi.org/10.1038/s41587-020-0439-x"
  ),
  cutandrun = c(
    text = "Hodgetts TL et al. nf-core/cutandrun: A Nextflow pipeline for the analysis of CUT&RUN, CUT&Tag and TIP-seq datasets. J Open Source Softw. 2026;11:9672.",
    url = "https://doi.org/10.21105/joss.09672"
  ),
  nextflow = c(
    text = "Di Tommaso P et al. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017;35:316–319.",
    url = "https://doi.org/10.1038/nbt.3820"
  ),
  cellranger = c(
    text = "10x Genomics. Cell Ranger [software].",
    url = "https://www.10xgenomics.com/support/software/cell-ranger/9.0"
  ),
  seurat = c(
    text = "Hao Y et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol. 2024;42:293–304.",
    url = "https://doi.org/10.1038/s41587-023-01767-y"
  ),
  scanpy = c(
    text = "Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.",
    url = "https://doi.org/10.1186/s13059-017-1382-0"
  ),
  seurat_anchors = c(
    text = "Stuart T et al. Comprehensive Integration of Single-Cell Data. Cell. 2019;177:1888–1902.e21.",
    url = "https://doi.org/10.1016/j.cell.2019.05.031"
  ),
  louvain = c(
    text = "Blondel VD et al. Fast unfolding of communities in large networks. J Stat Mech. 2008;2008:P10008.",
    url = "https://doi.org/10.1088/1742-5468/2008/10/P10008"
  ),
  leiden = c(
    text = "Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. Sci Rep. 2019;9:5233.",
    url = "https://doi.org/10.1038/s41598-019-41695-z"
  ),
  sct = c(
    text = "Hafemeister C, Satija R. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. Genome Biol. 2019;20:296.",
    url = "https://doi.org/10.1186/s13059-019-1874-1"
  ),
  harmony = c(
    text = "Korsunsky I et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019;16:1289–1296.",
    url = "https://doi.org/10.1038/s41592-019-0619-0"
  ),
  scdblfinder = c(
    text = "Germain PL et al. Doublet identification in single-cell sequencing data using scDblFinder. Version 2. F1000Res. 2022;10:979.",
    url = "https://doi.org/10.12688/f1000research.73600.2"
  ),
  scrublet = c(
    text = "Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. Cell Syst. 2019;8:281–291.e9.",
    url = "https://doi.org/10.1016/j.cels.2018.11.005"
  ),
  umap = c(
    text = "McInnes L, Healy J, Saul N, Großberger L. UMAP: Uniform Manifold Approximation and Projection. J Open Source Softw. 2018;3:861.",
    url = "https://doi.org/10.21105/joss.00861"
  ),
  fgsea = c(
    text = "Korotkevich G et al. Fast gene set enrichment analysis [preprint]. bioRxiv. 2021.",
    url = "https://doi.org/10.1101/060012"
  ),
  scenic = c(
    text = "Aibar S et al. SCENIC: single-cell regulatory network inference and clustering. Nat Methods. 2017;14:1083–1086.",
    url = "https://doi.org/10.1038/nmeth.4463"
  ),
  pyscenic = c(
    text = "Van de Sande B et al. A scalable SCENIC workflow for single-cell gene regulatory network analysis. Nat Protoc. 2020;15:2247–2276.",
    url = "https://doi.org/10.1038/s41596-020-0336-2"
  ),
  scvi = c(
    text = "Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. Nat Methods. 2018;15:1053–1058.",
    url = "https://doi.org/10.1038/s41592-018-0229-2"
  )
)
