# BIO393-Final-Project-


# FIP RNA-seq Analysis

## Project Description
This project analyzes RNA-seq data to investigate gene expression differences associated with Feline Infectious Peritonitis (FIP) in domestic cats.

The project uses data from NCBI GEO dataset **GSE152676** and compares three experimental groups.

## Dataset
- Organism: Domestic cat (*Felis catus*)
- Data type: Bulk RNA-seq
- Total samples: 24
- Total genes: Approximately 19,493
- Tissue: Mesenteric lymph node

### Experimental Groups
- **G1_Neg:** Cats without FIP and without detectable FCoV in sampled tissue.
- **G1_Pos:** Cats without FIP but with detectable FCoV in sampled tissue.
- **G2:** Cats diagnosed with FIP.

## Languages and Tools
- **R:** Data processing, differential gene expression, statistical analysis, and graphs.
- **Bash:** Checks input files and runs the R analysis automatically.
- **Git:** Project version control.

## Analysis
The project uses DESeq2 to compare gene expression between the three groups:

1. G1_Pos vs. G1_Neg
2. G2 vs. G1_Neg
3. G2 vs. G1_Pos

The analysis also includes:
- Gene annotation
- Principal Component Analysis (PCA)
- Volcano plot
- Top 10 differentially expressed genes

## Running the Project

Open Terminal and navigate to the project folder:

```bash
cd *YOURDIRECTORY*/FIP_RNAseq
```

Run the analysis:

```bash
./run_fip.sh
```

The Bash script checks the 24 count files and automatically runs the R analysis.

## Main Output Files
- `Comparison_Summary.csv` – Summary of significant genes.
- `PCA_FIP_samples.png` – PCA plot.
- `Volcano_FIP_vs_Negative.png` – Volcano plot.
- `Top10_FIP_Genes.png` – Top 10 genes associated with FIP.
- `FIP_DESeq2_Object.rds` – Saved DESeq2 analysis.
- `sessionInfo.txt` – R session information.

## Data Source
NCBI Gene Expression Omnibus:  
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152676

