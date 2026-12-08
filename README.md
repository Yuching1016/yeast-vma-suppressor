# Whole-Genome Sequencing Analysis of *Saccharomyces cerevisiae* V-ATPase Deletion Suppressors

## Overview
Bioinformatics pipeline, genotype verification, and variant/copy-number analysis for 13 haploid *Saccharomyces cerevisiae* (BY4741 background) strains, including a wild-type control (`WT`, *hoΔ::kanMX4*), 6 V-ATPase subunit deletion mutants (`vma2Δ`, `vma4Δ`, `vma5Δ`, `vma6Δ`, `vma11Δ`, `vma22Δ`), and their evolved suppressor lines (`_S` / `_S1` / `_S3`).

## Bioinformatic Pipeline
1. **Quality Control & Trimming**: `fastp`
2. **Read Alignment & Deduplication**: `bwa mem` against *S. cerevisiae* S288C (`R64-1-1`), processed with `samtools fixmate`, `samtools sort`, and `samtools markdup`
3. **Variant Calling & Subtraction**: `bcftools mpileup` + `bcftools call -mv --ploidy 2`, normalized (`bcftools norm`), filtered (`QUAL >= 30 && INFO/DP >= 10`), and subtracted (`bcftools isec -C`) against `WT` and parental deletion strains
4. **Functional Annotation**: `snpEff` (`R64-1-1`)
5. **Aneuploidy & Genotype Verification**: Chromosome-wide coverage normalization (`samtools coverage`) and `pFA6a-kanMX4` junction-read verification

## Key Findings
- **Genotype Verification**: Confirmed exact `kanMX4` cassette replacements at `HO` (`WT`) and target `VMA` loci across all 13 strains (282–779 junction reads; zero plasmid backbone contamination).
- **Convergent `ROX1` Loss-of-Function (3/6 Suppressors)**: Independent loss-of-function mutations in the hypoxic repressor `ROX1` were identified in `vma2_S` (`p.Thr313fs`, 94.2% VAF), `VMA4_S1` (`p.His75Asn` in HMG domain, 100% VAF; alongside `PKH2 p.His511Asp`), and `VMA6_S3` (`p.Lys52*` in HMG domain, 100% VAF).
- **Alternative Evolutionary Escape Routes**:
  - `vma5_S`: Pure **Chr XIII disomy** (1.87x relative to `WT`) without coding point mutations.
  - `vma11_S`: Mutations in **`WHI2`** (`p.Leu76fs`), **`APL5`** (`p.Asn229fs`), and **`CBP1`** (`p.Asp199Tyr`).
  - `vma22_S`: **Whole-genome diploidization (2n) with complex aneuploidy** (evolving from `vma22_DEL` with pre-existing Chr III disomy) plus **`BUD27`** (`p.Thr529Ile`).

## Tiered Experimental Validation Strategy
To match each suppressor mechanism to its appropriate molecular level (summarized in **Fig. 3**), downstream validation is divided into transcriptional and post-translational/complex assays:

| Validation Tier | Assay Modality | Target Strains (`_DEL` & `_S`) | Readout Targets | Biological Focus |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 1 (Transcriptional)** | **RT-qPCR** (normalized to *ACT1*) | `WT` (*hoΔ*), `vma2`, `vma4`, `vma5`, `vma6` | *FET4*, *HEM13* | Iron uptake (Chr XIII / *ROX1*) and heme biosynthesis (*ROX1* LoF) |
| **Tier 1 (Transcriptional)** | **RT-qPCR** (normalized to *ACT1*) | `WT` (*hoΔ*), `vma11` | *ATG8*, *COB* | TORC1/autophagy stress readout and mtDNA *COB* transcript level |
| **Tier 2 (Protein / Complex)** | **Western Blot / Proteomics** | Rho1/CWI & RAVE pathway lines | `BEM2`, `RAV1` | Downstream kinase signaling (`BEM2`) and RAVE complex assembly (`RAV1`) |

- **Dual-Condition RT-qPCR Design**: Initial single-tube screen comparing **YPD overnight** (fermentative baseline; 5 mL in glass tubes, 30°C rotator) vs. **6-hour YPGly refresh** (respiratory shift; 1× wash at 3,000 × *g*, diluted 10× for `WT`, 5× for `_S`, and 2× for `_DEL`), with OD595 monitoring, mandatory DNase treatment, `-RT` controls for mtDNA *COB*, and technical triplicates (3×).

## Figures Overview (Fig. 1–6)

### Fig. 1: CNV and Rescue Routes
![Fig. 1: CNV and Rescue Routes](figures/fig1_cnv_and_rescue_routes.png)

### Fig. 2: Suppressor Protein Domains
![Fig. 2: Suppressor Protein Domains](figures/fig2_suppressor_protein_domains.png)

### Fig. 3: Suppressor Network, Functional Enrichment & Tiered Validation Strategy
![Fig. 3: Suppressor Network, Functional Enrichment & Tiered Validation Strategy](figures/fig3_mito_rescue_network_enrichment.png)

*BioGRID/STRING interaction topology integrating transcriptional readout nodes (`FET4`, `HEM13`, `ATG8`, `COB`; dashed teal halos for RT-qPCR) alongside protein/complex-level validation modules (`BEM2`, `RAV1`; dashed amber module for WB/proteomics) and hypergeometric pathway enrichment.*

### Fig. 4: Missense Conservation & AlphaFold
![Fig. 4: Missense Conservation & AlphaFold](figures/fig4_missense_conservation_alphafold.png)

### Fig. 5: Evolutionary Branching Tree
![Fig. 5: Evolutionary Branching Tree](figures/fig5_evolutionary_branching_tree.png)

### Fig. 6: mtDNA Copy Number and Integrity
![Fig. 6: mtDNA Copy Number and Integrity](figures/fig6_mtdna_copy_number_and_integrity.png)
