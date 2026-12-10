# Analysis and Figure Scripts (`scripts/`)

This directory contains the reproducible genome assembly, annotation, comparative genomics, drought RNA-seq, homoeolog expression bias (HEB), and genotype identity QC scripts for the *Eragrostis tef* PI-494237 (P37) study. Complementary module scripts that live directly beside their hashed run manifests reside in `analysis/*/scripts/`, and publication figure generators reside in `figures/v5/*/scripts/` and `figures/v5/supp/*/scripts/`.

## 1. Genome Assembly, Curation, and Quality Control

- `scripts/assembly_v2/`: Coordinate liftover and structural reconciliation from initial assemblies to curated v2 haplotypes (`assembly_v2.py`, `gtf_genes.py`, `nas_agpcheck.py`, `telomere_compare.py`).
- `scripts/assembly_freeze/`: Curated v2.1/v2.2 haplotype freeze, Hi-C interior signal checks, and Merqury evaluation (`build_v2_1.py`, `build_v2_2.py`, `hic_interior.py`, `gff_consistency.py`).
- `scripts/archive_preflight/`: Pre-release FASTA/GFF integrity, FCS-adaptor screening, organelle/rDNA checks, and unplaced contig profiling (`fasta_checks.py`, `gff_checks.py`, `fcs_adaptor.sh`, `unplaced_profile.py`).
- `scripts/end_placement/`: HiFi and Hi-C support across telomeric/subtelomeric regions (`01_hifi_map.sh` through `07_tel_controls.sh`, `define_regions.py`).
- `scripts/mito_contigs/`: Organellar read recruitment and mitochondrial contig collapse/scoring.
- `scripts/genome_publication/`: Public release staging, AGP audit, gene-model integrity, BUSCO, and Hi-C QC (`agp_audit.py`, `hic_qc.py`, `stage_release.py`).
- Additional Pronghorn QC modules in `analysis/`: `analysis/kmer_genome_size/scripts/`, `analysis/fcs_contamination/scripts/`, and `analysis/qc_subgenome_haplotype_v5/scripts/`.

## 2. Annotation, Repeats, and Gene Families

- `scripts/ncbi_annotation_draft/`: NCBI GFF normalization and transcript metadata.
- `scripts/gene_model_evidence/`: Splice-junction, mappability, structure, and evidence-ledger classification (`gme_prep.py`, `gme_junctions.py`, `classify.py`, `sensitivity.py`).
- `scripts/helixer/`: GETA vs Helixer annotation comparison and unplaced repeat checks.
- `scripts/genome_structure/` & `scripts/te_compare/`: EDTA 2.2.2 de novo TE library construction, combined-library RepeatMasker re-masking across *Eragrostis* assemblies, and standard-mode LTR Assembly Index (`LAI`) computation.
- `scripts/omark_curvula/`: OMArk and BUSCO proteome completeness checks for *E. tef* and *E. curvula*.
- `scripts/gene_families/` & `scripts/family_reconcile/`: OrthoFinder orthogroup profiling, ultrametric species tree construction, CAFE5 family turnover modeling, and TE overlap checks.

## 3. Comparative Genomics, Synteny, and Fractionation

- `scripts/genome_comparison/`: Whole-genome DNA alignments (`minimap2`, SyRI direction/summary), Dabbi and Tsedey assembly/protein/synteny comparisons, QV validation, and gene correspondence (`dna_summarize_v2.py`, `summarize_synteny.py`, `gene_rescue.py`).
- `scripts/synteny_depth/`: Subgenome A/B syntenic depth profiling across outgroups.
- `scripts/hap_pav_final/`: Haplotype 1 vs haplotype 2 alignment and structural PAV calling.
- `scripts/hap2_synteny/`: Curated haplotype 2 subgenome A/B homoeolog pairing and outgroup-anchored retention classification (`classify_retention_h1h2.py`, `run_hap2_synteny.sbatch`).
- `scripts/fractionation/` & `scripts/outgroups/`: Outgroup-anchored A/B retention, syntenic gap miniprot verification, PLAZA Monocots 5.0 outgroup MCscan, and Ks summaries.

## 4. Drought Time-Course RNA-seq, Seed Color, and Conserved Modules

- `scripts/hap1_pipeline/`: Primary hap1 reference indexing, featureCounts quantification (`quant_setup.sh`, `quant_array.sh`), sample/batch probing (`batch_probe.sh`, `batch_tab.py`), BUSCO/JCVI/PAV helpers (`busco_haps.sh`, `jcvi_pairs.sh`, `pav_genes.sh`), DESeq2 differential expression (`de_simple.R`), baseline and circadian sensitivity checks (`sens_t2_diel.R`, `clock_phase.R`, `marker_map.sh`), and initial HEB tests.
- `scripts/v2_reruns/`: Curated-assembly reruns across Hi-C liftover, MCscan outgroups, DE, and fractionation.
- `scripts/exclude_P37C_1_Rep3/`: Sample identity audit (`P37C_1_Rep3` exclusion), re-fitted 95-library DESeq2/HEB scripts (`patched/`), leave-one-out checks, and annotation-overlap audits.
- `scripts/p55_focus/`: Seed-color and genotype-specific drought contrasts comparing white-seeded PI-494255 (`P55`) against brown/red-seeded cv. `Dessie` and white-seeded `P37`, interaction/joint models, and domain enrichment (`p55_focus.py`, `p55_rev1.py`, `rev1_models.R`).
- `scripts/ecurv_pipeline/` & `scripts/p37_curvula_genes/`: Syntenic triplet construction (`E. curvula` vs tef A/B), cross-species drought conservation (`conserved_drought.R`, `shared_response.py`), dehydrin/family tandem-array curation, multimapping recount sensitivity, and reference-bias stress-index checks.
- `scripts/run_confounding/`, `scripts/tolerance_frame/`, & `scripts/v09_reviewer_checks/`: Flowcell/timepoint batch robustness checks, well-watered baseline contrasts, and sensitivity refits.

## 5. Homoeolog Expression Bias and Genotype Identity QC

- `scripts/t5_same_definition/`: Matched homoeolog pair counting and cross-definition HEB comparison.
- `scripts/replicate_qc/`: Sample genotype concordance, expression identity checks, and rRNA k-mer screening.
- `scripts/genotype_identity_dabbi/`: Brown/red-seeded RNA-seq genotype verification (`Dessie`) against EIAR and Dabbi SNP panels.
- Additional Pronghorn QC scripts in `analysis/ecurv_identity_ploidy/scripts/`, `analysis/p37_identity_public_wgs/scripts/`, and `analysis/refbias_genomewide/scripts/`.

## 6. Manuscript Checks and Figures

- `scripts/ci/`: Slurm test suite runner (`run_tests_pronghorn.sh`).
- `scripts/figures/`: Exploratory figure drafts; final publication figure scripts live in `figures/v5/`.
