#!/bin/bash
# 01_qiime2_processing.sh
# QIIME2 pipeline for Oxford Nanopore full-length 16S rRNA gene reads
# Study: Rapid human gut colonisation by a multi-strain L. fermentum complex
# Platform: Oxford Nanopore Technologies (long-read sequencing)

# Activate QIIME2 environment
conda activate qiime2-2024.x

# --- 1. Import raw reads ---

qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path manifest.tsv \
  --output-path demux.qza \
  --input-format SingleEndFastqManifestPhred33V2

qiime demux summarize \
  --i-data demux.qza \
  --o-visualization demux.qzv

# --- 2. Quality filtering (q-score method for Nanopore) ---

qiime quality-filter q-score \
  --i-demux demux.qza \
  --o-filtered-sequences filtered-seqs.qza \
  --o-filter-stats filter-stats.qza

qiime metadata tabulate \
  --m-input-file filter-stats.qza \
  --o-visualization filter-stats.qzv

# --- 3. OTU clustering at 99% similarity ---

qiime vsearch dereplicate-sequences \
  --i-sequences filtered-seqs.qza \
  --o-dereplicated-table derep-table.qza \
  --o-dereplicated-sequences derep-seqs.qza

qiime vsearch cluster-features-de-novo \
  --i-table derep-table.qza \
  --i-sequences derep-seqs.qza \
  --p-perc-identity 0.99 \
  --o-clustered-table otu-table.qza \
  --o-clustered-sequences otu-seqs.qza

# --- 4. Chimera removal ---

qiime vsearch uchime-denovo \
  --i-table otu-table.qza \
  --i-sequences otu-seqs.qza \
  --o-chimeras chimeras.qza \
  --o-nonchimeras nonchimeras.qza \
  --o-stats chimera-stats.qza

qiime feature-table filter-features \
  --i-table otu-table.qza \
  --m-metadata-file chimeras.qza \
  --p-exclude-ids \
  --o-filtered-table otu-table-nochim.qza

qiime feature-table filter-seqs \
  --i-data otu-seqs.qza \
  --m-metadata-file chimeras.qza \
  --p-exclude-ids \
  --o-filtered-data otu-seqs-nochim.qza

# --- 5. Taxonomy classification (RDP classifier) ---
# RDP was selected over Greengenes and SILVA for higher genus-level
# confidence and fewer unassigned OTUs (see Zhang et al., 2020)

qiime feature-classifier classify-sklearn \
  --i-classifier rdp-classifier.qza \
  --i-reads otu-seqs-nochim.qza \
  --o-classification taxonomy-rdp.qza

qiime metadata tabulate \
  --m-input-file taxonomy-rdp.qza \
  --o-visualization taxonomy-rdp.qzv

# --- 6. Phylogenetic tree ---

qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences otu-seqs-nochim.qza \
  --o-alignment aligned-seqs.qza \
  --o-masked-alignment masked-aligned-seqs.qza \
  --o-tree unrooted-tree.qza \
  --o-rooted-tree rooted-tree.qza

# --- 7. Export for R ---

qiime tools export \
  --input-path otu-table-nochim.qza \
  --output-path exported/

biom convert \
  -i exported/feature-table.biom \
  -o exported/cc_otu_table.txt \
  --to-tsv

qiime tools export \
  --input-path taxonomy-rdp.qza \
  --output-path exported/

mv exported/taxonomy.tsv exported/cc_taxonomy_table.txt

qiime tools export \
  --input-path rooted-tree.qza \
  --output-path exported/

echo "QIIME2 processing complete. Next: Run 02_microbiotaprocess_analysis.R"
