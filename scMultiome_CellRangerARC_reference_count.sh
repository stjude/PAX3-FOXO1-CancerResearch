#!/usr/bin/env bash
# PAX3::FOXO1 single-cell multiome (RNA + ATAC): custom reference and Cell Ranger ARC
# Purpose: add an mCherry-LTR contig to a GRCh38 reference, build an ARC reference,
#          and count day-15 P3F and untreated (UT) libraries.
# Environment: St. Jude HPC / LSF; commands below retain original analysis settings.
# Reproducibility: historical workflow; NOT validated by an end-to-end rerun.
# IMPORTANT: review path inconsistencies, reference config, FASTA/GTF format, and
#            institutional path disclosure before running or publishing.

# Interactive allocation examples (choose one; the first was originally commented):
#hpcf_interactive -R "rusage[mem=800GB]" -q compbio
hpcf_interactive -R "rusage[mem=240GB]" -q large_mem
module load conda3/202311
conda activate seurat403

# Optional/previously considered modules:
#module load cellranger/8.0.1
#module load cellranger-atac/1.2.0
module load cellranger-arc/2.0.2

##########################################
# 1. Prepare a modified 10x GRCh38 reference with an mCherry-LTR contig.
# Historical project paths are retained exactly as provided.
# CHECK: directory created below is 'hg38_test_mcherry_LTR', but the subsequent
# cd targets 'hg38_test_mcherry_UTR'. Confirm intended target before execution.
##########################################
cd /research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/
mkdir hg38_test_mcherry_LTR
cd hg38_test_mcherry_LTR
cp -r /research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/hg38_test_P3F_UTR/GRCh38-2020-A-build ./
cd /research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/hg38_test_mcherry_UTR/GRCh38-2020-A-build

# 2. Write the custom contig sequence.
# CHECK: FASTA header '>chr24 24' and the exact sequence/length must match the
# contig name and coordinates in the GTF and the ARC reference configuration.
echo ">chr24 24" > chr24
echo "ATGGTGAGCAAGGGCGAGGAGGATAACATGGCCATCATCAAGGAGTTCATGCGCTTCAAGGTGCACATGGAGGGCTCCGTGAACGGCCACGAGTTCGAGATCGAGGGCGAGGGCGAGGGCCGCCCCTACGAGGGCACCCAGACCGCCAAGCTGAAGGTGACCAAGGGTGGCCCCCTGCCCTTCGCCTGGGACATCCTGTCCCCTCAGTTCATGTACGGCTCCAAGGCCTACGTGAAGCACCCCGCCGACATCCCCGACTACTTGAAGCTGTCCTTCCCCGAGGGCTTCAAGTGGGAGCGCGTGATGAACTTCGAGGACGGCGGCGTGGTGACCGTGACCCAGGACTCCTCCCTGCAGGACGGCGAGTTCATCTACAAGGTGAAGCTGCGCGGCACCAACTTCCCCTCCGACGGCCCCGTAATGCAGAAGAAGACCATGGGCTGGGAGGCCTCCTCCGAGCGGATGTACCCCGAGGACGGCGCCCTGAAGGGCGAGATCAAGCAGAGGCTGAAGCTGAAGGACGGCGGCCACTACGACGCTGAGGTCAAGACCACCTACAAGGCCAAGAAGCCCGTGCAGCTGCCCGGCGCCTACAACGTCAACATCAAGTTGGACATCACCTCCCACAACGAGGACTACACCATCGTGGAACAGTACGAACGCGCCGAGGGCCGCCACTCCACCGGCGGCATGGACGAGCTGTACAAGTCCGGAAACTAGATCGATGGCCGCTCGAGACCTAGAAAAACATGGAGCAATCACAAGTAGCAATACAGCAGCTACCAATGCTGATTGTGCCTGGCTAGAAGCACAAGAGGAGGAGGAGGTGGGTTTTCCAGTCACACCTCAGGTACCTTTAAGACCAATGACTTACAAGGCAGCTGTAGATCTTAGCCACTTTTTAAAAGAAAAGGGGGGACTGGAAGGGCTAATTCACTCCCAACGAAGACAAGATCTGCTTTTTGCTTGTACTGGGTCTCTCTGGTTAGACCAGATCTGAGCCTGGGAGCTCTCTGGCTAACTAGGGAACCCACTGCTTAAGCCTCAATAAAGCTTGCCTTGAGTGCTTCAAGTAGTGTGTGCCCGTCTGTTGTGTGACTCTGGTAACTAGAGAATCCCTCAGACCCTTTTAGTCAGTGTGGAAAATCTCTAGCA


" >> chr24

# 3. Add custom transcript/exon annotation to the reference GTF.
# CHECK: 's.' in the transcript score field is retained from the source and
# appears invalid for standard GTF (expected '.' or a numeric score).
# CHECK: coordinates 1-1155 must match the actual contig length.
# NOTE: append (>>) will duplicate entries on rerun; inspect before repeating.
cat > new_entries.gtf <<GTF_END
chr24	refGene	transcript	1	1155	s.	+	.	gene_id "mcherryLTR_000001"; transcript_id "mcherryLTR_000001"; gene_name "mcherryLTR";
chr24	refGene	exon	1	1155	.	+	.	gene_id "mcherryLTR_000001"; transcript_id "mcherryLTR_000001"; exon_number "1"; exon_id "mcherryLTR_000001.1"; gene_name "mcherryLTR";
GTF_END

cat new_entries.gtf >> gencode.v32.primary_assembly.annotation.gtf.filteredupdate

# 4. Build custom Cell Ranger ARC reference (submit via LSF).
# Verify P3F_hg38.config points to the modified FASTA and GTF.
cd /research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/hg38_test_mcherry_LTR
bsub -R "rusage[mem=100000]" -q large_mem cellranger-arc mkref --config="GRCh38-2020-A-build/P3F_hg38.config"

# 5. Run Cell Ranger ARC count on day-15 P3F and untreated libraries for example.
# Inputs: libraries_P3F.csv, libraries_UT.csv. Submit after mkref finishes.
cd /research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/

bsub -R "rusage[mem=150000]" -q large_mem cellranger-arc count --id=P3F_15d_P3F_mcherryLTR_no_ERCC_10times \
                       --reference=/research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/hg38_test_mcherry_LTR/GRCh38_mcheeryLTR \
                       --libraries=./libraries_P3F.csv \
                       --localcores=16 \
                       --localmem=64

bsub -R "rusage[mem=150000]" -q large_mem cellranger-arc count --id=UT_15d_mcherryLTR_no_ERCC_10times \
                       --reference=/research_jude/rgs01_jude/groups/hatlegrp/projects/collab_abraham/common/SingleCell/Multiome/hg38_test_mcherry_LTR/GRCh38_mcheeryLTR \
                       --libraries=./libraries_UT.csv \
                       --localcores=16 \
                       --localmem=64
