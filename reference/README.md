# Custom reference for the mCherry-LTR / PAX3::FOXO1 construct

The multiome analysis uses a GRCh38 annotation (GENCODE/10x GRCh38-2020-A) extended with an
extra contig, `mCherryLTR`, annotated as a **PAX3::FOXO1 fusion gene**.
The GTF is not redistributed here. Build it by appending the line(s) below to the standard
GRCh38 GTF, and append the matching FASTA record to the genome FASTA.

## GTF lines to append (tab-separated, 9 columns)

```
mCherryLTR	custom	gene	1	<LENGTH>	.	+	.	gene_id "PAX3-FOXO1"; gene_name "PAX3-FOXO1"; gene_biotype "protein_coding";
mCherryLTR	custom	transcript	1	<LENGTH>	.	+	.	gene_id "PAX3-FOXO1"; transcript_id "PAX3-FOXO1"; gene_name "PAX3-FOXO1"; gene_biotype "protein_coding";
mCherryLTR	custom	exon	1	<LENGTH>	.	+	.	gene_id "PAX3-FOXO1"; transcript_id "PAX3-FOXO1"; gene_name "PAX3-FOXO1"; exon_number "1"; gene_biotype "protein_coding";
```

`<LENGTH>` = length (bp) of the `mCherryLTR` FASTA record. Replace the placeholders with the
values used for the manuscript (TODO: authors to confirm coordinates, strand and names).
Then build the reference with `cellranger-arc mkref` (v2.0.2) and use the resulting GTF as
`gtf_path` in `scripts/scMultiome_RNA_ATAC.R`.
