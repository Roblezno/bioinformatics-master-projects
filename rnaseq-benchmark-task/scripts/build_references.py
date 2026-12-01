#!/usr/bin/env python3
"""Build the reference files for the SK36 genome plus Obelisk-S.s.

Usage:
    python scripts/build_references.py <genbank> <obelisk_fasta> <extension> <outdir>

The obelisk is circular, so its first <extension> nt are appended to its end:
reads that cross the circle junction can then align in one piece. The obelisk
is annotated twice over the same contig, on the + strand (sense, the strand of
its Oblin-1 ORF) and on the - strand (antisense), so that stranded counting
gives one count per strand.

Outputs in <outdir>:
    sk36_obelisk.fa   genome + extended obelisk (mappers, IGV)
    annotation.saf    host genes + obelisk sense and antisense (featureCounts)
    host_genes.bed    host genes only, BED12 (RSeQC infer_experiment.py)
    transcripts.fa    one sequence per gene, on its own strand (kallisto)
    genes.tsv         gene table: id, biotype, name, product, coordinates
"""

import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

genbank, obelisk_fasta, extension, outdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), Path(sys.argv[4])
outdir.mkdir(parents=True, exist_ok=True)

host = SeqIO.read(genbank, "genbank")
obelisk = SeqIO.read(obelisk_fasta, "fasta")
obelisk_seq = obelisk.seq + obelisk.seq[:extension]

# --- Gene table ---------------------------------------------------------------
# Each "gene" feature is followed by a feature with the same locus_tag (CDS,
# rRNA, tRNA...) that gives its biotype and product. Genes without one are
# pseudogenes.
children = {
    f.qualifiers["locus_tag"][0]: f
    for f in host.features
    if f.type not in ("source", "gene") and "locus_tag" in f.qualifiers
}
genes = []
for feature in host.features:
    if feature.type != "gene":
        continue
    locus_tag = feature.qualifiers["locus_tag"][0]
    child = children.get(locus_tag)
    genes.append({
        "gene_id": locus_tag,
        "biotype": child.type if child else "pseudogene",
        "name": feature.qualifiers.get("gene", [""])[0],
        "product": child.qualifiers.get("product", [""])[0] if child else "",
        "chrom": host.id,
        "start": int(feature.location.start) + 1,  # 1-based, inclusive
        "end": int(feature.location.end),
        "strand": "+" if feature.location.strand == 1 else "-",
    })

for gene_id, name, strand, product in [
    (obelisk.id, "Obelisk-S.s", "+", "viroid-like circular RNA, sense strand (Oblin-1)"),
    (obelisk.id + "_antisense", "Obelisk-S.s antisense", "-", "viroid-like circular RNA, antisense strand"),
]:
    genes.append({
        "gene_id": gene_id, "biotype": "obelisk", "name": name, "product": product,
        "chrom": obelisk.id, "start": 1, "end": len(obelisk_seq), "strand": strand,
    })

genes = pd.DataFrame(genes)
genes["length"] = genes["end"] - genes["start"] + 1
genes.to_csv(outdir / "genes.tsv", sep="\t", index=False)

# --- featureCounts annotation (SAF) ----------------------------------------------
saf = genes[["gene_id", "chrom", "start", "end", "strand"]]
saf.columns = ["GeneID", "Chr", "Start", "End", "Strand"]
saf.to_csv(outdir / "annotation.saf", sep="\t", index=False)

# --- RSeQC annotation (BED12, host genes only, 0-based start, one block) ---------
# The obelisk is left out: its own strand bias would distort the strandedness
# measured on the host genes.
host_genes = genes[genes["biotype"] != "obelisk"]
with open(outdir / "host_genes.bed", "w") as bed:
    for _, g in host_genes.iterrows():
        start = g["start"] - 1
        bed.write(f"{g['chrom']}\t{start}\t{g['end']}\t{g['gene_id']}\t0\t{g['strand']}\t"
                  f"{start}\t{g['end']}\t0\t1\t{g['length']},\t0,\n")

# --- Sequences -------------------------------------------------------------------
sequences = {host.id: host.seq, obelisk.id: obelisk_seq}
SeqIO.write(
    [host, SeqRecord(obelisk_seq, id=obelisk.id, description=f"{obelisk.description} | extended +{extension} nt")],
    outdir / "sk36_obelisk.fa", "fasta",
)

transcripts = []
for _, g in genes.iterrows():
    seq = sequences[g["chrom"]][g["start"] - 1:g["end"]]
    if g["strand"] == "-":
        seq = seq.reverse_complement()
    transcripts.append(SeqRecord(seq, id=g["gene_id"], description=g["biotype"]))
SeqIO.write(transcripts, outdir / "transcripts.fa", "fasta")

print(f"{len(host_genes)} host genes, obelisk contig of {len(obelisk_seq)} nt, files in {outdir}")
