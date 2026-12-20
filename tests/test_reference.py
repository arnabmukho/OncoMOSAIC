import gzip

from oncomosaic import annotate
from oncomosaic.config import load_config
from oncomosaic.reference import Reference, _padded_regions


def test_packs_selection(tmp_path):
    ref = Reference(load_config(), tmp_path)
    assert ref.packs_for({"WES"}, whole_genome_known_sites=False) == ["core", "bwa"]
    assert ref.packs_for({"WGS", "RNA"}, True) == ["core", "hisat2", "bwa", "knownsites"]
    assert ref.packs_for({"METH450K"}, True) == []


def test_bed_regions_merge_and_order(tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text("track x\nchr2\t100\t200\n1\t1000\t1100\nchr1\t1050\t1300\nchrUn_x\t1\t5\nMT\t1\t10\n")
    r = _padded_regions(bed, 10)
    assert list(r) == ["chr1", "chr2", "chrM"]
    assert r["chr1"] == [(991, 1310)]
    assert r["chr2"] == [(91, 210)]


def test_gencode_to_csq_gff(tmp_path):
    src = tmp_path / "g.gff3.gz"
    rows = [
        "chr1\tH\tgene\t100\t900\t.\t+\t.\tID=ENSG1;gene_id=ENSG1;gene_type=protein_coding;gene_name=G1",
        "chr1\tH\ttranscript\t100\t900\t.\t+\t.\tID=ENST1;Parent=ENSG1;gene_id=ENSG1;transcript_id=ENST1;transcript_type=protein_coding;transcript_name=G1-201;tag=basic,Ensembl_canonical",
        "chr1\tH\texon\t100\t900\t.\t+\t.\tID=exon:ENST1:1;Parent=ENST1;gene_id=ENSG1;transcript_id=ENST1",
        "chr1\tH\tCDS\t300\t700\t.\t+\t0\tID=CDS:ENST1;Parent=ENST1;gene_id=ENSG1;transcript_id=ENST1",
        "chr1\tH\tUTR\t100\t299\t.\t+\t.\tID=UTR5:ENST1;Parent=ENST1;gene_id=ENSG1;transcript_id=ENST1",
        "chr1\tH\tUTR\t701\t900\t.\t+\t.\tID=UTR3:ENST1;Parent=ENST1;gene_id=ENSG1;transcript_id=ENST1",
    ]
    with gzip.open(src, "wt") as fh:
        fh.write("##gff-version 3\n" + "\n".join(rows) + "\n")
    out = annotate.gencode_to_csq_gff(src, tmp_path / "o.gff3.gz")
    text = gzip.open(out, "rt").read()
    assert "ID=gene:ENSG1;Name=G1;biotype=protein_coding" in text
    assert "ID=transcript:ENST1;Parent=gene:ENSG1" in text and "tag=Ensembl_canonical" in text
    assert "\tfive_prime_UTR\t100\t299" in text and "\tthree_prime_UTR\t701\t900" in text
