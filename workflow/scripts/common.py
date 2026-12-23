"""Small helpers shared by the scripts of the workflow."""
import csv
import gzip

TX_TYPES = {"mRNA", "transcript", "ncRNA", "lnc_RNA", "lncRNA", "tRNA", "rRNA"}


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_tsv(path):
    with opener(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def attributes(text):
    d = {}
    for item in text.strip().strip(";").split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def tx2gene(genome_gffs):
    """{(genome, transcript): gene} from the native GFF3 files (mRNA ID -> Parent)."""
    out = {}
    for genome, path in genome_gffs.items():
        with opener(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] not in TX_TYPES:
                    continue
                a = attributes(f[8])
                if "ID" in a and "Parent" in a:
                    out[(genome, a["ID"])] = a["Parent"].split(",")[0]
    return out


def genome_args(pairs):
    """['CITMAJ=path', ...] -> {'CITMAJ': 'path', ...} in the given order."""
    return dict(p.split("=", 1) for p in pairs)


def pantranscriptome_info(path):
    """{transcript name: (genome, original transcript id)} from vg rna --write-info."""
    info = {}
    for r in read_tsv(path):
        genome = r["Haplotypes"].split("#", 1)[0]
        info.setdefault(r["Name"], (genome, r["Transcripts"]))
        info.setdefault(r["Transcripts"], (genome, r["Transcripts"]))
    return info


def gene_to_locus(path):
    return {(r["genome"], r["gene"]): r["locus"] for r in read_tsv(path)}
