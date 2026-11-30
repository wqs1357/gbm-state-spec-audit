import gzip, glob, os, numpy as np, struct

SRC = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\GSE148842"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\cache_148842"
os.makedirs(OUT, exist_ok=True)

MIN_FEATURE = 500
MAX_PER_SAMPLE = 1000
rng = np.random.default_rng(20261127)

files = sorted(glob.glob(os.path.join(SRC, "*.gz")))
gened = []
cells_keep = []     # (sample_idx, col_index_in_sample)
counts_nf = {}

def read_genes(f):
    with gzip.open(f, "rt") as h:
        h.readline()
        gs = []
        for line in h:
            parts = line.split("\t", 2)
            gs.append(parts[1])
    return gs

# ---- pass 1: genes + per-cell features, choose cells ----
genes_ref = read_genes(files[0])
# dedupe gene symbols, keep first occurrence
seen = {}
for i, g in enumerate(genes_ref):
    if g not in seen:
        seen[g] = len(seen)   # index in deduped gene_names, NOT original row id
gene_names = list(seen.keys())
row_lookup = seen
print("genes ref rows:", len(genes_ref), "| unique symbols:", len(gene_names))

sel = {}
for si, f in enumerate(files):
    with gzip.open(f, "rt") as h:
        hdr = h.readline().rstrip("\n").split("\t")
        cells = hdr[2:]
        nf = np.zeros(len(cells), dtype=np.int32)
        for line in h:
            vals = line.rstrip("\n").split("\t")[2:]
            a = np.array(vals, dtype=np.float32)
            nf += (a > 0)
    keep = np.where(nf >= MIN_FEATURE)[0]
    if len(keep) == 0:
        keep = np.argsort(nf)[-min(50, len(nf)):]
    if len(keep) > MAX_PER_SAMPLE:
        keep = rng.choice(keep, MAX_PER_SAMPLE, replace=False)
        keep = np.sort(keep)
    sel[si] = (f, cells, keep)
    counts_nf[si] = (int((nf >= MIN_FEATURE).sum()), len(cells))
    print(f"{os.path.basename(f)}: cells={len(cells)} pass={counts_nf[si][0]} keep={len(keep)}")

tot_cells = sum(len(v[2]) for v in sel.values())
print("\nTOTAL kept cells:", tot_cells)

# ---- pass 2: dump triplets for kept cells ----
i_out = open(os.path.join(OUT, "i.bin"), "wb")
j_out = open(os.path.join(OUT, "j.bin"), "wb")
x_out = open(os.path.join(OUT, "x.bin"), "wb")

col_offset = 0
cell_names = []
nnz = 0
for si, f in enumerate(files):
    fpath, cells, keep = sel[si]
    col_names = [f"{os.path.basename(fpath).split('_')[1].split('.')[0]}_{cells[k]}" for k in keep]
    cell_names.extend(col_names)
    pos_in_keep = {int(k): n for n, k in enumerate(keep)}
    with gzip.open(fpath, "rt") as h:
        hdr = h.readline()
        for line in h:
            parts = line.rstrip("\n").split("\t")
            gi = row_lookup.get(parts[1])
            if gi is None:
                continue
            vals = parts[2:]
            for k in keep:
                v = float(vals[k])
                if v != 0:
                    i_out.write(struct.pack("<i", gi))
                    j_out.write(struct.pack("<i", col_offset + pos_in_keep[int(k)]))
                    x_out.write(struct.pack("<f", v))
                    nnz += 1
    col_offset += len(keep)
    print(f"  dumped {os.path.basename(fpath)} -> cum cells {col_offset}, nnz {nnz}")

i_out.close(); j_out.close(); x_out.close()
with open(os.path.join(OUT, "genes.txt"), "w", encoding="utf-8") as h:
    h.write("\n".join(gene_names) + "\n")
with open(os.path.join(OUT, "cells.txt"), "w", encoding="utf-8") as h:
    h.write("\n".join(cell_names) + "\n")
with open(os.path.join(OUT, "dims.txt"), "w") as h:
    h.write(f"{len(gene_names)}\t{col_offset}\t{nnz}")
print("\nDONE dims:", len(gene_names), col_offset, nnz)
print("density:", round(nnz / (len(gene_names) * col_offset), 4))
