import gzip, os, time
import numpy as np

RAW = r"D:\github\scan 1\原始数据"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\cache_229779_full"
os.makedirs(OUT, exist_ok=True)

p = os.path.join(RAW, "GSE229779_countsMatrix.tsv.gz")
print("size GB:", round(os.path.getsize(p) / 2**30, 3))

t0 = time.time()
def log(*a):
    print(f"[{time.time()-t0:7.1f}s]", *a, flush=True)

genes, cells = [], []
I, J, X = [], [], []
i = 0
with gzip.open(p, "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
    cells = header
    ncol = len(cells)
    log("header cells:", ncol)
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) != ncol + 1:
            raise SystemExit(f"row {i} has {len(parts)} fields, expected {ncol+1}")
        genes.append(parts[0])
        v = np.array(parts[1:], dtype=np.float32)
        nz = np.flatnonzero(v)
        if nz.size:
            I.append(np.full(nz.size, i, dtype=np.int32))
            J.append(nz.astype(np.int32))
            X.append(v[nz])
        i += 1
        if i % 2000 == 0:
            log("genes read:", i)

log("total genes:", i, "| cells:", ncol)
I = np.concatenate(I); J = np.concatenate(J); X = np.concatenate(X)
log("nonzeros:", I.size)

I.tofile(os.path.join(OUT, "i.bin"))
J.tofile(os.path.join(OUT, "j.bin"))
X.tofile(os.path.join(OUT, "x.bin"))
with open(os.path.join(OUT, "genes.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(genes))
with open(os.path.join(OUT, "cells.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(cells))
with open(os.path.join(OUT, "dims.txt"), "w") as f:
    f.write(f"{i}\t{ncol}\t{I.size}\n")

log("saved to", OUT)
log("nonzero %%:", round(100 * I.size / (i * ncol), 2))
log("X sum:", float(X.sum()))
