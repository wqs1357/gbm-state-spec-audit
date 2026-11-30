# -*- coding: utf-8 -*-
"""检验 SCT 占比偏移的机制：NPC 样细胞是否本来测序深度/检出基因数更低（log_umi 校正的副作用）"""
import os
import numpy as np
import pandas as pd

CACHE = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\cache_148842"
REPRO = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"

dims = np.loadtxt(os.path.join(CACHE, "dims.txt"), dtype=int)
nr, nc, nz = dims[0], dims[1], dims[2]
cells = pd.read_csv(os.path.join(CACHE, "cells.txt"), header=None)[0].astype(str).values
print("dims:", nr, nc, nz, "cells:", len(cells))

i = np.fromfile(os.path.join(CACHE, "i.bin"), dtype=np.int32, count=nz)
j = np.fromfile(os.path.join(CACHE, "j.bin"), dtype=np.int32, count=nz)
x = np.fromfile(os.path.join(CACHE, "x.bin"), dtype=np.float32, count=nz)

lib = np.bincount(j, weights=x, minlength=nc)
ngene = np.bincount(j, minlength=nc)

ass = pd.read_csv(os.path.join(REPRO, "assign_148842_global_all_regress.csv"))
assert len(ass) == nc
ass = ass.set_index("cell").loc[cells]
lab = ass["our_state"].values

df = pd.DataFrame({"cell": cells, "state": lab, "nCount": lib, "nGene": ngene})
print("\n=== 按参照状态分组的测序深度 ===")
g = df.groupby("state")[["nCount", "nGene"]].agg(["median", "mean", "count"]).round(1)
print(g.to_string())
print("\n=== 相对 MES 的倍数（中位数）===")
med = df.groupby("state")["nCount"].median()
print((med / med["MES"]).round(3).to_string())

# SCT 标签下同样看
ass2 = pd.read_csv(os.path.join(REPRO, "assign_148842_sct.csv")).set_index("cell").loc[cells]
df2 = pd.DataFrame({"state": ass2["our_state"].values, "nCount": lib})
print("\n=== 按 SCT 状态分组的测序深度中位数 ===")
print(df2.groupby("state")["nCount"].median().round(1).to_string())

out = df.groupby("state")[["nCount", "nGene"]].median().round(1)
out["nCount_rel_MES"] = (out["nCount"] / out.loc["MES", "nCount"]).round(3)
out.to_csv(os.path.join(REPRO, "tbl_Z32_depth_by_state.csv"), encoding="utf-8-sig")
print("\nsaved tbl_Z32_depth_by_state.csv")
