import os
import pandas as pd

XLSX = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\NIHMS1532254-supplement-9.xlsx"
OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro\neftel_six.csv"
os.makedirs(os.path.dirname(OUT), exist_ok=True)

df = pd.read_excel(XLSX, sheet_name="Table S2", header=4)
print("shape:", df.shape)
print("cols:", list(df.columns))

six = ["MES2", "MES1", "AC", "OPC", "NPC1", "NPC2"]
missing = [c for c in six if c not in df.columns]
print("missing cols:", missing)

sub = df[six].copy()
for c in six:
    g = sub[c].dropna().astype(str).str.strip()
    g = g[g != ""]
    print(f"{c:6s} n={len(g):3d} unique={g.nunique():3d} head={g.head(3).tolist()}")

sub.to_csv(OUT, index=False, encoding="utf-8")
print("saved:", OUT, os.path.getsize(OUT), "bytes")
