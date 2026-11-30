import sys, io, os
import pandas as pd

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
P = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\NIHMS1532254-supplement-9.xlsx"
print("exists =", os.path.exists(P), "| size =", os.path.getsize(P) if os.path.exists(P) else None)

xl = pd.ExcelFile(P)
print("sheets =", xl.sheet_names)
for s in xl.sheet_names:
    df = pd.read_excel(P, sheet_name=s, header=None)
    print("=" * 80)
    print(f"[{s}] shape = {df.shape}")
    print(df.head(12).to_string(max_colwidth=28))
    print("... tail:")
    print(df.tail(4).to_string(max_colwidth=28))
