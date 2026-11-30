import os, numpy as np, pandas as pd

OUT = r"D:\王青松\经济学硕士\统计学\线性模型\课题论文\analysis\repro"
SIX = ["MES1", "MES2", "AC", "NPC1", "NPC2", "OPC"]
MAP6 = {"MES1": "MES", "MES2": "MES", "NPC1": "NPC", "NPC2": "NPC", "AC": "AC", "OPC": "OPC"}
LV = ["AC", "MES", "NPC", "OPC"]

def shares(lab):
    s = pd.Series(lab).value_counts(normalize=True).reindex(LV).fillna(0) * 100
    return s

def run(like_path, assign_path, name, has_official=True):
    like = pd.read_csv(like_path)
    asg = pd.read_csv(assign_path)
    if "cell" in like.columns and "cell" in asg.columns:
        like = like.set_index("cell").loc[asg["cell"]]
        cand = [c for c in like.columns if c.endswith(".like")]
    else:
        cand = [c for c in like.columns if c.endswith(".like")]
    cols = [f"{s}.like" for s in SIX]
    raw = like[cols]
    print(f"\n===== {name} =====")
    m = raw.mean(); s = raw.std()
    print("  每集全局均值/标准差:")
    for c in cols:
        print(f"    {c:10s} mean={m[c]:+.4f}  sd={s[c]:.4f}")

    a_raw = raw.idxmax(axis=1).str.replace(".like", "", regex=False).map(MAP6)
    z = (raw - m) / s
    a_ctr = z.idxmax(axis=1).str.replace(".like", "", regex=False).map(MAP6)

    sh_raw = shares(a_raw); sh_ctr = shares(a_ctr)
    tbl = pd.DataFrame({"raw_argmax": sh_raw, "centered_argmax": sh_ctr})
    tbl["diff_pp"] = tbl["centered_argmax"] - tbl["raw_argmax"]
    print("\n  状态占比 (%):")
    print(tbl.round(2).to_string())
    print(f"  最大偏移 = {tbl['diff_pp'].abs().max():.2f} pp")

    agree = (a_raw.values == a_ctr.values).mean()
    print(f"  两种判据逐细胞一致率 = {agree:.4f}")
    if has_official and "off_state" in asg.columns:
        off = asg["off_state"].values
        print(f"  原始 argmax 对官方一致率 = {(a_raw.values == off).mean():.4f}")
        print(f"  中心化 argmax 对官方一致率 = {(a_ctr.values == off).mean():.4f}")
    return tbl, agree

t1, ag1 = run(os.path.join(OUT, "repro_like_GSE148842_global.csv"),
              os.path.join(OUT, "assign_GSE148842_global.csv"),
              "GSE148842 (F 全局scale, 无官方标签)", has_official=False)
t2, ag2 = run(os.path.join(OUT, "repro_like_GSE148842_sample.csv"),
              os.path.join(OUT, "assign_GSE148842_sample.csv"),
              "GSE148842 (G 分样本scale)", has_official=False)
t3, ag3 = run(os.path.join(OUT, "repro_like_full_fast.csv"),
              os.path.join(OUT, "assign_full_fast.csv"),
              "GSE231489 (A 标准实现, 有官方标签)", has_official=True)
t4, ag4 = run(os.path.join(OUT, "repro_like_GSE229779_global.csv"),
              os.path.join(OUT, "assign_GSE229779_global.csv"),
              "GSE229779 (C 全局scale)", has_official=True)

out = pd.concat([t1.assign(dataset="GSE148842-F"), t2.assign(dataset="GSE148842-G"),
                 t3.assign(dataset="GSE231489-A"), t4.assign(dataset="GSE229779-C")])
out = out.reset_index().rename(columns={"index": "state"})
p = os.path.join(OUT, "tbl_X7_argmax_centering_sensitivity.csv")
out.to_csv(p, index=False, encoding="utf-8-sig")
print("\nsaved", p)
print("\n=== 汇总 ===")
print(pd.DataFrame({
    "dataset": ["GSE148842-F", "GSE148842-G", "GSE231489-A", "GSE229779-C"],
    "raw_vs_centered_agree": [ag1, ag2, ag3, ag4],
    "max_share_shift_pp": [t1["diff_pp"].abs().max(), t2["diff_pp"].abs().max(),
                           t3["diff_pp"].abs().max(), t4["diff_pp"].abs().max()],
}).round(4).to_string(index=False))
