#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
从 Nextclade TSV 提取 S 蛋白 RBD 区域（aa 319-541）的突变
输出格式：clade,variant,mutations
"""

import pandas as pd
import re
import os
import argparse

# ----------------- 默认参数 -----------------
DEFAULT_NEXTCLADE_TSV = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\nextclade (1).tsv"
DEFAULT_OUTPUT_CSV    = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\escape-score-1.csv"
RBD_START, RBD_END    = 319, 541
GENE_NAME             = "S"   # Nextclade 中 S 蛋白的 gene 名称
# ------------------------------------------

def extract_rbd_mutations(tsv_path: str, out_csv: str):
    """主函数：读取 TSV → 过滤 RBD → 保存 CSV"""
    # 1. 读取
    df = pd.read_csv(tsv_path, sep="\t")

    # 2. 确定突变列（新旧 Nextclade 兼容）
    sub_col = "aaSubstitutions" if "aaSubstitutions" in df.columns else "substitutions"
    if sub_col not in df.columns:
        raise KeyError("未找到 aaSubstitutions/substitutions 列，请确认文件来自 Nextclade")

    # 3. 过滤函数
    def _rbd_only(subs: str) -> str:
        """保留 S 蛋白且位于 RBD 的突变"""
        if pd.isna(subs) or subs.strip() == "":
            return ""
        kept = []
        for item in subs.split(","):
            # 形如 S:A67V 或 A67V
            if ":" in item:
                gene, mut = item.split(":", 1)
                if gene != GENE_NAME:
                    continue
            else:
                mut = item  # 假设全部是 S
            # 提取数字位点
            match = re.search(r"\d+", mut)
            if not match:
                continue
            pos = int(match.group())
            if RBD_START <= pos <= RBD_END:
                kept.append(mut)
        return ",".join(kept)

    # 4. 生成 mutations 列
    df["mutations"] = df[sub_col].apply(_rbd_only)

    # 5. 构造输出 DataFrame
    out_df = pd.DataFrame({
        "clade":    df.get("clade", "unknown"),
        "variant":  df.get("variant", df["seqName"]),
        "mutations": df["mutations"]
    })

    # 6. 去掉无突变的行（可选）
    out_df = out_df[out_df["mutations"] != ""].reset_index(drop=True)

    # 7. 保存
    out_df.to_csv(out_csv, index=False, encoding="utf-8-sig")
    print(f"[✅] 已提取 RBD 突变并保存至：{out_csv}")
    print("\n预览前 5 行：")
    print(out_df.head())

# ----------------- CLI -----------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="从 Nextclade TSV 提取 RBD 突变")
    parser.add_argument("-i", "--input", default=DEFAULT_NEXTCLADE_TSV,
                        help="Nextclade TSV 文件路径")
    parser.add_argument("-o", "--output", default=DEFAULT_OUTPUT_CSV,
                        help="输出 CSV 文件路径")
    args = parser.parse_args()

    extract_rbd_mutations(args.input, args.output)