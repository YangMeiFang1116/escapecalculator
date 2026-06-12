import pandas as pd
import os
from glob import glob

# 👉 设置你的文件夹路径（已修正引号问题）
folder_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate"
pattern = "*.csv"

# 获取所有 CSV 文件路径
file_list = glob(os.path.join(folder_path, pattern))

# 合并所有 CSV 文件
combined_df = pd.concat(
    [pd.read_csv(file, encoding="utf-8-sig").assign(source_file=os.path.basename(file)) for file in file_list],
    ignore_index=True
)

# 处理以 "Median Fold:" 开头的列，提取数字部分到新列
for col in combined_df.columns:
    if col.startswith("Median Fold:"):
        new_col = col.replace("Median Fold:", "").strip() + "_numeric"
        # 提取数字部分，包括可能的小数点和负号
        combined_df[new_col] = pd.to_numeric(
            combined_df[col].astype(str).str.extract(r"(-?\d+\.?\d*)")[0], 
            errors="coerce"
        )

# 保存合并后的 CSV 文件（UTF-8 with BOM，保留特殊字符）
output_path = os.path.join(folder_path, "combined_result.csv")
combined_df.to_csv(output_path, index=False, encoding="utf-8-sig")

# 打印统计信息
print(f"✅ 合并完成，共合并了 {len(file_list)} 个文件，总计 {combined_df.shape[0]} 行。")
print(f"📁 保存路径：{output_path}")
