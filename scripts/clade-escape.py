import pandas as pd

# 文件地址
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\escape_calculation_results.csv"

# 读取 CSV 文件
df = pd.read_csv(file_path, encoding="utf-8-sig")

# 按 'Clade' 和 'mutation' 分组，保留每组第一条记录
df_unique = df.groupby(['Clade', 'mutation']).first().reset_index()

# 打印去重后的结果（前5行预览）
print("去重后结果预览（前5行）：")
print(df_unique.head())

# 保存去重后的结果到新文件
output_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\unique_clade_mutation.csv"
df_unique.to_csv(output_path, index=False, encoding="utf-8-sig")

print(f"\n去重完成！结果已保存至：{output_path}")