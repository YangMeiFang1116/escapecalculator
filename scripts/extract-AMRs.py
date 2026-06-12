import pandas as pd

# 文件路径
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\mutation-list\combined_result.csv"

# 读取 CSV 文件
df = pd.read_csv(file_path)

# 定义需要提取的基因列表
target_genes = ["3CLpro", "PLpro", "RdRP", "S"]

# 提取目标基因的突变数据
target_mutations = df[df["Gene"].isin(target_genes)]

# 打印提取的结果
print(target_mutations)

# 将结果保存到新的 CSV 文件（已取消注释）
target_mutations.to_csv("extracted_mutations.csv", index=False)
print("提取结果已保存到 extracted_mutations.csv 文件")
