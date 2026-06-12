import pandas as pd

# 文件路径
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\extracted_mutations.csv"

# 读取 CSV 文件
df = pd.read_csv(file_path)

# 确保存在 Mutation 列
if "Mutation" not in df.columns:
    print("文件中不存在 Mutation 列，请检查列名是否正确。")
else:
    # 统计每个突变出现的次数
    mutation_counts = df["Mutation"].value_counts()
    
    # 计算每个突变的频率（次数 / 样本总数 242）
    total_samples = 242
    mutation_frequency = mutation_counts / total_samples
    
    # 打印突变频率
    print("氨基酸突变频率（基于242个样本）：")
    print(mutation_frequency)

    # 将结果保存到CSV文件（已取消注释）
    result_df = mutation_frequency.reset_index()
    result_df.columns = ["Mutation", "Frequency"]  # 重命名列名以便清晰理解
    result_df.to_csv("mutation_frequency.csv", index=False)
    print("突变频率结果已保存到 mutation_frequency.csv 文件")
