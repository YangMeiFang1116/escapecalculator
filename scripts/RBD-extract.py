import pandas as pd

# 文件地址
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\extracted_genes_result.csv"

# 定义 RBD 区域的氨基酸位置范围（319 - 541）
rbd_start = 319
rbd_end = 541

# 读取 CSV 文件
df = pd.read_csv(file_path)

# 提取突变位置的函数
def get_mutation_position(mutation):
    # 从突变字符串中提取数字部分，即氨基酸位置
    # 例如 "T19I" 提取出 19，"P25del" 提取出 25
    position = ''.join(filter(str.isdigit, mutation))
    return int(position) if position else None

# 应用函数，获取每个突变的位置
df['Mutation_Position'] = df['mutation'].apply(get_mutation_position)

# 判断是否在 RBD 区域
df['Is_RBD_Mutation'] = df['Mutation_Position'].apply(
    lambda x: 'Yes' if (x is not None and rbd_start <= x <= rbd_end) else 'No'
)

# 筛选出 RBD 区域的突变
rbd_mutations = df[df['Is_RBD_Mutation'] == 'Yes']

# 打印结果
print("发生在 RBD 区域的突变：")
print(rbd_mutations[['mutation', 'Mutation_Position']])

# 将结果保存为新的 CSV 文件，可根据需要修改输出文件路径和名称
output_file = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\rbd_mutations.csv"
rbd_mutations.to_csv(output_file, index=False)
print(f"结果已保存至：{output_file}")