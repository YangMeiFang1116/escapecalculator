import pandas as pd

# 文件地址
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\clade-escape.xlsx"

# 读取 Excel 文件
df = pd.read_excel(file_path)

# 生成透视表：行=Clade，列=mutation，值=escape_score
# 若存在重复的 (Clade, mutation) 组合，取平均值聚合
pivot_df = df.pivot_table(
    index="Clade",
    columns="mutation",
    values="escape_score",
    aggfunc="mean"  # 重复时取平均值，可根据需求改为"first"（取第一个值）等
)

# 重置列名并整理格式
pivot_df.columns.name = None  # 去除列名的层级标签
pivot_df = pivot_df.reset_index()  # 让 Clade 作为普通列

# 保存结果到新文件
output_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\formatted_clade_mutation.xlsx"
pivot_df.to_excel(output_path, index=False)

print(f"转换完成！结果已保存至：{output_path}")