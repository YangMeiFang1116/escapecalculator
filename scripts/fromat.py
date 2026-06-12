import pandas as pd

# 文件路径
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\mutations_escape-作图.csv"

# 读取CSV文件
try:
    df = pd.read_csv(file_path, encoding="utf-8-sig")
    print(f"成功读取文件，共 {len(df)} 行数据")
except Exception as e:
    print(f"读取文件失败：{str(e)}")
    exit()

# 检查mutation列是否存在
if "mutation" not in df.columns:
    print(f"错误：文件中未找到'mutation'列，可用列名：{df.columns.tolist()}")
    exit()

# 按mutation列的首字母顺序排序（A-Z）
# 提取mutation的第一个字符作为排序键，确保按字母顺序排列
df_sorted = df.sort_values(by="mutation", key=lambda x: x.str[0].str.upper())

# 保存排序后的结果
output_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\mutations_escape-作图_sorted.csv"
df_sorted.to_csv(output_path, index=False, encoding="utf-8-sig")

print(f"排序完成！已按mutation首字母顺序（A-Z）排列")
print(f"结果保存至：{output_path}")
print("\n排序后前5行预览：")
print(df_sorted[["mutation"]].head())
