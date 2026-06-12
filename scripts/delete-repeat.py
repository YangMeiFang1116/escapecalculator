import pandas as pd
import re  # 添加正则表达式模块的导入

# 表格文件路径
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\escape_calculation_results.csv"

# 读取 CSV 文件
df = pd.read_csv(file_path, encoding="utf-8-sig")

# 确保突变位点列存在（根据实际列名调整，这里假设列名为'mutated_sites'）
mutated_sites_col = "mutated_sites"  # 请确认实际列名是否为'mutated_sites'
if mutated_sites_col not in df.columns:
    raise ValueError(f"文件中未找到 '{mutated_sites_col}' 列，请检查列名是否正确。可用列名：{df.columns.tolist()}")

# 提取每个突变位点的数字（如 "[371, 373]" → 提取主要位点或所有位点的字符串表示）
def extract_site(site_str):
    if pd.isna(site_str):
        return None
    # 从字符串中提取所有数字（处理单个或多个位点的情况）
    sites = re.findall(r'\d+', str(site_str))
    # 将位点转换为字符串（如 ["371", "373"] → "371,373"），确保组合位点也能去重
    return ",".join(sites) if sites else None

# 提取位点并创建用于去重的临时列
df["site_identifier"] = df[mutated_sites_col].apply(extract_site)

# 按提取的位点标识符去重，保留第一条记录（包含所有原始信息）
df_unique = df.drop_duplicates(subset="site_identifier", keep="first").drop(columns="site_identifier")

# 保存结果到新文件
output_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\unique_mutations_with_info.csv"
df_unique.to_csv(output_path, index=False, encoding="utf-8-sig")

print(f"去重完成！共保留 {len(df_unique)} 条不重复的突变记录。")
print(f"结果已保存至：{output_path}")
