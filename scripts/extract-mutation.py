import pandas as pd

# 图一中的突变位点列表（按要求顺序排列）
target_mutations = [
    "Y505H", "V483del", "V445P", "V445H", "T523N", "T478R", "T478K", "T478I",
    "T376A", "S494P", "S477N", "S375F", "S373P", "S371F", "R408S", "R403K",
    "R346T", "Q498R", "Q493R", "Q493E", "P384S", "N501Y", "N481K", "N460K",
    "N450D", "N440K", "L513F", "L455S", "L455F", "L452W", "L452R", "L368I",
    "K458N", "K444T", "K417N", "K356T", "I332V", "G446S", "G339H", "G339D",
    "F490S", "F486S", "F486P", "F486I", "F456L", "E484K", "E484A", "D405N",
    "A520S", "A475V", "A435S", "A344del"
]

# 文件路径
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\escape_calculation_results.csv"

# 读取 CSV 文件
df = pd.read_csv(file_path, encoding="utf-8-sig")

# 筛选出包含目标突变位点的行
filtered_df = df[df["mutation"].isin(target_mutations)]

# 去重，保留每个 mutation 的第一条记录
unique_df = filtered_df.drop_duplicates(subset="mutation", keep="first")

# 将 mutation 列设置为 Categorical 类型，指定排序顺序为 target_mutations
unique_df["mutation"] = pd.Categorical(unique_df["mutation"], categories=target_mutations, ordered=True)

# 按照 mutation 的指定顺序排序
sorted_df = unique_df.sort_values(by="mutation")

# 保留需要的列（根据图二，保留 Sequence Name、Clade、mutation、mutated_sites、binding_retained、escape_score）
# 请根据实际列名调整，假设列名与图二一致
required_columns = ["Sequence Name", "Clade", "mutation", "mutated_sites", "binding_retained", "escape_score"]
# 检查列是否存在，若实际列名有差异，需对应修改
for col in required_columns:
    if col not in sorted_df.columns:
        print(f"警告：列 '{col}' 不存在于数据中，可用列：{sorted_df.columns.tolist()}")
        # 若有列名差异，可在此处进行映射，例如：
        # if col == "Sequence Name" and "sequence_name" in sorted_df.columns:
        #     sorted_df = sorted_df.rename(columns={"sequence_name": "Sequence Name"})

# 提取需要的列
result_df = sorted_df[required_columns]

# 保存结果到新文件
output_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\target_mutations_results.csv"
result_df.to_csv(output_path, index=False, encoding="utf-8-sig")

print(f"已提取 {len(result_df)} 条唯一突变位点记录，保存至：{output_path}")
print("前5条结果预览：")
print(result_df.head())