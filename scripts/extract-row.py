import pandas as pd

# 定义文件路径
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\escape-calculate\combined_result.csv"

# 读取CSV文件
df = pd.read_csv(file_path, encoding="utf-8-sig")

# 显示所有列名，帮助确认正确的基因列名称
print("CSV文件中的所有列名：")
print(df.columns.tolist())

# 请根据实际列名修改下面的基因列名称（例如可能是"Gene"、"GENE"等）
gene_column = "Gene"  # 这里假设正确列名是"Gene"，请根据实际情况修改

# 定义要提取的基因列表
target_genes = [ "S"]

try:
    # 提取指定基因的行
    result_df = df[df[gene_column].isin(target_genes)]
    
    # 打印提取结果的基本信息
    print(f"\n成功提取 {len(result_df)} 行数据")
    print(f"包含的基因类型：{result_df[gene_column].unique().tolist()}")
    
    # 保存提取结果到新的CSV文件
    output_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\mutation-list\extracted_genes_result.csv"
    result_df.to_csv(output_path, index=False, encoding="utf-8-sig")
    
    print(f"提取结果已保存至：{output_path}")
except KeyError as e:
    print(f"\n错误：找不到列名 '{e}'，请检查基因列名称是否正确")
    print("请根据上面显示的列名，修改代码中的 'gene_column' 变量")
