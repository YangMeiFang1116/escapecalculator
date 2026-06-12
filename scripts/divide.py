import pandas as pd

# 读取指定的CSV文件
file_path = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\mutation-list\extracted_genes_result.csv"
df = pd.read_csv(file_path, encoding="utf-8-sig")

# 检查是否存在"Is Unusual"列
if "Is Unusual" not in df.columns:
    # 尝试常见的列名变体检查
    possible_columns = [col for col in df.columns if "unusual" in col.lower()]
    print(f"错误：数据中不存在'Is Unusual'列")
    if possible_columns:
        print(f"但发现可能的相似列名：{possible_columns}")
    print("请检查列名并修改代码后重试")
else:
    # 拆分数据
    df_no = df[df["Is Unusual"] == "No"]
    df_yes = df[df["Is Unusual"] == "Yes"]
    
    # 定义输出文件路径（与源文件同目录）
    output_no = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\mutation-list\extracted_genes_is_unusual_no.csv"
    output_yes = r"D:\长新冠课题\基因突变+免疫逃逸文章\2022-2025-免疫逃逸\analysis-reports\mutation-list\extracted_genes_is_unusual_yes.csv"
    
    # 保存文件
    df_no.to_csv(output_no, index=False, encoding="utf-8-sig")
    df_yes.to_csv(output_yes, index=False, encoding="utf-8-sig")
    
    # 打印结果信息
    print(f"拆分完成！")
    print(f"Is Unusual = No 的数据共 {len(df_no)} 行，已保存至：{output_no}")
    print(f"Is Unusual = Yes 的数据共 {len(df_yes)} 行，已保存至：{output_yes}")
