# Escape Calculator - SARS-CoV-2 Spike Protein Mutation Analysis

基于 [Bloom 实验室的 SARS2_RBD_Ab_escape_maps](https://jbloomlab.github.io/SARS2_RBD_Ab_escape_maps/escape-calc/) 的逃逸计算器框架，使用 **Spike 蛋白** 数据进行免疫逃逸分析。

## 项目结构

`
escapecalculator/
├── escapecalculator-spike.py   # 主计算脚本
├── data/                       # 原始数据
│   ├── escape.csv              # 逃逸数据
│   ├── antibody_IC50s.csv      # 抗体 IC50 值
│   ├── antibody_sources.csv    # 抗体来源
│   └── antibody_reweighting.csv # 抗体权重
├── processed_data/             # 处理后的数据
│   └── mutation_frequency.csv  # 突变频率数据
├── scripts/                    # 辅助脚本
│   ├── calculate-mutation-frequency.py
│   ├── clade-escape.py
│   ├── RBD-extract.py
│   └── ...
└── README.md
`

## 使用方式

运行主计算脚本：

`ash
python escapecalculator-spike.py
`

## 数据来源与引用

本项目的原始数据和方法基于 [Bloom 实验室](https://jbloomlab.github.io/SARS2_RBD_Ab_escape_maps/escape-calc/) 的工作，数据替换为作者自己的 Spike 蛋白突变与免疫逃逸分析数据。
