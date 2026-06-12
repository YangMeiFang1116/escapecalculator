import os
import pandas as pd
import numpy as np
import yaml
import requests
import re
from Bio import SeqIO
from typing import Iterable, Optional, Dict, List, Set, Union
import time
from urllib.parse import urljoin
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')


# ============================================================================
# 1. 数据下载模块
# ============================================================================
class DataDownloader:
    """数据文件下载器"""
    
    # 所需文件和URL
    DATA_FILES = {
        "escape.csv": "https://raw.githubusercontent.com/jbloomlab/SARS2-RBD-escape-calc/main/results/escape.csv",
        "antibody_IC50s.csv": "https://raw.githubusercontent.com/jbloomlab/SARS2-RBD-escape-calc/main/results/antibody_IC50s.csv",
        "antibody_sources.csv": "https://raw.githubusercontent.com/jbloomlab/SARS2-RBD-escape-calc/main/results/antibody_sources.csv",
        "antibody_reweighting.csv": "https://raw.githubusercontent.com/jbloomlab/SARS2-RBD-escape-calc/main/results/antibody_reweighting.csv",
        "config.yaml": "https://raw.githubusercontent.com/jbloomlab/SARS2-RBD-escape-calc/main/data/config.yaml"
    }
    
    def __init__(self, data_dir: str = "escape_data"):
        """
        初始化下载器
        
        Args:
            data_dir: 数据文件保存目录
        """
        self.data_dir = Path(data_dir)
        self.data_dir.mkdir(parents=True, exist_ok=True)
        
    def download_file(self, filename: str, url: str, force_redownload: bool = False) -> bool:
        """
        下载单个文件
        
        Args:
            filename: 文件名
            url: 下载URL
            force_redownload: 是否强制重新下载
            
        Returns:
            是否成功下载
        """
        filepath = self.data_dir / filename
        
        # 检查文件是否已存在
        if filepath.exists() and not force_redownload:
            print(f"✅ 文件已存在: {filename} ({filepath.stat().st_size} bytes)")
            return True
            
        print(f"⬇️  正在下载: {filename}...")
        
        try:
            response = requests.get(url, timeout=30)
            response.raise_for_status()
            
            with open(filepath, 'wb') as f:
                f.write(response.content)
                
            print(f"✅ 下载完成: {filename} ({len(response.content)} bytes)")
            return True
            
        except requests.exceptions.RequestException as e:
            print(f"❌ 下载失败 {filename}: {str(e)}")
            return False
            
    def download_all(self, force_redownload: bool = False) -> bool:
        """
        下载所有必需的文件
        
        Args:
            force_redownload: 是否强制重新下载
            
        Returns:
            是否全部下载成功
        """
        print(f"📁 数据将保存到: {self.data_dir}")
        print("-" * 60)
        
        success_count = 0
        for filename, url in self.DATA_FILES.items():
            if self.download_file(filename, url, force_redownload):
                success_count += 1
                
        print("-" * 60)
        print(f"📊 下载统计: {success_count}/{len(self.DATA_FILES)} 个文件下载成功")
        
        return success_count == len(self.DATA_FILES)
        
    def get_file_path(self, filename: str) -> str:
        """
        获取文件的完整路径
        
        Args:
            filename: 文件名
            
        Returns:
            文件完整路径
        """
        return str(self.data_dir / filename)
        
    def list_files(self) -> List[str]:
        """
        列出已下载的文件
        
        Returns:
            文件列表
        """
        files = []
        for filepath in self.data_dir.glob("*"):
            if filepath.is_file():
                files.append(str(filepath))
        return files


# ============================================================================
# 2. Fasta序列处理模块
# ============================================================================
class FastaProcessor:
    """Fasta序列处理器"""
    
    def __init__(self):
        """初始化处理器"""
        # 常见的参考序列ID模式
        self.ref_patterns = [
            "Wuhan-Hu-1",
            "NC_045512.2",
            "MN908947.3",
            "Wuhan",
            "Hu-1",
            "REFERENCE",
            "REF",
            "Reference",
            "Consensus",
            "Wildtype"
        ]
        
    def extract_rbd_mutations(
        self,
        aligned_fasta_path: str,
        rbd_start_col: int = 330,
        rbd_end_col: int = 530,
        ref_seq_id: Optional[str] = None
    ) -> pd.DataFrame:
        """
        从比对后的Spike序列中提取RBD区域的突变位点
        
        Args:
            aligned_fasta_path: fasta文件路径
            rbd_start_col: RBD起始位置（0-based索引）
            rbd_end_col: RBD结束位置（0-based索引）
            ref_seq_id: 参考序列ID，如果为None则自动检测
            
        Returns:
            包含突变信息的DataFrame
        """
        print(f"\n🔍 正在读取fasta文件: {aligned_fasta_path}")
        
        try:
            # 读取fasta文件
            records = list(SeqIO.parse(aligned_fasta_path, "fasta"))
            if len(records) == 0:
                raise ValueError("fasta文件为空")
                
            print(f"✅ 已读取 {len(records)} 条序列")
            
            # 显示部分序列ID
            print("📋 序列ID示例（前10条）：")
            for i, record in enumerate(records[:10]):
                print(f"  {i+1:3d}. {record.id}")
            if len(records) > 10:
                print(f"  ... 还有 {len(records)-10} 条序列")
                
        except FileNotFoundError:
            raise FileNotFoundError(f"❌ 文件不存在: {aligned_fasta_path}")
        except Exception as e:
            raise ValueError(f"❌ 读取fasta文件失败: {str(e)}")
            
        # 查找参考序列
        ref_record = self._find_reference_sequence(records, ref_seq_id)
        if ref_record is None:
            print("⚠️  未找到标准参考序列，使用第一条序列作为参考")
            ref_record = records[0]
            
        print(f"✅ 参考序列: {ref_record.id}")
        ref_seq = str(ref_record.seq)
        
        # 提取突变位点
        print(f"🔬 正在提取RBD突变位点（位置 {rbd_start_col}-{rbd_end_col}）...")
        result = []
        
        for i, record in enumerate(records):
            seq_id = record.id
            query_seq = str(record.seq)
            
            # 跳过参考序列
            if record.id == ref_record.id:
                continue
                
            mutations = []
            
            # 确保序列长度一致
            min_len = min(len(ref_seq), len(query_seq))
            start_idx = max(0, rbd_start_col)
            end_idx = min(min_len - 1, rbd_end_col)
            
            for col in range(start_idx, end_idx + 1):
                ref_aa = ref_seq[col]
                query_aa = query_seq[col]
                
                # 跳过gap字符和非氨基酸字符
                if (ref_aa != '-' and query_aa != '-' and 
                    ref_aa in 'ACDEFGHIKLMNPQRSTVWY' and 
                    query_aa in 'ACDEFGHIKLMNPQRSTVWY' and 
                    ref_aa != query_aa):
                    
                    # 转换为1-based位置（Spike蛋白位置）
                    spike_pos = col + 1
                    mutations.append(spike_pos)
            
            result.append({
                "sequence_id": seq_id,
                "rbd_mutations": sorted(list(set(mutations))),
                "mutation_count": len(mutations)
            })
            
            # 显示进度
            if (i + 1) % 50 == 0 or (i + 1) == len(records):
                print(f"  已处理 {i + 1}/{len(records)} 条序列")
        
        df = pd.DataFrame(result)
        print(f"✅ 突变提取完成，共处理 {len(df)} 条序列")
        return df
        
    def _find_reference_sequence(self, records, ref_seq_id: Optional[str] = None):
        """
        查找参考序列
        
        Args:
            records: SeqRecord列表
            ref_seq_id: 指定的参考序列ID
            
        Returns:
            参考序列记录或None
        """
        # 如果指定了参考序列ID
        if ref_seq_id:
            for record in records:
                if ref_seq_id in record.id:
                    return record
            print(f"⚠️  未找到指定参考序列: {ref_seq_id}")
            
        # 自动查找参考序列
        for pattern in self.ref_patterns:
            for record in records:
                if pattern in record.id:
                    print(f"🔍 找到参考序列模式: '{pattern}' -> {record.id}")
                    return record
                    
        return None


# ============================================================================
# 3. 免疫逃逸计算模块
# ============================================================================
class EscapeCalculator:
    """免疫逃逸计算器"""
    
    def __init__(
        self,
        escape: str,
        antibody_ic50s: str,
        antibody_sources: str,
        antibody_reweighting: str,
        config: str,
        mut_escape_strength: Optional[float] = None,
        weight_by_neg_log_ic50: Optional[bool] = None,
        study: Optional[str] = None,
        virus: Optional[str] = None,
        sources: Optional[Dict] = None,
        reweight: Optional[bool] = None,
        verbose: bool = True
    ):
        """
        初始化计算器
        
        Args:
            escape: escape.csv文件路径
            antibody_ic50s: antibody_IC50s.csv文件路径
            antibody_sources: antibody_sources.csv文件路径
            antibody_reweighting: antibody_reweighting.csv文件路径
            config: config.yaml文件路径
            mut_escape_strength: 突变逃逸强度因子
            weight_by_neg_log_ic50: 是否使用IC50的负对数作为权重
            study: 研究类型筛选
            virus: 病毒株类型
            sources: 数据源筛选配置
            reweight: 是否重新加权
            verbose: 是否显示详细信息
        """
        self.verbose = verbose
        
        try:
            # 1. 加载配置文件
            self._load_config(config)
            
            # 2. 加载数据文件
            self._load_data_files(escape, antibody_ic50s, antibody_sources, antibody_reweighting)
            
            # 3. 验证和合并数据
            self._validate_and_merge_data()
            
            # 4. 设置参数
            self._set_parameters(
                mut_escape_strength, 
                weight_by_neg_log_ic50, 
                study, 
                virus, 
                sources, 
                reweight
            )
            
            # 5. 过滤数据
            self._filter_data()
            
            # 6. 计算负对数IC50
            self.data = self.data.assign(
                neg_log_ic50=lambda x: -np.log10(x["IC50"])
            ).drop(columns="IC50")
            
            if self.verbose:
                print(f"✅ 计算器初始化成功")
                print(f"   - RBD范围: {self.rbd_start}-{self.rbd_end}")
                print(f"   - 病毒株: {self.virus}")
                print(f"   - 抗体数量: {self.data['antibody'].nunique()}")
                print(f"   - 数据行数: {len(self.data)}")
                
        except FileNotFoundError as e:
            raise FileNotFoundError(f"❌ 数据文件未找到: {str(e)}")
        except Exception as e:
            raise RuntimeError(f"❌ 初始化失败: {str(e)}")
            
    def _load_config(self, config_path: str):
        """加载配置文件"""
        if self.verbose:
            print(f"📄 正在加载配置文件: {config_path}")
            
        try:
            if config_path.startswith("http"):
                config_text = requests.get(config_path).content.decode("utf-8")
            else:
                with open(config_path, "r", encoding="utf-8") as f:
                    config_text = f.read()
                    
            config = yaml.safe_load(config_text)
            
            self.rbd_start = config["sites"]["start"]
            self.rbd_end = config["sites"]["end"]
            self.sites = set(range(self.rbd_start, self.rbd_end + 1))
            self.default_config = config
            
        except Exception as e:
            raise ValueError(f"❌ 加载配置文件失败: {str(e)}")
            
    def _load_data_files(self, escape_path, ic50_path, sources_path, reweight_path):
        """加载数据文件"""
        if self.verbose:
            print("📊 正在加载数据文件...")
            
        # 检查文件是否存在
        for path, name in zip(
            [escape_path, ic50_path, sources_path, reweight_path],
            ["escape.csv", "antibody_IC50s.csv", "antibody_sources.csv", "antibody_reweighting.csv"]
        ):
            if not os.path.exists(path):
                raise FileNotFoundError(f"{name}: {path}")
                
        # 读取数据
        try:
            self.escape = pd.read_csv(escape_path)
            self.antibody_ic50s = pd.read_csv(ic50_path)
            self.antibody_sources = pd.read_csv(sources_path)
            self.antibody_reweighting = pd.read_csv(reweight_path)
            
            if self.verbose:
                print(f"  ✅ escape.csv: {len(self.escape)} 行")
                print(f"  ✅ antibody_IC50s.csv: {len(self.antibody_ic50s)} 行")
                print(f"  ✅ antibody_sources.csv: {len(self.antibody_sources)} 行")
                print(f"  ✅ antibody_reweighting.csv: {len(self.antibody_reweighting)} 行")
                
        except Exception as e:
            raise ValueError(f"❌ 读取数据文件失败: {str(e)}")
            
    def _validate_and_merge_data(self):
        """验证数据格式并合并"""
        if self.verbose:
            print("🔍 正在验证数据格式...")
            
        # 验证列名
        required_cols = {
            "escape.csv": {"antibody", "site", "escape"},
            "antibody_IC50s.csv": {"antibody", "virus", "IC50"},
            "antibody_sources.csv": {"antibody", "source", "study"},
            "antibody_reweighting.csv": {"antibody", "reweight"}
        }
        
        for df_name, df, required_set in zip(
            ["escape.csv", "antibody_IC50s.csv", "antibody_sources.csv", "antibody_reweighting.csv"],
            [self.escape, self.antibody_ic50s, self.antibody_sources, self.antibody_reweighting],
            required_cols.values()
        ):
            actual_cols = set(df.columns)
            if not required_set.issubset(actual_cols):
                missing = required_set - actual_cols
                raise ValueError(f"❌ {df_name} 缺少列: {missing}")
                
        # 合并数据
        if self.verbose:
            print("🔄 正在合并数据...")
            
        self.data = (
            self.escape
            .merge(self.antibody_ic50s, on="antibody")
            .merge(self.antibody_sources, on="antibody")
            .merge(self.antibody_reweighting, on="antibody", how="left")
            .assign(reweight=lambda x: x["reweight"].fillna(1.0))
        )
        
    def _set_parameters(self, mut_escape_strength, weight_by_neg_log_ic50, study, virus, sources, reweight):
        """设置计算参数"""
        if self.verbose:
            print("⚙️  正在设置计算参数...")
            
        self.mut_escape_strength = mut_escape_strength or self.default_config.get("init_mutation_escape_strength", 1.0)
        self.weight_by_neg_log_ic50 = weight_by_neg_log_ic50 or self.default_config.get("init_weight_by_neg_log_IC50", True)
        self.study = study or self.default_config.get("init_study", "any")
        self.virus = virus or self.default_config.get("init_virus", "WT")
        self.sources = sources or self.default_config.get("init_sources", {"include_exclude": "exclude", "sources": []})
        self.reweight = reweight or self.default_config.get("init_reweight", True)
        
    def _filter_data(self):
        """根据参数过滤数据"""
        if self.verbose:
            print(f"🔎 正在过滤数据 (virus={self.virus}, study={self.study})...")
            
        # 过滤病毒株
        initial_count = len(self.data)
        self.data = self.data.query("virus == @self.virus").drop(columns="virus")
        
        if self.verbose and len(self.data) < initial_count:
            print(f"  ✅ 根据病毒株过滤: {initial_count} -> {len(self.data)} 行")
            
        # 过滤研究类型
        if self.study != "any":
            initial_count = len(self.data)
            self.data = self.data.query("study == @self.study").drop(columns="study")
            
            if self.verbose and len(self.data) < initial_count:
                print(f"  ✅ 根据研究类型过滤: {initial_count} -> {len(self.data)} 行")
                
        # 过滤数据源
        include_exclude = self.sources.get("include_exclude", "exclude")
        source_list = self.sources.get("sources", [])
        
        if source_list:
            initial_count = len(self.data)
            
            if include_exclude == "include":
                self.data = self.data.query("source in @source_list").drop(columns="source")
            else:
                self.data = self.data.query("source not in @source_list").drop(columns="source")
                
            if self.verbose and len(self.data) < initial_count:
                print(f"  ✅ 根据数据源过滤: {initial_count} -> {len(self.data)} 行")
                
    def binding_retained(self, mutated_sites: Iterable[int]) -> float:
        """
        计算突变位点保留的结合力比例
        
        Args:
            mutated_sites: 突变位点列表
            
        Returns:
            保留的结合力比例 (0-1)
        """
        mutated_sites = set(mutated_sites)
        
        # 验证位点是否在RBD范围内
        invalid = mutated_sites - self.sites
        if invalid:
            raise ValueError(
                f"❌ 无效位点: {sorted(invalid)}\n"
                f"   有效RBD范围: {self.rbd_start}-{self.rbd_end}"
            )
            
        # 如果没有突变，返回1.0
        if not mutated_sites:
            return 1.0
            
        # 计算每个抗体的结合力保留
        try:
            # 标记突变位点
            df = self.data.copy()
            df["mutated"] = df["site"].isin(mutated_sites).astype(int)
            
            # 计算每个位点的结合力保留
            df["site_bind_retain"] = 1 - df["escape"] * df["mutated"]
            
            # 按抗体分组，计算每个抗体的结合力保留（乘积）
            antibody_data = (
                df
                .groupby(["antibody", "neg_log_ic50", "reweight"])
                .agg(antibody_bind_retain=("site_bind_retain", "prod"))
                .reset_index()
            )
            
            # 应用突变逃逸强度因子
            antibody_data["antibody_bind_retain"] = antibody_data["antibody_bind_retain"].pow(
                self.mut_escape_strength
            )
            
            # 计算权重
            if self.weight_by_neg_log_ic50:
                antibody_data["weight"] = antibody_data["neg_log_ic50"]
            else:
                antibody_data["weight"] = 1.0
                
            if self.reweight:
                antibody_data["weight"] = antibody_data["weight"] * antibody_data["reweight"]
                
            # 计算加权平均值
            antibody_data["weighted_retain"] = antibody_data["antibody_bind_retain"] * antibody_data["weight"]
            
            total_weight = antibody_data["weight"].sum()
            if total_weight == 0:
                return 1.0
                
            result = antibody_data["weighted_retain"].sum() / total_weight
            
            return round(float(result), 4)
            
        except Exception as e:
            print(f"❌ 计算结合力保留时出错: {str(e)}")
            return 0.0


# ============================================================================
# 4. 主程序
# ============================================================================
def main():
    """主程序"""
    print("=" * 70)
    print("         SARS-CoV-2 Spike RBD 免疫逃逸评分计算器")
    print("=" * 70)
    
    # ========================================================================
    # 1. 设置文件路径
    # ========================================================================
    print("\n🚀 步骤1: 设置文件路径")
    
    # 用户数据
    ALIGNED_FASTA_PATH = r"C:\Users\yangmeifang\Desktop\23-25-spike-RBD.fas"
    
    # 数据保存目录（在当前目录下创建）
    BASE_DIR = Path.cwd()
    DATA_DIR = BASE_DIR / "escape_data"
    OUTPUT_PATH = BASE_DIR / "免疫逃逸评分结果.csv"
    
    print(f"📁 数据目录: {DATA_DIR}")
    print(f"📁 输入文件: {ALIGNED_FASTA_PATH}")
    print(f"📁 输出文件: {OUTPUT_PATH}")
    
    # ========================================================================
    # 2. 下载数据文件
    # ========================================================================
    print("\n🚀 步骤2: 下载数据文件")
    
    downloader = DataDownloader(data_dir=DATA_DIR)
    
    # 检查是否需要下载
    need_download = False
    for filename in downloader.DATA_FILES.keys():
        if not (DATA_DIR / filename).exists():
            need_download = True
            break
            
    if need_download:
        print("📥 检测到缺失的数据文件，开始下载...")
        success = downloader.download_all(force_redownload=False)
        if not success:
            print("❌ 数据文件下载失败，请检查网络连接")
            return
    else:
        print("✅ 所有数据文件已存在，跳过下载")
        
    # ========================================================================
    # 3. 从fasta文件提取突变位点
    # ========================================================================
    print("\n🚀 步骤3: 从fasta文件提取RBD突变位点")
    
    processor = FastaProcessor()
    
    try:
        mutation_df = processor.extract_rbd_mutations(
            aligned_fasta_path=ALIGNED_FASTA_PATH,
            rbd_start_col=330,  # 注意：这是0-based索引
            rbd_end_col=530,    # 对应1-based的331-531位置
            ref_seq_id=None     # 自动检测参考序列
        )
        
        print("\n📊 突变位点提取结果预览:")
        print(mutation_df.head())
        
        # 显示统计信息
        print(f"\n📈 突变统计:")
        print(f"   - 总序列数: {len(mutation_df)}")
        print(f"   - 平均突变数: {mutation_df['mutation_count'].mean():.2f}")
        print(f"   - 突变范围: {mutation_df['mutation_count'].min()} - {mutation_df['mutation_count'].max()}")
        
    except Exception as e:
        print(f"❌ 提取突变位点失败: {str(e)}")
        return
        
    # ========================================================================
    # 4. 计算免疫逃逸评分
    # ========================================================================
    print("\n🚀 步骤4: 计算免疫逃逸评分")
    
    try:
        # 初始化计算器
        print("🔧 正在初始化免疫逃逸计算器...")
        
        calc = EscapeCalculator(
            escape=downloader.get_file_path("escape.csv"),
            antibody_ic50s=downloader.get_file_path("antibody_IC50s.csv"),
            antibody_sources=downloader.get_file_path("antibody_sources.csv"),
            antibody_reweighting=downloader.get_file_path("antibody_reweighting.csv"),
            config=downloader.get_file_path("config.yaml"),
            virus="WT",  # 使用野生型病毒株
            study="any",
            verbose=True
        )
        
        print(f"\n🎯 开始计算 {len(mutation_df)} 条序列的免疫逃逸评分...")
        
        # 计算逃逸评分
        escape_scores = []
        total_sequences = len(mutation_df)
        
        start_time = time.time()
        for idx, row in mutation_df.iterrows():
            try:
                # 计算结合力保留比例
                binding_retained = calc.binding_retained(row["rbd_mutations"])
                # 计算逃逸评分 = 1 - 结合力保留
                escape_score = 1 - binding_retained
                
                escape_scores.append({
                    "sequence_id": row["sequence_id"],
                    "mutation_count": row["mutation_count"],
                    "binding_retained": binding_retained,
                    "escape_score": escape_score
                })
                
                # 显示进度
                if (idx + 1) % 20 == 0 or (idx + 1) == total_sequences:
                    elapsed = time.time() - start_time
                    speed = (idx + 1) / elapsed if elapsed > 0 else 0
                    print(f"  已计算 {idx + 1}/{total_sequences} 条序列 "
                          f"({(idx + 1)/total_sequences*100:.1f}%, {speed:.1f} 条/秒)")
                    
            except Exception as e:
                print(f"❌ 计算序列 {row['sequence_id']} 失败: {str(e)}")
                escape_scores.append({
                    "sequence_id": row["sequence_id"],
                    "mutation_count": row["mutation_count"],
                    "binding_retained": np.nan,
                    "escape_score": np.nan
                })
        
        # 创建结果DataFrame
        result_df = pd.DataFrame(escape_scores)
        
        # 合并突变位点信息
        result_df = pd.merge(
            result_df,
            mutation_df[["sequence_id", "rbd_mutations"]],
            on="sequence_id",
            how="left"
        )
        
        # 重新排列列顺序
        result_df = result_df[[
            "sequence_id",
            "mutation_count",
            "binding_retained",
            "escape_score",
            "rbd_mutations"
        ]]
        
        print(f"\n✅ 计算完成！用时 {time.time() - start_time:.1f} 秒")
        
    except Exception as e:
        print(f"❌ 初始化计算器或计算过程中出错: {str(e)}")
        return
        
    # ========================================================================
    # 5. 保存和显示结果
    # ========================================================================
    print("\n🚀 步骤5: 保存结果")
    
    try:
        # 保存结果到CSV
        result_df.to_csv(OUTPUT_PATH, index=False, encoding='utf-8-sig')
        print(f"💾 结果已保存到: {OUTPUT_PATH}")
        
        # 显示结果预览
        print("\n📊 结果预览:")
        print(result_df.head(10))
        
        # 显示统计信息
        print(f"\n📈 结果统计:")
        print(f"   - 总序列数: {len(result_df)}")
        print(f"   - 有效评分数: {result_df['escape_score'].notna().sum()}")
        print(f"   - 逃逸评分均值: {result_df['escape_score'].mean():.3f}")
        print(f"   - 逃逸评分范围: {result_df['escape_score'].min():.3f} - {result_df['escape_score'].max():.3f}")
        
        # 显示评分最高的序列
        if len(result_df) > 0 and result_df['escape_score'].notna().any():
            max_escape = result_df.loc[result_df['escape_score'].idxmax()]
            min_escape = result_df.loc[result_df['escape_score'].idxmin()]
            
            print(f"\n🏆 逃逸能力最强的序列:")
            print(f"   - ID: {max_escape['sequence_id']}")
            print(f"   - 逃逸评分: {max_escape['escape_score']:.3f}")
            print(f"   - 突变数: {max_escape['mutation_count']}")
            
            print(f"\n🔬 逃逸能力最弱的序列:")
            print(f"   - ID: {min_escape['sequence_id']}")
            print(f"   - 逃逸评分: {min_escape['escape_score']:.3f}")
            print(f"   - 突变数: {min_escape['mutation_count']}")
            
    except Exception as e:
        print(f"❌ 保存结果失败: {str(e)}")
        return
        
    print("\n" + "=" * 70)
    print("✨ 程序执行完成！")
    print("=" * 70)


# ============================================================================
# 程序入口
# ============================================================================
if __name__ == "__main__":
    # 记录开始时间
    total_start_time = time.time()
    
    try:
        main()
    except KeyboardInterrupt:
        print("\n⚠️  用户中断程序执行")
    except Exception as e:
        print(f"\n❌ 程序执行出错: {str(e)}")
    finally:
        total_elapsed = time.time() - total_start_time
        print(f"\n⏱️  总运行时间: {total_elapsed:.1f} 秒")