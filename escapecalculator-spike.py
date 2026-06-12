import pandas as pd
import numpy as np
import yaml
import requests
from Bio import SeqIO
from typing import Iterable, Optional, Dict


class EscapeCalculator:
    def __init__(
        self,
        escape: str = "data/escape.csv",
        antibody_ic50s: str = "data/antibody_IC50s.csv",
        antibody_sources: str = "data/antibody_sources.csv",
        antibody_reweighting: str = "data/antibody_reweighting.csv",
        config: str = "data/config.yaml",
        mut_escape_strength: Optional[float] = None,
        weight_by_neg_log_ic50: Optional[bool] = None,
        study: Optional[str] = None,
        virus: Optional[str] = None,
        sources: Optional[Dict] = None,
        reweight: Optional[bool] = None,
    ):
        try:
            # 鍔犺浇鏁版嵁鏂囦欢
            self.escape = pd.read_csv(escape)
            self.antibody_ic50s = pd.read_csv(antibody_ic50s)
            self.antibody_sources = pd.read_csv(antibody_sources)
            self.antibody_reweighting = pd.read_csv(antibody_reweighting)

            # 鏁版嵁鏍煎紡楠岃瘉
            antibodies = set(self.escape["antibody"])
            assert set(self.escape.columns) == {"antibody", "site", "escape"}, "escape.csv鏍煎紡閿欒"
            assert set(self.antibody_ic50s.columns) == {"antibody", "virus", "IC50"}, "antibody_ic50s.csv鏍煎紡閿欒"
            assert set(self.antibody_sources.columns) == {"antibody", "source", "study"}, "antibody_sources.csv鏍煎紡閿欒"
            assert set(self.antibody_reweighting.columns) == {"antibody", "reweight"}, "antibody_reweighting.csv鏍煎紡閿欒"

            # 鍚堝苟鏁版嵁
            self.data = (
                self.escape
                .merge(self.antibody_ic50s, on="antibody")
                .merge(self.antibody_sources, on="antibody")
                .merge(self.antibody_reweighting, on="antibody", how="left")
                .assign(reweight=lambda x: x["reweight"].fillna(1))
            )

            # 鍔犺浇閰嶇疆鏂囦欢
            if config.startswith("http"):
                config_text = requests.get(config).content.decode("utf-8")
            else:
                with open(config, "r", encoding="utf-8") as f:
                    config_text = f.read()
            config = yaml.safe_load(config_text)
            self.rbd_start = config["sites"]["start"]
            self.rbd_end = config["sites"]["end"]
            self.sites = set(range(self.rbd_start, self.rbd_end + 1))

            # 鍒濆鍖栧弬鏁?
            self.mut_escape_strength = mut_escape_strength or config["init_mutation_escape_strength"]
            self.weight_by_neg_log_ic50 = weight_by_neg_log_ic50 or config["init_weight_by_neg_log_IC50"]
            self.study = study or config["init_study"]
            self.virus = virus or config["init_virus"]
            self.sources = sources or config["init_sources"]
            self.reweight = reweight or config["init_reweight"]

            # 杩囨护鏁版嵁
            self.data = self.data.query("virus == @self.virus").drop(columns="virus")
            if self.study != "any":
                self.data = self.data.query("study == @self.study").drop(columns="study")
            
            include_exclude = self.sources["include_exclude"]
            source_list = self.sources["sources"]
            if include_exclude == "include":
                self.data = self.data.query("source in @source_list").drop(columns="source")
            else:
                self.data = self.data.query("source not in @source_list").drop(columns="source")

            # 澶勭悊IC50鏁版嵁
            self.data = self.data.assign(
                neg_log_ic50=lambda x: -np.log(x["IC50"] / 10)
            ).drop(columns="IC50")

            print(f"鉁?璁＄畻鍣ㄥ垵濮嬪寲鎴愬姛锛圧BD鑼冨洿锛歿self.rbd_start}-{self.rbd_end}锛?)

        except FileNotFoundError as e:
            raise FileNotFoundError(f"鏁版嵁鏂囦欢鏈壘鍒帮細{e.filename}")
        except Exception as e:
            raise RuntimeError(f"鍒濆鍖栧け璐ワ細{str(e)}")

    def binding_retained(self, mutated_sites: Iterable[int]) -> float:
        """璁＄畻鍏嶇柅閫冮€歌瘎鍒嗭紙鍊艰秺浣庯紝閫冮€歌兘鍔涜秺寮猴級"""
        mutated_sites = set(mutated_sites)
        invalid = mutated_sites - self.sites
        if invalid:
            raise ValueError(f"鏃犳晥浣嶇偣{invalid}锛屼粎鏀寔RBD浣嶇偣{self.rbd_start}-{self.rbd_end}")

        retained = (
            self.data
            .assign(
                mutated=lambda x: x["site"].isin(mutated_sites).astype(int),
                site_bind_retain=lambda x: 1 - x["escape"] * x["mutated"]
            )
            .groupby(["antibody", "neg_log_ic50", "reweight"])
            .agg(antibody_bind_retain=("site_bind_retain", "prod"))
            .assign(
                antibody_bind_retain=lambda x: x["antibody_bind_retain"].pow(self.mut_escape_strength),
                weight=lambda x: (x["neg_log_ic50"] if self.weight_by_neg_log_ic50 else 1) * 
                                (x["reweight"] if self.reweight else 1),
                weighted_retain=lambda x: x["antibody_bind_retain"] * x["weight"]
            )
            [["weight", "weighted_retain"]]
            .sum()
        )
        return round(float(retained["weighted_retain"] / retained["weight"]), 4)


def extract_rbd_mutations(
    aligned_fasta_path: str,
    rbd_start_col: int = 330,
    rbd_end_col: int = 530,
    ref_seq_id: str = "Wuhan-Hu-1"
) -> pd.DataFrame:
    """浠庢瘮瀵瑰悗鐨凷pike搴忓垪涓彁鍙朢BD鍖哄煙鐨勭獊鍙樹綅鐐?""
    try:
        records = list(SeqIO.parse(aligned_fasta_path, "fasta"))
        print(f"鉁?宸茶鍙栧簭鍒楁枃浠讹細{aligned_fasta_path}锛堝叡{len(records)}鏉″簭鍒楋級")
    except FileNotFoundError:
        raise FileNotFoundError(f"搴忓垪鏂囦欢涓嶅瓨鍦細{aligned_fasta_path}")

    # 鎵惧埌鍙傝€冨簭鍒?
    ref_record = next((r for r in records if ref_seq_id in r.id), None)
    if not ref_record:
        raise ValueError(f"鏈壘鍒板弬鑰冨簭鍒楋紙ID鍚珄ref_seq_id}锛夛紝璇蜂慨鏀箁ef_seq_id鍙傛暟")
    ref_seq = str(ref_record.seq)

    # 鎻愬彇绐佸彉浣嶇偣
    result = []
    for record in records:
        seq_id = record.id
        query_seq = str(record.seq)
        mutations = []
        
        for col in range(rbd_start_col, rbd_end_col + 1):
            if col >= len(ref_seq) or col >= len(query_seq):
                continue
            ref_aa = ref_seq[col]
            query_aa = query_seq[col]
            if ref_aa != '-' and query_aa != '-' and ref_aa != query_aa:
                spike_pos = col + 1  # 杞崲涓?-based浣嶇偣
                mutations.append(spike_pos)
        
        result.append({
            "sequence_id": seq_id,
            "rbd_mutations": sorted(list(set(mutations))),
            "mutation_count": len(mutations)
        })
    
    return pd.DataFrame(result)


def main():
    # 閰嶇疆鏂囦欢璺緞
    ALIGNED_FASTA_PATH = r"D:\鏁版嵁鍒嗘瀽浠ｇ爜-ncov-19\SARS2-RBD-escape-calc-main\2022-2025-escape\23-25-spike-RBD.fas"
    DATA_PATH = r"D:\鏁版嵁鍒嗘瀽浠ｇ爜-ncov-19\SARS2-RBD-escape-calc-main\2022-2025-escape\23-25-spike-RBD.fas"  # 渚嬪 r"D:\data\escape_data"
    
    # 鍒濆鍖栨枃浠惰矾寰?
    ESCAPE_FILE = f"{DATA_PATH}/escape.csv"
    IC50_FILE = f"{DATA_PATH}/antibody_IC50s.csv"
    SOURCES_FILE = f"{DATA_PATH}/antibody_sources.csv"
    REWEIGHT_FILE = f"{DATA_PATH}/antibody_reweighting.csv"
    CONFIG_FILE = f"{DATA_PATH}/config.yaml"
    OUTPUT_PATH = r"D:\鍏嶇柅閫冮€歌瘎鍒嗙粨鏋?csv"

    # 鎻愬彇绐佸彉浣嶇偣
    try:
        mutation_df = extract_rbd_mutations(
            aligned_fasta_path=ALIGNED_FASTA_PATH,
            rbd_start_col=330,
            rbd_end_col=530,
            ref_seq_id="Wuhan-Hu-1"
        )
        print("\nRBD绐佸彉浣嶇偣鎻愬彇缁撴灉锛堝墠5鏉★級锛?)
        print(mutation_df.head())
    except Exception as e:
        print(f"鉂?鎻愬彇绐佸彉浣嶇偣澶辫触锛歿str(e)}")
        return

    # 璁＄畻閫冮€歌瘎鍒?
    try:
        calc = EscapeCalculator(
            escape=ESCAPE_FILE,
            antibody_ic50s=IC50_FILE,
            antibody_sources=SOURCES_FILE,
            antibody_reweighting=REWEIGHT_FILE,
            config=CONFIG_FILE,
            virus="WT"
        )
        
        mutation_df["escape_score"] = mutation_df["rbd_mutations"].apply(
            lambda muts: calc.binding_retained(muts)
        )

        # 淇濆瓨缁撴灉
        mutation_df.to_csv(OUTPUT_PATH, index=False, encoding="utf-8-sig")
        print(f"\n鉁?鍒嗘瀽瀹屾垚锛岀粨鏋滃凡淇濆瓨鑷筹細{OUTPUT_PATH}")
        print("\n璇勫垎缁撴灉绀轰緥锛?)
        print(mutation_df[["sequence_id", "mutation_count", "escape_score"]].head())

    except Exception as e:
        print(f"鉂?璁＄畻澶辫触锛歿str(e)}")
        return


if __name__ == "__main__":
    main()
    
