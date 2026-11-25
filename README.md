# Phage Therapy Prediction Platform

**V0.1.0 · research prototype · not for clinical use**

噬菌体—宿主范围预测与治疗可行性评估的研究原型。给定一株宿主与候选噬菌体，输出五项结果：能否感染、感染效率、逃逸风险、杀菌量级、治疗可行性；并支持数据库快速匹配与主动学习闭环。

---

## Status

V0.1.0 是**可运行的研究原型**，不是临床决策工具。

| 能力 | 状态 |
|---|---|
| 宿主范围预测 / top-k 匹配 | ✅ 有真实标签与可复验结果 |
| EOP 估计 | ⚠️ 先验（Arthrobacter 实测中位数 0.08），非通用模型 |
| 逃逸风险 | ⚠️ 先验评分 + 数据合同，无公开时序标签 |
| 杀菌量级 | ⚠️ PD 模拟，未用 time-kill 标定 |
| 治疗可行性 | ⚠️ 加权评分 + 证据等级，输出 `provisional` 标记 |
| 主动学习 | ✅ 不确定性采样 + SQLite 反馈表 |
| 面板校准 | ✅ 等渗校准，ECE 0.24 → 0.02 |
| 跨面板零样本 | ❌ 三种策略均失败（见 docs/gap-closing.docx） |

---

## Quickstart

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# Linux / macOS
source .venv/bin/activate

pip install -r requirements.txt

# end-to-end demo
python scripts/demo.py

# rank phages for a host
python -m phageai.cli match --host 16 --top 5

# predict one pair
python -m phageai.cli predict --phage Roth27 --host 16 --moi 1.0
```

示例输出：

```json
[
  {"phage": "Roth27", "p_infect": 0.7067},
  {"phage": "Roth23", "p_infect": 0.7045}
]
```

`p_infect` 只表示“值得做 spot test”，不表示临床有效。EOP、逃逸、杀菌与可行性在 V0.1.0 中均为先验或模拟，输出会带 `provisional: true`。

---

## What is included

- `phageai/`：核心包
  - `core.py`：数据加载、配对特征、宿主范围模型、EOP/逃逸/杀菌先验、可行性评分、主动学习、SQLite
  - `cli.py`：`match` / `predict` / `active` / `seed`
- `scripts/demo.py`：端到端演示
- `data/kleb/features.npz`：KlebPhaCol 面板的缓存特征（63 宿主 × 52 噬菌体，3,276 配对）
- `results/`：关键实验的指标摘要
- `docs/`：三份方法报告（架构、SRA 审计、缺口补齐）
- `tests/`：最小冒烟测试

原始基因组与完整实验脚本不随仓库分发，见 `data/README.md`。

---

## Data

主面板来自公开的 Klebsiella 噬菌体—宿主交互数据集：

- `fultonbio/Catalysis-Dataset` → `KlebPhaCol`（63 × 52）
- 另有 `HostBuster`（121 × 74）与 `Rotman`（20 × 45）用于跨面板实验

仓库只包含**派生特征**，不包含原始 FASTA。数据来源与许可注意事项见 `data/README.md`。

---

## Key results

单面板（KlebPhaCol，ESM-2 8M + 6-mer）：

| 划分 | AUROC | AUPRC | top-3 |
|---|---|---|---|
| 随机 5 折 | 0.817 | 0.522 | 0.544 |
| 留一噬菌体 | 0.828 | 0.477 | 0.421 |
| 留一宿主 | 0.551 | 0.202 | 0.465 |

其他结论：

- **ESM-2 650M 没有提升**：AUROC 差 < 0.002（`results/host_range_8m.json`）。
- **三面板合并没有自动变强**：13,130 配对，随机 0.727，留一面板 0.55–0.62。
- **零样本跨面板失败**：CORAL、标准化、路由均不如全局模型。
- **few-shot 需要约 250 条目标标签**：Rotman 从 0.580 升到 0.738。
- **前瞻选样按概率而非不确定性**：top-50 命中率 0.64/0.66/0.77，是随机的 1.8–3.5 倍。
- **校准有效**：ECE 从 0.24 降到 0.02。

详见 `results/` 与 `docs/`。

---

## Repository layout

```text
phage-therapy-platform/
├── phageai/            # core package
├── scripts/demo.py     # end-to-end demo
├── data/kleb/          # cached features (no raw genomes)
├── results/            # metric summaries
├── docs/               # architecture, SRA audit, gap closing
├── tests/              # smoke tests
├── requirements.txt
├── CITATION.cff
└── LICENSE
```

---

## Limitations

1. **标签缺口**：EOP 只有少量实测；逃逸与 time-kill 没有公开数据。
2. **跨面板**：零样本不可用，新面板需要约 250 对标注做预实验。
3. **模型规模**：650M 没有带来提升，瓶颈在数据而非编码器。
4. **安全模块**：未接入 temperate / AMR / 毒力基因筛查。
5. **临床验证**：没有前瞻性队列，`provisional` 结果不得写成治疗推荐。
6. **生物安全**：本仓库不提供宿主范围扩展、裂解谱增强或毒力改造建议。

---

## Citation

```bibtex
@software{phage_therapy_platform_2026,
  author  = {Xbotsd},
  title   = {Phage Therapy Prediction Platform},
  version = {0.1.0},
  year    = {2026},
  url     = {https://github.com/Xbotsd/phage-therapy-platform}
}
```

## License

MIT. See `LICENSE`.

---

*Research prototype. Not a medical device. Do not use for clinical decisions.*
