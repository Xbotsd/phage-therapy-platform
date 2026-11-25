# Data

V0.1.0 只随仓库分发**派生特征**，不分发原始基因组。

## Included

`kleb/features.npz` — KlebPhaCol 面板缓存特征：

| key | shape | meaning |
|---|---|---|
| `hosts` | 63 | host IDs |
| `phages` | 52 | phage IDs |
| `host_svd` | 63 × 32 | host 6-mer SVD |
| `phage_svd` | 52 × 32 | phage 6-mer SVD |
| `phage_esm` | 52 × 320 | ESM-2 8M mean embedding |
| `Y` | 63 × 52 | 0/1 host-range matrix |

## Sources

- **KlebPhaCol**：`fultonbio/Catalysis-Dataset` 的 `KlebPhaCol` 目录（host-major 矩阵 + 基因组面板）。
- **HostBuster**：同一仓库的 `HostBuster` 目录（121 × 74），用于跨面板实验，未随仓库分发。
- **Rotman**：同一仓库的 `Rotman` 目录（20 × 45），同上。
- **Arthrobacter**：`veganm/ArthrobacterPhageHostRange`（MIT），用于 EOP 分布与早期示范。

## License caveat

`Catalysis-Dataset` 仓库本身**没有附许可证**。原始数据来自已发表研究；在再分发或商用前，请逐项确认原始论文与仓库条款。本仓库只包含派生数值特征，不包含原始序列。

## Regenerating features

完整流程需要原始 FASTA，见主仓库实验脚本（未随 V0.1.0 分发）：

1. 下载面板 FASTA；
2. 六框 ORF 扫描，取最长 40 个 ORF；
3. ESM-2 8M 编码并均值池化；
4. 基因组 6-mer 频率 + 联合 SVD 32 维；
5. 按 `features.npz` 的 key 保存。
