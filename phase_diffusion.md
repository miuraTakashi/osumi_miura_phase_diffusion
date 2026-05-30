# 離散位相拡散（phase diffusion）

**型 C（ミニプロジェクト）**: 長文解析は同フォルダのノート、検証スクリプトは `src/`、図は `fig/`。

| ドキュメント | 内容 |
|--------------|------|
| [`phase_diffusion_notes.md`](phase_diffusion_notes.md) | 1D/2D 統合メモ（主文書） |
| [`phase_diffusion_1d_notes.md`](phase_diffusion_1d_notes.md) | 1D 要約 |
| [`phase_diffusion_2d_notes.md`](phase_diffusion_2d_notes.md) | 2D 要約 |

## モデルの導出（現象論）

各格子点の配向角 $\phi_i$ が、近傍との **二倍角差** に比例するトルクで整列する（向きの二重周期性）。詳細な式・波長選択・数値検証は **上記ノート** を参照。

## 実行（例）

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/phase_diffusion
python3 src/phase_diffusion_1d.py
python3 src/export_notes_pdf.py   # PDF 再生成（要 pandoc）
```
