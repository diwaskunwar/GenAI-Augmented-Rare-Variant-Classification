# ESM2-150M baseline — provenance

**Superseded by `metrics_esm150m_baseline_full.csv`**, which was computed from the
recovered feature files and carries every tier and method. This file is the partial table
transcribed from a Colab log before those features were retrieved; it is kept because the
manuscript's correction log refers to it.

Source: Colab T4 run, session `grid`, 2026-09-26.
Config: `ESM_MODEL=esm2_t30_150M_UR50D`, `TIERS="ultra_sparse sparse"`, 1,512 proteins,
11,015 train / 3,842 test variants, seed 0.

At the time of writing, five Colab sessions had been reclaimed mid-run and no augmented
arm existed at this scale. That is no longer true: the train and test feature files were
recovered from the interrupted runs, the baseline was recomputed in full on the laptop,
and the neighbour arms were completed at this scale. See `significance_150m.csv`.
