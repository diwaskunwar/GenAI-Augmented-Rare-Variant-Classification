# ESM2-150M baseline — provenance

Source: Colab T4 run, session `grid`, 2026-09-26.
Config: `ESM_MODEL=esm2_t30_150M_UR50D`, `TIERS="ultra_sparse sparse"`, 1,512 proteins,
11,015 train / 3,842 test variants, seed 0.

The baseline stage completed and its table is transcribed here. The run was then
reclaimed by free-tier Colab during the generation stage, so **no augmented arms exist
at this model scale**. AUPRC and per-tier `n` were not captured from the log and are
left blank rather than invented.

Five separate Colab sessions were reclaimed mid-run (at 4h, 1h15, and three shorter),
which is why the primary augmentation grid in the paper is the ESM2-8M CPU run, where
all four arms completed.
