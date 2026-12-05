# S_MS sizing for β̂ on acceptance units, with session B (M12c B, step 4)

`pvc` native (Dep10 as coded) / `mc` − 1 in %, mean (s.d.) over converged units; u = units (60 m ice blocks, 15 m liquid bins), c = cases, b = 15 m bins. Per-class `mc` on the backscatter-class split except the synthetic single-layer ice and single-layer liquid rows (last-collision, M12a runs). Test values [D32]. Script `scripts/lidar_ms_m12c_sms.py --session-b`.

## Pooled rows (candidates for M; pooling across cases, so the s.d. includes case-to-case spread)

| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 | converged units |
|---|---|---|---|---|---|
| Ice, TAMU, 3 habits x 2 sizes x 3 alpha (backscatter split) | -1.8 (2.3); 228 u / 18 c / 912 b | -7.3 (4.9); 203 u / 18 c / 812 b | -11.0 (9.6); 129 u / 12 c / 516 b | -21.8 (14.7); 71 u / 11 c / 296 b | 631/690 |
| Liquid over ice, tau_liq 0.30-1.95 (T6) | -1.2 (0.3); 16 u / 6 c / 16 b | +0.1 (0.6); 16 u / 4 c / 16 b | -0.3 (1.7); 12 u / 2 c / 12 b | — | 44/44 |
| Ice under liquid, tau_liq 0.30-1.95, synthetic and 8_columns ice (T6) | -0.7 (1.5); 6 u / 2 c / 24 b | -14.3 (6.0); 18 u / 2 c / 72 b | -25.4 (12.9); 66 u / 6 c / 264 b | -33.7 (13.4); 79 u / 6 c / 321 b | 169/186 |
| Liquid in mixed bins, 8_columns, 3 ratios (T6) | -3.4 (2.0); 9 u / 3 c / 9 b | -6.2 (3.9); 12 u / 3 c / 12 b | -8.0 (5.2); 18 u / 3 c / 18 b | -14.5 (4.1); 18 u / 3 c / 18 b | 57/60 |
| Ice in mixed bins, 8_columns, 3 ratios (T6) | -7.3 (0.6); 3 u / 3 c / 12 b | -9.9 (1.8); 3 u / 3 c / 12 b | -9.9 (2.2); 3 u / 3 c / 12 b | -15.3 (4.3); 6 u / 3 c / 24 b | 15/15 |

## All rows

| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 | converged units |
|---|---|---|---|---|---|
| Liquid, single layer | -1.1 (1.5); 144 u / 48 c / 144 b | -2.3 (3.2); 132 u / 36 c / 132 b | -7.5 (5.2); 276 u / 48 c / 276 b | -13.5 (6.2); 288 u / 48 c / 288 b | 840/840 |
| Ice, synthetic (Asm4-conforming) | -1.3 (0.9); 114 u / 9 c / 456 b | -3.5 (1.7); 102 u / 9 c / 408 b | -4.5 (2.8); 65 u / 6 c / 260 b | -8.5 (4.5); 43 u / 6 c / 178 b | 324/345 |
| Liquid under ice (layered) | — | — | — | -20.1 (6.2); 2 u / 1 c / 2 b | 2/2 |
| Ice over liquid (layered) | -0.3 (0.0); 8 u / 1 c / 32 b | -0.3 (0.1); 8 u / 1 c / 32 b | -3.9 (2.1); 17 u / 1 c / 69 b | — | 33/33 |
| Two liquid layers (layered) | -2.7; 1 u / 1 c / 1 b | -5.9; 1 u / 1 c / 1 b | -6.2 (0.4); 2 u / 1 c / 2 b | -13.9 (2.5); 3 u / 1 c / 3 b | 7/7 |
| Liquid in mixed bins | -4.2 (2.5); 9 u / 3 c / 9 b | -7.3 (4.6); 12 u / 3 c / 12 b | -9.7 (6.2); 18 u / 3 c / 18 b | -17.3 (5.0); 19 u / 3 c / 19 b | 58/60 |
| Ice in mixed bins | -3.6 (0.6); 3 u / 3 c / 12 b | -3.2 (0.2); 3 u / 3 c / 12 b | -2.3 (0.8); 3 u / 3 c / 12 b | -7.8 (4.6); 6 u / 3 c / 24 b | 15/15 |
| Ice, TAMU 8_columns (backscatter split) | -1.8 (2.4); 76 u / 6 c / 304 b | -7.9 (5.2); 68 u / 6 c / 272 b | -11.7 (9.9); 43 u / 4 c / 172 b | -23.1 (15.3); 30 u / 4 c / 126 b | 217/230 |
| Ice, TAMU plate (backscatter split) | -2.1 (2.3); 76 u / 6 c / 304 b | -7.8 (4.5); 67 u / 6 c / 268 b | -11.9 (8.9); 42 u / 4 c / 168 b | -24.3 (11.6); 15 u / 3 c / 62 b | 200/230 |
| Ice, TAMU single_column (backscatter split) | -1.5 (2.3); 76 u / 6 c / 304 b | -6.3 (5.0); 68 u / 6 c / 272 b | -9.3 (9.9); 44 u / 4 c / 176 b | -18.9 (15.5); 26 u / 4 c / 108 b | 214/230 |
| T6: liquid under ice, 8_columns | — | — | — | -24.8 (5.4); 2 u / 1 c / 2 b | 2/2 |
| T6: ice over liquid, 8_columns | -0.6 (0.4); 8 u / 1 c / 32 b | +0.8 (0.3); 8 u / 1 c / 32 b | -6.0 (4.4); 17 u / 1 c / 69 b | — | 33/33 |
| T6: liquid (tau 1.05) over ice, 8_columns | -1.2 (0.3); 3 u / 1 c / 3 b | +0.1 (0.7); 4 u / 1 c / 4 b | — | — | 7/7 |
| T6: ice under liquid tau 1.05, 8_columns | — | — | -17.1 (9.9); 16 u / 1 c / 64 b | -39.5 (4.2); 11 u / 1 c / 44 b | 27/32 |
| T6: liquid in mixed bins 10:1, 8_columns | -1.7 (0.5); 3 u / 1 c / 3 b | -1.2 (0.5); 4 u / 1 c / 4 b | -1.6 (1.5); 6 u / 1 c / 6 b | -11.9 (2.8); 7 u / 1 c / 7 b | 20/20 |
| T6: ice in mixed bins 10:1, 8_columns | -6.6; 1 u / 1 c / 4 b | -7.9; 1 u / 1 c / 4 b | -7.5; 1 u / 1 c / 4 b | -16.3 (4.7); 2 u / 1 c / 8 b | 5/5 |
| T6: liquid in mixed bins 1:1, 8_columns | -4.1 (1.9); 3 u / 1 c / 3 b | -7.5 (0.5); 4 u / 1 c / 4 b | -8.6 (0.7); 6 u / 1 c / 6 b | -16.5 (5.1); 7 u / 1 c / 7 b | 20/20 |
| T6: ice in mixed bins 1:1, 8_columns | -7.6; 1 u / 1 c / 4 b | -10.6; 1 u / 1 c / 4 b | -10.8; 1 u / 1 c / 4 b | -17.6 (5.9); 2 u / 1 c / 8 b | 5/5 |
| T6: liquid in mixed bins 1:10, 8_columns | -4.5 (2.3); 3 u / 1 c / 3 b | -9.9 (1.4); 4 u / 1 c / 4 b | -13.7 (0.9); 6 u / 1 c / 6 b | -15.6 (0.6); 4 u / 1 c / 4 b | 17/20 |
| T6: ice in mixed bins 1:10, 8_columns | -7.7; 1 u / 1 c / 4 b | -11.3; 1 u / 1 c / 4 b | -11.6; 1 u / 1 c / 4 b | -12.0 (0.6); 2 u / 1 c / 8 b | 5/5 |
| T6: liquid (tau 0.30) over ice, synthetic | -1.2 (0.4); 2 u / 1 c / 2 b | — | — | — | 2/2 |
| T6: ice under liquid tau 0.30, synthetic | +0.3 (1.0); 3 u / 1 c / 12 b | -13.9 (6.5); 9 u / 1 c / 36 b | -35.5 (5.4); 16 u / 1 c / 64 b | -46.2 (1.9); 15 u / 1 c / 62 b | 43/44 |
| T6: liquid (tau 1.05) over ice, synthetic | -1.2 (0.3); 3 u / 1 c / 3 b | +0.1 (0.7); 4 u / 1 c / 4 b | — | — | 7/7 |
| T6: ice under liquid tau 1.05, synthetic | — | — | -16.2 (11.4); 16 u / 1 c / 64 b | -41.3 (3.9); 16 u / 1 c / 65 b | 32/32 |
| T6: liquid (tau 1.95) over ice, synthetic | -1.2 (0.3); 3 u / 1 c / 3 b | +0.1 (0.7); 4 u / 1 c / 4 b | -0.3 (1.8); 6 u / 1 c / 6 b | — | 13/13 |
| T6: ice under liquid tau 1.95, synthetic | — | — | -4.6; 1 u / 1 c / 4 b | -19.4 (10.6); 16 u / 1 c / 65 b | 17/17 |
| T6: liquid (tau 0.30) over ice, 8_columns | -1.2 (0.4); 2 u / 1 c / 2 b | — | — | — | 2/2 |
| T6: ice under liquid tau 0.30, 8_columns | -1.7 (1.1); 3 u / 1 c / 12 b | -14.8 (5.7); 9 u / 1 c / 36 b | -35.3 (6.0); 16 u / 1 c / 64 b | -47.4 (2.0); 5 u / 1 c / 20 b | 33/44 |
| T6: liquid (tau 1.95) over ice, 8_columns | -1.2 (0.3); 3 u / 1 c / 3 b | +0.1 (0.7); 4 u / 1 c / 4 b | -0.2 (1.7); 6 u / 1 c / 6 b | — | 13/13 |
| T6: ice under liquid tau 1.95, 8_columns | — | — | -7.2; 1 u / 1 c / 4 b | -20.6 (9.2); 16 u / 1 c / 65 b | 17/17 |
| Ice, polydisperse Asm4 fixture (T10b; not an M row) | -2.3 (2.9); 70 u / 4 c / 280 b | -10.9 (5.1); 62 u / 4 c / 248 b | -19.3 (9.2); 34 u / 2 c / 136 b | -36.0 (9.7); 25 u / 2 c / 102 b | 191/198 |
