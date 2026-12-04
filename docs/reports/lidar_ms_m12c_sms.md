# S_MS sizing for β̂ on acceptance units (M12c A, step 6)

`pvc` native (Dep10 as coded) / `mc` − 1 in %, mean (s.d.) over converged units; u = units (60 m ice blocks, 15 m liquid bins), c = cases, b = 15 m bins. Script `scripts/lidar_ms_m12c_sms.py`.

| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 | converged units |
|---|---|---|---|---|---|
| Liquid, single layer | -1.1 (1.5); 144 u / 48 c / 144 b | -2.3 (3.2); 132 u / 36 c / 132 b | -7.5 (5.2); 276 u / 48 c / 276 b | -13.5 (6.2); 288 u / 48 c / 288 b | 840/840 |
| Ice, synthetic (Asm4-conforming) | -1.3 (0.9); 114 u / 9 c / 456 b | -3.5 (1.7); 102 u / 9 c / 408 b | -4.5 (2.8); 65 u / 6 c / 260 b | -8.5 (4.5); 43 u / 6 c / 178 b | 324/345 |
| Ice, TAMU 8_columns | -3.5 (3.0); 76 u / 6 c / 304 b | -11.3 (6.0); 68 u / 6 c / 272 b | -14.0 (10.0); 43 u / 4 c / 172 b | -25.6 (15.6); 29 u / 4 c / 122 b | 216/230 |
| Ice, TAMU single_column | -3.7 (2.9); 76 u / 6 c / 304 b | -10.8 (5.6); 68 u / 6 c / 272 b | -12.4 (9.6); 44 u / 4 c / 176 b | -21.8 (15.5); 26 u / 4 c / 108 b | 214/230 |
| Ice, TAMU plate | -7.7 (4.6); 76 u / 6 c / 304 b | -18.4 (7.3); 67 u / 6 c / 268 b | -19.0 (8.6); 40 u / 4 c / 160 b | -29.5 (12.1); 15 u / 3 c / 62 b | 198/230 |
| Liquid under ice (layered) | — | — | — | -20.1 (6.2); 2 u / 1 c / 2 b | 2/2 |
| Ice over liquid (layered) | -0.3 (0.0); 8 u / 1 c / 32 b | -0.3 (0.1); 8 u / 1 c / 32 b | -3.9 (2.1); 17 u / 1 c / 69 b | — | 33/33 |
| Liquid over ice (layered) | -1.2 (0.3); 3 u / 1 c / 3 b | +0.1 (0.7); 4 u / 1 c / 4 b | — | — | 7/7 |
| Ice under thin liquid (layered) | — | — | -16.2 (11.4); 16 u / 1 c / 64 b | -41.3 (3.9); 16 u / 1 c / 65 b | 32/32 |
| Two liquid layers (layered) | -2.7; 1 u / 1 c / 1 b | -5.9; 1 u / 1 c / 1 b | -6.2 (0.4); 2 u / 1 c / 2 b | -13.9 (2.5); 3 u / 1 c / 3 b | 7/7 |
| Liquid in mixed bins | -4.2 (2.5); 9 u / 3 c / 9 b | -7.3 (4.6); 12 u / 3 c / 12 b | -9.7 (6.2); 18 u / 3 c / 18 b | -17.3 (5.0); 19 u / 3 c / 19 b | 58/60 |
| Ice in mixed bins | -3.6 (0.6); 3 u / 3 c / 12 b | -3.2 (0.2); 3 u / 3 c / 12 b | -2.3 (0.8); 3 u / 3 c / 12 b | -7.8 (4.6); 6 u / 3 c / 24 b | 15/15 |
