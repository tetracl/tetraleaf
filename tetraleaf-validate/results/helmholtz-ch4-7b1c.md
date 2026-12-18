# Helmholtz CH4.7b1c: the time rule's choices scored per level

Record `docs/helmholtz/tasks/CH4.7b1c.md`. Branch `tbetcke/h-ch4-7b1c`, 2026-12-17. Machines:
- Kathleen (Xeon Gold 6248, one rank × 40 threads, `--bind-to core`): job 693513 on node-c11a-130 (AVX-512), job 693514 on
  node-c11a-076 (AVX2, `--p2p avx2`);
- locust (Neoverse-V2, one rank × 72): 17:17–17:40 GMT under the busy-cores gate (0.0 busy cores at every launch's start),
  the other sessions holding off by message.

## Summary

- **Which options.** The time rule (`HelmholtzDiagonal::Auto`) weighs, per level in its range (k a ≥ 2.8), the waves (where
  Auto puts them), the diagonal form and RCR. Each was run forced, three launches per setting, one setting per launch, on 13
  cases outside the rule's fit: W2 at kD = 100, 250, 500 (ε 10⁻³, 10⁻⁶, 10⁻⁸) and CH4.6a2's four cases.
- **How scored.** A hit is the rule's option within 1.05× of the fastest option's median M2L time on that level (the
  plan's reading, stated before the runs).

  | class | levels scored | hits | misses | with a choice (hits / levels) | seconds lost | seconds at the best |
  | --- | ---: | ---: | ---: | --- | ---: | ---: |
  | AVX-512 | 53 | 52 | 1 | 47 / 48 | 0.334 | 10.53 |
  | AVX2 | 54 | 53 | 1 | 48 / 49 | 0.748 | 10.00 |
  | NEON | 51 | 46 | 5 | 38 / 43 | 0.108 | 4.72 |

  "With a choice" leaves out the levels with one option: where no class passes, `form` and `rcr` keep the waves, so the
  level is a hit by itself (5 on AVX-512 and AVX2, 8 on NEON).

- **Every miss has the same shape:** the rule keeps the waves on a level at ε ≤ 10⁻⁷, k a 10.8–27.1, where the diagonal
  form runs faster. Five misses cost more than 5 % of their case's M2L:
  - x86's W3 at kD = 500, 10⁻⁸, level 4 (AVX-512 1.16×, 9.6 %; AVX2 1.45×, 21.8 %);
  - NEON's W1 at kD = 200, 10⁻⁷, level 4 (1.54×, 12.1 %);
  - NEON's W3 at kD = 200, 10⁻⁸, level 3 (1.64×, 11.1 %);
  - NEON's W2 at kD = 250, 10⁻⁸, level 4 (1.38×, 6.9 %).

  They go to CH4.7b2 (an Also on its line).
- **CH4.6a2's four levels**, now on three launches per setting each:
  - **x86's** (W3 at kD = 500, level 4) misses on both x86 classes and hits on NEON.
  - **locust's three** miss on NEON (1.54, 1.10, 1.64) and hit on x86: there the rule already takes the form.
- **The forced settings' accuracy.** Every forced setting's φ and ∇φ errors (samples) are at most 1.1× the rule-off
  run's on every case and class. The check bounds them from above only: on NEON's W1 at kD = 200, 10⁻⁷ the forced form's
  ∇φ is 0.62× (φ 0.90×) the waves', so there the form is both faster and more accurate. No default changes.

## 1. Method

- **The runs.** `tools/helmholtz/tasks/ch4-7b1c-runs.sh cases`: `helmholtz_accuracy --settings defaults --levels --evaluations 2`,
  release, BLAS threads at 1, one rank with every core. Rounds A B C D, D C B A, A B C D over the four settings:
  - `off` (`--diagonal off`: the waves where Auto puts them, RCR elsewhere);
  - `machine` (the library's defaults);
  - `form` (`--diagonal-costs form`);
  - `rcr` (`--diagonal-costs rcr`).

  Every level ran at its resolving degree in every setting.
- **The measure:** a level's M2L seconds ("M2L per level", the second evaluation), the median of three launches.
- **The scoring:** `tools/helmholtz/tasks/ch4-7b1c-tables.py`, CH4.3b2a's choice logic by import.
  - The options: the waves or RCR from `off`, the form from `form` where it ran the form, RCR from `rcr`.
  - The rule's choice is `machine`'s, scored by that option's median over the fastest's.
  - Levels whose fastest option is below 5 ms are listed, not scored: none on AVX-512, 1 on AVX2, 7 on NEON.
- **What the rule took on the scored and listed levels:** the form on 45 (AVX-512), 47 (AVX2) and 42 (NEON); the waves on
  8, 8 and 16.

## 2. The misses

| class | case | level | p | k a | waves s | form s | RCR s | took | ÷ best | lost s | of the case's M2L (`misses`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| AVX-512 | W3 (N = 10⁶), kD = 500, 10⁻⁸ | 4 | 45 | 27.06 | 2.4426 | 2.1088 | 9.3316 | waves | 1.16 | 0.334 | 9.6 % |
| AVX2 | W3 (N = 10⁶), kD = 500, 10⁻⁸ | 4 | 45 | 27.06 | 2.4129 | 1.6647 | 9.1021 | waves | 1.45 | 0.748 | 21.8 % |
| NEON | W1, kD = 200, 10⁻⁷ | 4 | 28 | 10.83 | 0.0513 | 0.0334 | 0.0527 | waves | 1.54 | 0.018 | 12.1 % |
| NEON | W1, kD = 500, 10⁻⁸ | 5 | 32 | 13.53 | 0.1906 | 0.1726 | 0.3070 | waves | 1.10 | 0.018 | 2.6 % |
| NEON | W2, kD = 250, 10⁻⁸ | 4 | 32 | 13.53 | 0.0623 | 0.0452 | 0.0736 | waves | 1.38 | 0.017 | 6.9 % |
| NEON | W2, kD = 500, 10⁻⁸ | 5 | 32 | 13.53 | 0.2060 | 0.1729 | 0.3071 | waves | 1.19 | 0.033 | 3.5 % |
| NEON | W3 (N = 10⁶), kD = 200, 10⁻⁸ | 3 | 39 | 21.65 | 0.0565 | 0.0345 | 0.1474 | waves | 1.64 | 0.022 | 11.1 % |

**What they share:** waves at the resolving degree p_w (28–45) on a level of k a 10.8–27.1, at ε = 10⁻⁷ or 10⁻⁸, where the
rule's model (`diagonal_beats_plane_waves`: the waves per box against the form per pair at p_w) puts the waves first.

- **On NEON** the rule takes the waves on 16 levels and loses on 5 of them, all at 10⁻⁷–10⁻⁸.
- **On x86** it takes the waves on 8 and loses on 1. AVX2's form at that level is faster than AVX-512's (1.66 s against
  2.11 s) while their waves are equal. AVX2 shares x86's time-rule costs.
- **W2 itself** (outside the fit) misses only at 10⁻⁸ on NEON (two levels), and at 10⁻³ and 10⁻⁶ the rule took the
  fastest option on every scored level of every class. Its dense cap does not move the rule off.

## 3. The levels of CH4.6a2 §5–§6

| class | case | level | waves s | form s | RCR s | took | ÷ best | CH4.6a2 (one launch, product) |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | --- |
| AVX-512 | W3, kD = 500, 10⁻⁸ | 4 | 2.4426 | 2.1088 | 9.3316 | waves | 1.16 | 0.87× with the form |
| AVX2 | W3, kD = 500, 10⁻⁸ | 4 | 2.4129 | 1.6647 | 9.1021 | waves | 1.45 | (not run) |
| NEON | W3, kD = 500, 10⁻⁸ | 4 | 0.4851 | 0.5444 | 2.2135 | waves | 1.00 | (named on x86) |
| NEON | W1, kD = 200, 10⁻⁷ | 4 | 0.0513 | 0.0334 | 0.0527 | waves | 1.54 | 0.61× |
| NEON | W1, kD = 500, 10⁻⁸ | 5 | 0.1906 | 0.1726 | 0.3070 | waves | 1.10 | 0.91× |
| NEON | W3, kD = 200, 10⁻⁸ | 3 | 0.0565 | 0.0345 | 0.1474 | waves | 1.64 | 0.88× (now 0.61×) |
| x86 | the three locust levels | | | | | form | 1.00 | (the rule takes the form on x86) |

CH4.6a2's direction stands on three launches per setting (the form faster than the waves the rule keeps, on the class
that named each level); the ratios move (NEON's W3 at kD = 200, level 3: 0.61× now, 0.88× then).

## 4. Accuracy

`ch4-7b1c-tables.py errors` gives every forced setting's φ and ∇φ errors over the `off` run's (samples, the medians of three
launches): at most 1.1× on all 13 cases on every class, as at CH4.3b2a. The check is one-sided: a forced option may be more
accurate than the waves (NEON's W1 at kD = 200, 10⁻⁷: the form's ∇φ 0.62× the waves').

## 5. For CH4.7b2

- **Keep the evaluation side of the time rule as it is.** It picks the fastest of the three options on 151 of 158 scored
  levels over the classes (133 of 140 where a level has more than one option). Its losses are 0.33 s of 10.5 s (AVX-512), 0.75 s of 10.0 s (AVX2) and 0.11 s of 4.7 s (NEON)
  at the best options.
- **Revisit one comparison:** the waves against the form at ε ≤ 10⁻⁷ and k a ≥ 10. The rule's waves cost per box
  (`DiagonalCosts::plane_wave`) against the form's per pair, at p_w ≥ 28, keeps the waves where the form wins by 1.10–1.64×.
  It sits on CH4.7b2's line as an Also, where the build is added to the same comparison (the form's tables cost more to
  build than the waves', CH4.7b1b). Whether the form still wins at n = 1 evaluation is CH4.7b2's question.

## 6. Deviations

- Locust's gate read the busy cores over 2 s (`/proc/stat`), not the load average, which lags this script's own 72-thread
  launches by minutes (the script's header).
- Each class took 23–33 min (the messages to the other sessions had estimated 2–3 h for locust's window).

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
tools/helmholtz/tasks/ch4-7b1c-runs.sh <out>/avx512 cases target/release/examples/helmholtz_accuracy        # Kathleen
P2P=avx2 tools/helmholtz/tasks/ch4-7b1c-runs.sh <out>/avx2 cases target/release/examples/helmholtz_accuracy  # Kathleen
GATE=1 tools/helmholtz/tasks/ch4-7b1c-runs.sh <out>/neon cases target/release/examples/helmholtz_accuracy    # locust
python3 tools/helmholtz/tasks/ch4-7b1c-tables.py summary|choices|named|errors|misses avx512=<out>/avx512/cases avx2=… neon=…
```

Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-7b1c/`.
