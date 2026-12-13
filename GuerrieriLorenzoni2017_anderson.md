# Guerrieri–Lorenzoni (2017) — checking the flexible-price transition with Anderson acceleration

**The flexible-price transition converged.** The largest absolute bond-market residual was **0.00009786601249**, in quarter 148, with excess demand positive. All 149 market-clearing quarters and both stationary endpoints passed the `0.0001` target. Starting from the published prices, the toolkit’s public transition command accepted them at its first check. This result uses a refined choice grid and an example-side change to the rate update supplied to the toolkit’s Type II Anderson solver.

I tested the 150-quarter transition on the reduced example at `d55b818b`, with VFI Toolkit `52e7f681`, MATLAB R2026a, and an NVIDIA GeForce RTX 5080 Laptop GPU. I used a strict absolute bond-market tolerance of `0.0001` in the model’s original bond units. Quarter 150 supplies the terminal value and rate. Market clearing on the transition uses quarters 1–149.

## What the no-shock tests showed

I held the borrowing limit and rate fixed for 150 quarters, started at the stationary distribution and used that same equilibrium’s terminal household value. On the original grid the transition reproduced the stationary bond choice in quarter 1 in every state with positive mass. Both stationary equilibria already had a market gap, and new bond choices and inherited holdings differed.

| Original endpoint | Current holdings minus supply | Quarter-1 choices minus supply | Most negative choices gap across the replay | Maximum distribution drift¹ |
|---|---:|---:|---:|---:|
| Initial | −0.000156026 | −0.000171048 | −0.000519969 | 0.0000521 |
| Final | −0.000779088 | −0.000875528 | −0.000966781 | 0.0000159 |

¹ Total variation distance from the starting distribution. A signed rate search on the original grid found adjacent initial residuals of −0.000156 and +0.002173 near the crossing, and final residuals of −0.000378 and +0.000472. The discrete policies can jump over the target. A small change in the stationary solver objective is insufficient evidence for market clearing.

I added the seven distinct borrowing limits to the original 101 coarse bond nodes and tightened the distribution tolerance to `1e-12`. With 31 hours choices and 25 interior bond points, the closest gaps found in the aligned-grid searches were still −0.000121 and −0.000117. Increasing just the interior bond points to 101 gave −0.0000493 and +0.000412. Finer grids need a fresh endpoint check each time.

## Household choices and steady states

To refine hours cheaply, I maximized the original period return over the hours grid conditional on each bond choice. Continuation utility depends only on next-period bonds and productivity. Where earnings productivity is positive, the one-period objective is concave in hours. I bracket its first-order condition and compare the two neighboring discrete returns using the example’s own return function. For unemployment, zero hours is optimal whenever the action is feasible. Repeating the aligned-grid 31-hours test with this implementation reproduced both explicit-hours endpoint gaps to the displayed precision.

| Aligned grid with 301 hours choices and 255 interior bond points | Quarterly rate | Signed stationary gap | Stationary rate search | 150-quarter no-shock replay |
|---|---:|---:|---:|---:|
| Initial | 0.007112500000 | −0.00000871524 | 3.59 s | 2.72 s |
| Final | 0.004600004883 | +0.00001465677 | 11.32 s | 2.63 s |

Both endpoints pass. Their largest no-shock distribution drifts were `2.73e-11` and `6.74e-12`. Exhaustive enumeration of all hours and fine bond choices at the first feasible coarse bond node for an unemployed household reproduced the selected action and value at each endpoint. Timings are single wall-clock measurements on this machine.

I kept the example’s tax calibration for the headline experiment. The two household functions use the same budget formula, but the unemployment share used to finance benefits is 0.0607, compared with 0.06100287 implied by the Markov chain. At benefit 0.167, the difference is 0.00005058 per household per quarter. On the aligned 31-hours, 101-interior-point grid, changing only this tax intercept gave stationary gaps of +0.0000492 and −0.00000232 at re-estimated rates. This is a separate calibration sensitivity.

## How Anderson reached tolerance

I used the toolkit’s `AndersonAcceleration` with local search off and the example’s divide-and-conquer setting. Each evaluation solves the household problem backward and propagates the distribution forward. I measured the maximum absolute excess demand across all 149 quarters and saved the best prices. On the refined grid, the original linear rate guess gave a residual of 0.841685. The saved shooting path, with its terminal rate set to the new final rate, gave 0.048339 and supplied the starting point.

| Type II run on the refined grid | Best maximum residual | Wall time | Outcome |
|---|---:|---:|---|
| Original fixed update factor `1e-4`, safeguard on, memory 5 | 0.002168652 | 400.82 s | Stopped after less than 5% improvement in 60 evaluations. Quarter 1 dominated. |
| Fixed update matrix estimated from rate perturbations across dates, memory 5 | 0.000224959 | 71.3 s to best, 168.8 s through last logged evaluation | Only quarters 146–149 missed. Later steps diverged and I stopped the run and recovered its checkpoint. |
| Re-estimated update for six late dates, safeguard on, memory 3 | **0.000097866** | **48.13 s** | Four Anderson iterations, zero rejected steps. |

The three stages used about **10 min 18 s** in total, excluding endpoint work, the separate quarter-1 perturbation test, MATLAB startup and final verification. The middle-stage time is approximate because I interrupted it. The two update-matrix timings include their construction.

The first run used `warmup=2` and relative regularization `1e-10`. At its checkpoint, raising the quarter-1 rate by 0.0001 reduced the signed gap from −0.002169 to −0.002075. The original shooting rule would have changed that rate by only about 0.000000217. Rates also influence demand in other quarters. I measured these responses with a 0.0005 rate perturbation at 20 dates, interpolated the responses by date, and supplied a regularized inverse of this matrix as the fixed rate update for Anderson. This is an example-side preconditioner. The equilibrium equations, residual norm and toolkit source stayed the same.

For the last run, I estimated centered rate responses at quarters 144–149 with perturbations of ±0.0001. The fit used all 149 bond residuals. I damped the rate correction by 0.65 and used relative Anderson regularization `1e-3`. This gave a maximum residual below tolerance before a Type I or local-search trial was needed.

## Independent verification

- I rebuilt both endpoints in a fresh MATLAB process from the portable inputs, read the rates back from CSV, recomputed the household policies, propagated the distribution and decoded bond choices. The maximum signed gap by magnitude was again **+0.00009786601249 in quarter 148**.
- Newly chosen bonds agreed with the next distribution’s holdings to `2.3e-15` across the transition. Direct aggregation agreed with the toolkit’s aggregate evaluator to `1.8e-15`. The largest probability-mass error was `8.9e-16`.
- The public `TransitionPath_InfHorz` command with Anderson enabled returned the same rates, with maximum price change zero. At the most populated household state in quarters 1, 6, 148 and 149, exhaustive enumeration of hours and fine bond choices reproduced the toolkit choice and value. The independent path check, including this enumeration and the public-command check, took **8.17 s** after rebuilding the endpoints.

The tolerance applies to bond-market clearing on this discretization. Rates in quarters 147–150 are 0.004451, 0.004885, 0.004445 and 0.004600. Finer-grid stability of individual quarterly rates is a separate accuracy question. The tests identified a borrowing-boundary approximation and a fiscal calibration discrepancy. They did not establish a defect in the toolkit’s Anderson implementation.

## Reproduction

Use the `gl2017-anderson` examples branch and toolkit revision `52e7f681`. Add the toolkit and the examples’ `HeterogeneousAgentModels` directory to the MATLAB path and work in an empty output directory. The compact MAT input contains the original model grids, parameters, stationary objects and shooting guess as ordinary CPU data. The CSV contains the certified rate path and the two signed residual measures. Its last residual row is empty of economic content (`NaN`) because quarter 150 is the fixed terminal condition.

```matlab
inputs = which('GuerrieriLorenzoni2017_benchmark_inputs.mat');
prices = which('GuerrieriLorenzoni2017_anderson_path.csv');
GuerrieriLorenzoni2017_Experiment('endpoints', inputs, 255, false, 301);
GuerrieriLorenzoni2017_Experiment('verify', inputs, 255, false, 301, prices);
```

To solve from the shooting guess, run the following after the endpoint command in a fresh output directory. Each stage reads the best checkpoint for this grid. The driver stops a diverging matrix-update run automatically and retains the best prices.

```matlab
for stage = ["solve", "probe", "jacobian", "polish", "verify"]
    GuerrieriLorenzoni2017_Experiment(char(stage), inputs, 255, false, 301);
end
```

To reproduce the original no-shock checks, run `GuerrieriLorenzoni2017_Experiment('original', inputs)`. [Experiment driver](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/HeterogeneousAgentModels/GuerrieriLorenzoni2017_Experiment.m) · [Verified quarterly rates and residuals](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/HeterogeneousAgentModels/GuerrieriLorenzoni2017_anderson_path.csv) · [Earlier shooting benchmark](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/GuerrieriLorenzoni2017_benchmark.md)
