# Guerrieri–Lorenzoni (2017) flexible-price transition with the VFI Toolkit

**The public toolkit routines cleared both steady states and all 149 transition markets.** Type I Anderson converged in 98 iterations from a linear interest-rate guess. The largest absolute excess demand for bonds was **0.0000959713** in quarter 2, below the `0.0001` tolerance.

With VFI Toolkit `52e7f681` on the MATLAB path and a supported GPU, open **`HeterogeneousAgentModels/GuerrieriLorenzoni2017_Transition.m`** and press **Run**. The script plots quarterly rates and leaves `steadyStates`, `transition` and `checks` in the workspace. It constructs the grids and starting rates from the calibration. [Main script](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/HeterogeneousAgentModels/GuerrieriLorenzoni2017_Transition.m)

## Clean run

| Market | Quarterly net interest rate | Signed excess demand for bonds | Solver time |
|---|---:|---:|---:|
| Initial steady state | 0.711258% | +0.00000385657 | 10.21 s |
| Final steady state | 0.459999% | +0.00001465677 | 12.50 s |
| Transition, worst quarter (2) | −0.119768% | −0.00009597132 | 262.88 s (4 min 23 s) |

I ran the script in a fresh MATLAB R2026a session with an empty working directory on an NVIDIA GeForce RTX 5080 Laptop GPU. Times cover one call to each public equilibrium solver with the GPU synchronized at both ends. Independent checks and plotting are outside these timers.

Recomputing policies and propagating the distribution at the returned rates reproduced the solver’s residuals in every quarter. Average bond choices and next-quarter holdings agreed within `8.89e-16`, and the maximum distribution mass error was `1.56e-14`. These results establish market clearing on the specified grid.

## Anderson settings

```matlab
vfoptionspath = vfoptions;
vfoptionspath.divideandconquer = 1;
vfoptionspath.localsearch = 0;  % Type I requires local search off.
transpathoptions.GEnewprice = 2; % Anderson acceleration
transpathoptions.toleranceGEcondns = tolerance;
transpathoptions.maxiter = 500;
transpathoptions.verbose = 1;
% A positive excess demand calls for a lower interest rate.
transpathoptions.GEnewprice2.howtoupdate = {'ZeroNetAssets','r',0,0.005};
transpathoptions.anderson.type = 'I';
transpathoptions.anderson.memory = 12;
transpathoptions.anderson.alpha = 0.9;        % Weight on the fallback update
transpathoptions.anderson.restart_tau = 0.01; % Restart for nearly dependent directions
transpathoptions.anderson.safeguard_D = 50;  % Type I safeguard threshold multiplier
```

The rate update factor is 0.005. Type I uses its own safeguard and reported zero fallback steps. In this toolkit revision, Type I requires local search off. The warmup and least-squares regularization settings used in the Type II trials apply only to Type II. [Toolkit Anderson solver](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/Optimization/AndersonAcceleration.m#L111) · [Local search compatibility](https://github.com/vfitoolkit/VFIToolkit-matlab/blob/52e7f681f3737090fb50ed059116dfb53beafa5a/Optimization/AndersonAccelerationTPath.m#L137)

## How to reproduce the public solver run

The script gives the toolkit the model calibration, household return, income process, equilibrium conditions and solver options. It computes all paths from these inputs. The quarterly borrowing limit falls in six equal steps from 1.6005 to 0.8767. The grid includes each distinct borrowing limit, 101 original coarse asset nodes, 255 interior choices per interval and 301 hours choices. The period return maximizes over hours conditional on next-period bonds.

- **Steady states.** `HeteroAgentStationaryEqm_InfHorz` uses `fminalgo = 0` (`fzero`), a rate tolerance of `1e-12`, and a market-clearing tolerance of `1e-4`. The script recomputes the policy and stationary distribution at each returned rate, then measures average household bond holdings less government debt.
- **Transition.** `TransitionPath_InfHorz` starts from a straight line between the two computed interest rates. The initial distribution starts the forward calculation and the final value function supplies the terminal condition. The bond-market equation is `Aprime - Bprime`. The update rule subtracts a fixed fraction of excess demand from the quarterly rate. The toolkit performs the Anderson iterations.
- **Verification.** The script calls `ValueFnOnTransPath_InfHorz`, `AgentDistOnTransPath_InfHorz` and `EvalFnOnTransPath_AggVars_InfHorz` at the returned rates. It compares the resulting excess demand with the solver’s residuals, checks probability mass, and compares bonds chosen today with holdings tomorrow. Quarter 150 supplies the fixed terminal rate, so the corresponding residual is `NaN`.

## Trial results

The trials used the same two steady states, initial rate path and household grids. The shorter runs screened solver settings. Several settings changed together, so the comparisons do not identify the effect of any one option.

| Anderson configuration | Observed result | Solver time |
|---|---|---:|
| Type II, factor 0.0001, memory 5, safeguard on, regularization `1e-10` | At the 65-iteration limit, excess demand was +0.003471 in quarter 2. The safeguard rejected 11 trials. | 204.38 s |
| Type II, factor 0.005, memory 30, safeguard off, regularization `1e-8` | Best logged maximum 0.000273 at iteration 155. Stopped at 204 after progress stalled. | About 9 min including startup |
| Type I, factor 0.005, memory 12, 85-iteration limit | Independent maximum 0.000143, with negative excess demand in quarter 148. | 233.12 s |

The stationary no-shock replays kept maximum absolute excess demand below `3.86e-6` initially and `1.47e-5` finally. The largest total variation distance from the starting distribution was `2.73e-11` initially and `6.74e-12` finally.

## Earlier diagnostics with the custom solvers

The earlier no-shock tests held each economy at its own stationary rate and borrowing limit for 150 quarters. On the original grid, first-quarter bond choices reproduced the corresponding stationary policy wherever household mass was positive. Both stationary equilibria already missed tolerance. Near the initial stationary rate, excess demand jumped from −0.000156 to +0.002173. Near the final rate it jumped from −0.000378 to +0.000472.

| Choices per household on the aligned asset grid | Initial steady-state excess bond demand | Final steady-state excess bond demand |
|---|---:|---:|
| 31 hours, 25 interior bond points | −0.000121 | −0.000117 |
| 31 hours, 101 interior bond points | −0.0000493 | +0.000412 |
| 301 hours, 255 interior bond points | −0.00000872 | +0.0000147 |

Including the borrowing limit as a coarse node eliminated the measured discrepancy between chosen bonds and holdings carried forward in quarter 6 of the saved shooting run. The no-shock distribution drifts with the refined choices and `1e-12` distribution tolerance were below `3e-11` in total variation. The original tax formula uses unemployment of 0.0607. The transition probabilities imply 0.06100287, a difference in benefit financing of 0.00005058 per household per quarter. The main script retains the example’s fiscal calibration.

The previous example used custom bisection and a numerical matrix of demand responses across dates to update interest rates. Its maximum absolute excess demand of `8.03e-5` (quarter 14, 493.57 s) belongs to that implementation. [Previous implementation and timings](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/4a6804187cfdd4705ae595b98ae14c2a1e166fab/GuerrieriLorenzoni2017_anderson.md)

An earlier Anderson experiment started from a saved shooting guess. The fixed scalar rate update stalled at a maximum residual of 0.002169. Accounting for cross-quarter responses and then adjusting six late rates brought that run to 0.000097866 in quarter 148. The archived CSV records that earlier custom-update result. The archived note includes the stage runtimes, exhaustive household checks, fiscal sensitivity, and the exact driver and inputs used for that experiment. [Archived diagnostics and reproduction instructions](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/64e81b81f80d6cd971f98d8ae2e50c1d7d85e131/GuerrieriLorenzoni2017_anderson.md) · [Earlier certified rate path](https://github.com/aledinola/VFItoolkit-matlab-examples/blob/gl2017-anderson/HeterogeneousAgentModels/GuerrieriLorenzoni2017_anderson_path.csv)
